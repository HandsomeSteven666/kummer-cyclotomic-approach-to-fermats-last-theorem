"""Check the divisor matrices, cyclotomic norms and real descent inequalities."""

from itertools import combinations, permutations, product
from math import gcd
from random import Random

import mpmath as mp
from sympy import Matrix, Poly, cyclotomic_poly, primerange, symbols


def check_divisor_models():
    # Each entry encodes one split rational prime with one original mark.
    # These are models for the integer valuation hypotheses, not Fermat points.
    rng = Random(710421)
    x = symbols("X")
    counts = [0, 0, 0]
    for p in (11, 13, 17, 23):
        primes = [q for q in primerange(p + 1, 2000) if q % p == 1][:6]
        g = (p - 1) // 2
        for _ in range(180):
            rows = []
            original = [1] * 3
            extra = [1] * 3
            for i in range(3):
                row = []
                for q in primes[2*i:2*i+2]:
                    w = rng.randrange(1, 6)
                    target = rng.choice([j for j in range(3) if j != i])
                    v = rng.randrange(0, 6*(p+1))
                    phase = rng.randrange(p-1)
                    row.append((w, target, v, phase))
                    original[i] *= q**w
                    extra[target] *= q**v
                rows.append(row)
            if any(s >= r**(p+1) for r, s in zip(original, extra)):
                continue
            for selection in product(*rows):
                comparison = Matrix.zeros(3)
                for i, (w, target, v, _) in enumerate(selection):
                    comparison[i, i] = (p+1)*w
                    comparison[i, target] = -v
                if not comparison.det():
                    continue
                scales = comparison.inv()*Matrix.ones(3, 1)
                if min(scales) <= 0:
                    continue
                matrix = Matrix.zeros(3)
                for i, (w, target, v, phase) in enumerate(selection):
                    matrix[i, i] = (p+1)*w
                    matrix[i, target] = v*x**phase
                det = Poly(matrix.det(), x)
                assert det.gcd(Poly(x**g+1, x)).degree() == 0
                counts[0] += 1
                counts[1] += sum((p+1)*w <= v for w, _, v, _ in selection)
                break
            else:
                raise AssertionError("No common choice of primes")

            # Choose the two-edge minor independently of the dominating choice.
            for entries in product(*rows):
                i, j = next((i, j) for i, j in combinations(range(3), 2)
                            if entries[i][1] != j or entries[j][1] != i)
                for parity in (1, -1):
                    diag_i = (1-p*parity)*entries[i][0]
                    diag_j = (1-p*parity)*entries[j][0]
                    off_i = entries[i][2] if entries[i][1] == j else 0
                    off_j = entries[j][2] if entries[j][1] == i else 0
                    minor = diag_i*diag_j-off_i*off_j
                    assert minor == (1-p*parity)**2*entries[i][0]*entries[j][0]
                    assert minor % p != 0
                counts[2] += 1

        # A directed three-cycle can lose one mod-p rank at every odd weight.
        matrix = Matrix([[(p+1), 1, 0], [0, (p+1), 1], [x**g, 0, (p+1)]])
        det = Poly(matrix.det(), x)
        remainder = det.rem(Poly(x**g+1, x)).as_expr()
        assert remainder == (p+1)**3-1 and remainder % p == 0
        assert matrix[:2, :2].det() % p == 1
    assert min(counts) > 0
    return counts


def check_local_fermat_marks():
    count = overlaps = 0
    for p, q in ((11, 23), (13, 53), (29, 18503), (37, 1385429)):
        seed = 2
        while pow(seed, (q-1)//p, q) == 1:
            seed += 1
        root_mod_q = pow(seed, (q-1)//p, q)
        for w in (1, 2):
            a = q**w
            modulus = q**(p*w+1)
            root = pow(root_mod_q, q**(p*w), modulus)
            assert pow(root, p, modulus) == 1
            correction = (1+a**p*pow(p, -1, modulus)) % modulus
            for r in range(1, p):
                z = pow(root, r, modulus)
                b = -z*correction % modulus
                assert (a**p+pow(b, p, modulus)+1) % modulus == 0
                assert (b+z) % (q**(p*w)) == 0 and (b+z) % modulus
                other_marks = set()
                for e in range(1, p):
                    phase = pow(root, e, modulus)
                    own = (b+a)+(1+a)*phase
                    assert (own % q == 0) == (r == e)
                    if r == e:
                        assert own % a == 0 and own % (a*q)
                    t = e*pow(r, -1, p) % p
                    second = (b+1)+(b+a)*phase
                    third = (1+a)+(1+b)*phase
                    assert (second-(1-z-pow(z, t+1, a))) % a == 0
                    assert (third-(1+pow(z, t, a)-pow(z, t+1, a))) % a == 0
                    if second % q == 0:
                        other_marks.add(1)
                    if third % q == 0:
                        other_marks.add(2)
                assert len(other_marks) <= 1
                overlaps += len(other_marks)
                count += 1
    assert overlaps
    return count, overlaps


def check_cyclotomic_norms():
    x = symbols("X")
    count = 0
    for p in (5, 7, 11, 13, 17, 19, 23, 29, 31):
        phi = Poly(cyclotomic_poly(p, x), x)
        ts = [Poly(2-x**i-x**(p-i), x) for i in range(1, (p+1)//2)]
        assert all(phi.resultant(t) == p**2 for t in ts)
        for a, b in combinations(ts, 2):
            assert phi.resultant(a-b) == p**2
            count += 1
    return count


def check_real_steps():
    mp.mp.dps = 220
    count = 0
    for p in (5, 7, 11, 17, 23, 37):
        g = (p-1)//2
        units = [1/(4*mp.sin(mp.pi*k/p)**2) for k in range(1, p)]
        def place(label, b):
            return units[(label*b) % p-1]

        for a, b in ((2, 1), (3, -2), (1, 4), (1, -3)):
            def original_norm(label, embedding):
                return (a+b)**2*place(label, embedding)-a*b
            embeddings = range(1, g+1)
            logs = [mp.log(original_norm(1, d)/original_norm(g, d))/p for d in embeddings]
            def log_distance(values):
                return mp.fsum(mp.log(2*abs(mp.sinh(y/2))) for y in values)/g
            assert log_distance(logs) < mp.log(2)
            for t in range(1, 6):
                i, j = t % g+1, (t+1) % g+1
                tau = [4*mp.sinh(y/2)**2 for y in logs]
                new = [(mp.log1p(s*place(i, d))-mp.log1p(s*place(j, d)))/p
                       for s, d in zip(tau, embeddings)]
                upper = 2*log_distance(logs)-(1+mp.mpf(1)/g)*mp.log(p)
                assert log_distance(new) < upper, (p, a, b, t, mp.nstr(upper-log_distance(new), 6))
                logs = new
                count += 1
    return count


def check_two_prime_collision_count():
    # A finite vector-space example for the sharp distinction between one and two places.
    p = 17
    points = [(0, 0), (2, 9), (9, 7), (15, 1), (1, 6), (7, 4), (7, 12), (16, 7)]
    differences = [(x-u, y-v) for (x, y), (u, v) in combinations(points, 2)]
    masks = []
    for a, b in product(range(p), repeat=2):
        mask = sum(1 << i for i, (x, y) in enumerate(differences) if (a*x+b*y) % p == 0)
        assert mask
        masks.append(mask)
    collisions = sum(bool(left & right) for left, right in product(masks, repeat=2))
    count = sum((left & right).bit_count() for left, right in product(masks, repeat=2))
    assert count == len(differences)*p**2
    assert collisions == p**4-(p**2-1)*(p**2-p)
    return collisions, p**4


def check_even_kernels():
    """Compare the predicted coset with all three-row minors over cyclotomic fields."""
    x = symbols("X")
    checks = proper_subgroups = proper_cosets = 0
    permutations_with_sign = [
        (cols, (-1)**sum(cols[i] > cols[j] for i in range(3) for j in range(i+1, 3)))
        for cols in permutations(range(3))
    ]

    def singular_characters(rows, g):
        common = Poly(x**g - 1, x)
        for selected in combinations(rows, 3):
            coefficients = [0] * g
            for cols, sign in permutations_with_sign:
                degree = 0
                coefficient = sign
                for row, col in zip(selected, cols):
                    if col not in row:
                        break
                    v, phase = row[col]
                    degree += phase
                    coefficient *= v
                else:
                    coefficients[degree % g] += coefficient
            determinant = Poly.from_list(list(reversed(coefficients)), x)
            common = common.gcd(determinant)
            if common.degree() == 0:
                return set()
        return {t for t in range(g)
                if common.rem(Poly(cyclotomic_poly(g//gcd(t, g), x), x)).is_zero}

    for p in (11, 13, 17, 19, 31, 37, 41):
        g = (p-1)//2
        h = (1, 2, 3)
        tree_phases = (1, 3, 0)
        for cycle_size in (2, 3):
            for error in (0, 2, 3, g//2):
                rows = []

                def edge(i, j, delta=0):
                    return {i: (-(p-1)*h[j], 0),
                            j: ((p-1)*h[i], (tree_phases[i]-tree_phases[j]+delta) % g)}

                for i in range(cycle_size):
                    rows.append(edge(i, (i+1) % cycle_size))
                if cycle_size == 2:
                    rows.append({2: (-(p-1), 0)})
                rows.append(edge(0, 1, error))
                expected = {t for t in range(g) if t*error % g == 0}
                assert singular_characters(rows, g) == expected
                proper_subgroups += 1 < len(expected) < g
                for d in (0, 1, 2, g//2):
                    extra = {0: (h[1], d-tree_phases[0]+tree_phases[1]), 1: (h[0], 0)}
                    # Clearing the sign by squaring also needs exclusion of +1.
                    coset = {t for t in expected if 2*t*d % g == 0 and t*d % g != 0}
                    assert singular_characters([*rows, extra], g) == coset
                    proper_cosets += bool(coset)
                    checks += g
                assert not singular_characters([*rows, {0: (1, 0)}], g)
                if cycle_size == 2:
                    assert singular_characters([*rows, {2: (1, 3)}], g) == expected
                broken = rows[-1].copy()
                v, phase = broken[1]
                broken[1] = (v+1, phase)
                assert not singular_characters([*rows[:-1], broken], g)
    assert proper_subgroups and proper_cosets
    return checks, proper_subgroups, proper_cosets


def check_trinomial_bound():
    x = symbols("X")
    count = 0
    for p in primerange(11, 80):
        phi = Poly(cyclotomic_poly(p, x), x)
        for t in range(1, p):
            plus = abs(phi.resultant(Poly(1-x-x**(t+1), x)))
            minus = abs(phi.resultant(Poly(1+x**t-x**(t+1), x)))
            assert 0 < plus == minus
            assert plus**2 * 3**(p-1) <= 3 * 8**(p-1)
            count += 1
    return count


if __name__ == "__main__":
    tested = list(primerange(11, 2001))
    assert all(2**(p*(p-5)-2) > p**(p+2) for p in tested)
    matrices, scaled_rows, pairs = check_divisor_models()
    print("height constants", len(tested), "support models", matrices,
          "selected rows requiring rescaling", scaled_rows, "two-row minors", pairs)
    print("exact cyclotomic difference norms", check_cyclotomic_norms(),
          "real root steps", check_real_steps())
    print("local Fermat points and points with shared support", check_local_fermat_marks())
    print("two-functional pairs with a collision and pairs checked", check_two_prime_collision_count())
    print("even character tests, proper subgroups and nonempty signed cosets", check_even_kernels())
    print("exact three-term resultants and orthogonalization bounds", check_trinomial_bound())

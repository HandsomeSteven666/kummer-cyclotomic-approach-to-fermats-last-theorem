"""Independent finite checks of the higher-character congruences; no global Fermat points."""

from itertools import product
from random import Random

from flint import fmpz_mat


def cut_test(row_count, col_count, edges, demands, p, n):
    vertex_count = row_count + col_count
    for t in range(1, n + 1):
        components = [{v} for v in range(vertex_count)]
        for i, j, s in edges:
            if s >= t:
                continue
            a = next(c for c in components if i in c)
            b = next(c for c in components if row_count + j in c)
            if a != b:
                a.update(b)
                components.remove(b)
        if any(sum(demands[v] for v in c) % (p**t) for c in components):
            return False
    return True


def check_small_cuts():
    p, n = 3, 2
    modulus = p**n
    profiles = 0
    for exponents in product((1, 2), repeat=4):
        edges = [(i, j, exponents[2*i+j]) for i, j in product(range(2), repeat=2)]
        allowed = [range(0, modulus, p**s) for _, _, s in edges]
        possible = set()
        for a, b, c, d in product(*allowed):
            possible.add(tuple(x % modulus for x in (a+b, c+d, -a-c, -b-d)))
        for x, y, z in product(range(modulus), repeat=3):
            target = (x, y, z, (-x-y-z) % modulus)
            assert cut_test(2, 2, edges, target, p, n) == (target in possible)
            profiles += 1
    print("exhaustive cut profiles", profiles)


def check_integer_lattices():
    rng = Random(1949)
    for iteration in range(240):
        p, n = rng.choice((3, 5, 7)), rng.randint(2, 5)
        rows, cols = rng.randint(2, 5), rng.randint(2, 5)
        size = rows + cols
        modulus = p**n
        edges = [(i, j, rng.randrange(1, n+1)) for i, j in product(range(rows), range(cols))]
        generators = [[modulus if i == j else 0 for i in range(size)] for j in range(size)]
        for i, j, s in edges:
            v = [0]*size
            v[i], v[rows+j] = p**s, -p**s
            generators.append(v)
        target = [0]*size
        for g in generators[size:]:
            scalar = rng.randrange(modulus)
            target = [(u+scalar*v) % modulus for u, v in zip(target, g)]
        if iteration % 3:
            digit = p**rng.randrange(n)
            target[0] += digit
            target[-1] -= digit
        base = fmpz_mat(generators).hnf().tolist()[:size]
        enlarged = fmpz_mat(generators+[target]).hnf().tolist()[:size]
        assert (base == enlarged) == cut_test(rows, cols, edges, target, p, n)
    print("integer divisor lattices", iteration + 1)


def check_primitive_sum():
    p, k = 3, 3
    modulus = p**(k+1)
    tests = 0
    for m1, m2 in product((1, 2, 3, 6, 9, 18), repeat=2):
        divisor = next(p**i for i in range(k, -1, -1) if m1%p**i == m2%p**i == 0)
        for a, b in product(range(p), repeat=2):
            sums = {(m1*x+m2*y) % modulus for x in range(a, modulus, p)
                    for y in range(b, modulus, p)}
            primitive = ((m1//divisor)*a+(m2//divisor)*b) % p
            assert (p**k in sums) == (primitive == 0)
            assert sums == {s for s in range(modulus) if s%(p*divisor) == divisor*primitive}
            tests += 1
    print("primitive multiplicity profiles", tests)


def check_cyclotomic_transfer():
    for p, ell, xi in ((5, 131, 53), (7, 211, 148), (37, 673549, 339583)):
        eta = (pow(xi, -1, ell)-1) % ell
        # Compute the norm from the monic polynomial at 1, without assuming splitting mod ell.
        norm_d_minus_one = (pow(1+eta, p, ell)-2)*pow(p*eta, -1, ell) % ell
        assert pow(norm_d_minus_one, 1-p, ell)*pow(p*eta, 1-p, ell) % ell == 1
    for p in (5, 7, 37, 263):
        e = p-1
        assert e < p*p-e*e < p*e and (p*p-e*e) % p != 0
        assert (e*e-p)+(p+2*e) > p*e
    print("norm and local unit levels checked")


if __name__ == "__main__":
    check_small_cuts()
    check_integer_lattices()
    check_primitive_sum()
    check_cyclotomic_transfer()

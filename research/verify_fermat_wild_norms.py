"""Finite checks for the wild prime class, ray orbits and opposite cofactors."""

from functools import cache
from math import gcd, isqrt, prod

from sympy import Matrix, ZZ, cyclotomic_poly, factorint, isprime, primitive_root, resultant, symbols
from sympy.matrices.normalforms import smith_normal_form


def dot(left, right):
    return sum(x * y for x, y in zip(left, right, strict=True))


def image_type(rows, p):
    """Numbers of C_(p^2) and C_p factors spanned by the given rows."""
    smith = smith_normal_form(Matrix(rows), domain=ZZ)
    entries = [int(smith[i, i]) for i in range(min(smith.shape))]
    return sum(d % p != 0 for d in entries), sum(d % p == 0 and d % (p*p) != 0 for d in entries)


def solve_mod_p(rows, targets, p):
    """One solution of a possibly redundant system over F_p."""
    width = len(rows[0])
    matrix = [[x % p for x in row] + [b % p] for row, b in zip(rows, targets, strict=True)]
    pivots = []
    for col in range(width):
        rank = len(pivots)
        selected = next((j for j in range(rank, len(matrix)) if matrix[j][col]), None)
        if selected is None:
            continue
        matrix[rank], matrix[selected] = matrix[selected], matrix[rank]
        scale = pow(matrix[rank][col], -1, p)
        pivot = [(scale * x) % p for x in matrix[rank]]
        matrix[rank] = pivot
        for j, row in enumerate(matrix):
            if j != rank and row[col]:
                matrix[j] = [(a - row[col]*b) % p for a, b in zip(row, pivot, strict=True)]
        pivots.append(col)
    assert all(row[-1] == 0 for row in matrix[len(pivots):])
    answer = [0] * width
    for j, col in enumerate(pivots):
        answer[col] = matrix[j][-1]
    return answer


def local_cyclotomic_data(p, q):
    n = p*p
    assert isprime(q) and (q-1) % n == 0
    exponent = (q-1) // n
    eta = pow(int(primitive_root(q)), exponent, q)
    logs = {pow(eta, i, q): i for i in range(n)}
    assert len(logs) == n

    def residue_log(x):
        return logs[pow(x % q, exponent, q)]

    delta = [pow(i, p, n) for i in range(1, p)]
    values = [prod(1-pow(eta, d*pow(1+p, i, n) % n, q) for d in delta) % q for i in range(p)]
    assert prod(values) % q == p
    inverse = pow(values[0], -1, q)
    unit = prod(pow(b*inverse % q, p-1-i, q) for i, b in enumerate(values)) % q
    weighted = prod(pow(b, i, q) for i, b in enumerate(values)) % q
    assert unit * weighted * pow(values[0], p*(p-1)//2, q) % q == pow(p, p-1, q)
    assert residue_log(p) % p == 0
    digit = residue_log(unit) % p
    assert (digit + residue_log(weighted)) % p == 0
    return [residue_log(b) for b in values], digit, residue_log(p) // p


def shift(row, p):
    return [row[i-i%p+(i-1)%p] for i in range(len(row))]


def check_rays(p, places):
    n = p*p
    data = [local_cyclotomic_data(p, q) for q, _, _ in places]
    b0 = [digit for logs, _, _ in data for digit in logs]
    width = len(b0)
    units = [[(logs[(i+j+1) % p]-logs[(i+j) % p]) % n
              for logs, _, _ in data for i in range(p)] for j in range(p)]
    assert image_type(units, p) == (p-2, 1)
    constraints = units + [b0]
    all_square = all(k == 0 for _, _, k in data)
    assert image_type(constraints, p) == ((p-1, 0) if all_square else (p-1, 1))
    weight = [w for _, w, _ in places for _ in range(p)]
    theta = [w*(i % p) % p for i, w in enumerate(weight)]
    side_a = [w*r % p if side == 0 else 0 for _, w, side in places for r in range(p)]
    totals = [sum(w*u for (_, w, side), (_, u, _) in zip(places, data, strict=True)
                  if side == index) % p for index in (0, 1)]
    assert totals[0] and (totals[0]+totals[1]) % p == 0
    for index in (0, 1):
        assert sum(w*k for (_, w, side), (_, _, k) in zip(places, data, strict=True)
                   if side == index) % p == 0
    assert dot(side_a, b0) % p == -totals[0] % p
    for x in range(p):
        for y in range(p):
            assert ((x*totals[0]+y*totals[1]) % p == 0) == (x == y)

    values = [dot(theta, row) for row in constraints]
    assert all(v % p == 0 for v in values)
    correction = solve_mod_p(constraints, [-v//p for v in values], p)
    phi = [(x+p*y) % n for x, y in zip(theta, correction, strict=True)]
    assert all(dot(phi, row) % n == 0 for row in constraints)
    for start in range(0, width, p):
        block = phi[start:start+p]
        assert sum(block) % p == 0
        phi[start:start+p] = [(v-sum(block)//p) % n for v in block]
    wild = dot(phi, b0) % n
    assert wild % p == 0
    adjust = -(wild//p) * pow(dot(side_a, b0), -1, p) % p
    phi = [(v+p*adjust*t) % n for v, t in zip(phi, side_a, strict=True)]
    assert all(dot(phi, row) % n == 0 for row in constraints)
    assert all(sum(phi[start:start+p]) % n == 0 for start in range(0, width, p))
    orbit = [phi]
    for _ in range(1, p):
        orbit.append(shift(orbit[-1], p))
    assert image_type(orbit, p) == (2, p-3)
    for y in range(1, p):
        tame = [w*(1 if side == 0 else y) for _, w, side in places for _ in range(p)]
        assert all(dot(tame, row) % n == 0 for row in constraints)
        long, short = image_type(orbit + [tame], p)
        assert (long-1, short) == ((1, p-2) if y == 1 else (2, p-3))
    return totals, p if all_square else n


def hensel_last(p, q, precision, coordinate, root):
    """Lift the chosen simple root of k^p = -1 - coordinate^p at q != p."""
    digits = 1
    while digits < precision:
        digits = min(2*digits, precision)
        modulus = q**digits
        error = (pow(root, p, modulus)+1+pow(coordinate, p, modulus)) % modulus
        derivative = p*pow(root, p-1, modulus) % modulus
        root = (root-error*pow(derivative, -1, modulus)) % modulus
    assert (pow(root, p, modulus)+1+pow(coordinate, p, modulus)) % modulus == 0
    return root


def phi_p(value, p, modulus):
    return sum(pow(value, i, modulus) for i in range(p)) % modulus


@cache
def prove_prime(n):
    if n < 10000:
        assert n >= 2 and all(n % d for d in range(2, isqrt(n)+1))
        return
    factors = {int(q): e for q, e in factorint(n-1).items()}
    assert prod(q**e for q, e in factors.items()) == n-1
    for q in factors:
        prove_prime(q)
    # The witness has order n-1 modulo each prime divisor of n.
    witness = next(a for a in range(2, n) if pow(a, n-1, n) == 1
                   and all(gcd(pow(a, (n-1)//q, n)-1, n) == 1 for q in factors))
    assert witness < n


def check_p37_factors(real_norm):
    rows = [
        ((37**37-1)//36,
         [149, 1999, 7993, 16651, 17317, 10192715656759, 41903425553544839998158239],
         [149, 630, 1148, 223, 889, 593, 519]),
        (real_norm//37**18,
         [5226606250133, 1378072403176747, 1206585008033404164091766950257672341],
         [147, 704, 741]),
    ]
    for target, factors, residues in rows:
        assert prod(factors) == target
        assert [q % 1369 for q in factors] == residues and 1 not in residues
        for q in factors:
            prove_prime(q)


def check_opposite_primes():
    cases = 0
    for p, nonlinear in [(5, 601), (7, 197), (11, 182711), (13, 10141)]:
        assert isprime(nonlinear) and (nonlinear-1) % (p*p) == 0
        z = pow(int(primitive_root(nonlinear)), (nonlinear-1)//p, nonlinear)
        fixed = (p**p-1)//(p-1)
        for r in (1, 2, 4):
            q = nonlinear
            modulus = q**(2*r+3)
            i = q**r
            for phase in range(p):
                k = hensel_last(p, q, 2*r+3, i, -pow(z, phase, q))
                y = pow(k, p, modulus)*(i+k)*pow(i+1, -1, modulus) % modulus
                assert gcd(phi_p(y, p, modulus), modulus) == (q**r if phase else 1)
                cases += 1
            for q in {2, 3, nonlinear, min(factorint(fixed))}:
                q = int(q)
                modulus = q**(2*r+3)
                k = q**r
                i = hensel_last(p, q, 2*r+3, k, -1)
                quotient = sum((-1)**t * pow(i, p-1-t, modulus) for t in range(p))
                y = -(i+k)*quotient % modulus
                assert gcd(y-p, modulus) == q**r
                assert gcd(phi_p(y, p, modulus), k) == gcd(fixed, k)
                cases += 1
        for u in (0, 1, 2):
            for left, right in ((1, 1+p*p), (1+p*p, 1+2*p*p)):
                modulus = p**5
                y = pow(left*pow(right, -1, modulus), p**(u+1), modulus)
                assert gcd(phi_p(y, p, modulus), modulus) == p
                cases += 1
    return cases


def check_difference_resultants():
    x = symbols("x")
    exact = {5: 5**2, 7: 7**3, 11: 11**5*197, 13: 13**6*3**3*181}
    checks = witnesses = 0
    for p in (5, 7, 11, 13, 17, 19, 37):
        full = abs(int(resultant(cyclotomic_poly(p, x), (1+x)**p-2, x)))
        real = isqrt(full)
        assert real*real == full
        prime_part = p**((p-1)//2 + int(pow(2, p-1, p*p) == 1))
        assert real % prime_part == 0 and real//prime_part % p
        if p in exact:
            assert real == exact[p]
        if p == 37:
            check_p37_factors(real)
        if p > 19:
            continue
        for q in factorint(real//prime_part):
            q = int(q)
            if q % p != 1:
                continue
            z = pow(int(primitive_root(q)), (q-1)//p, q)
            for phase in range(1, p):
                residue = pow(z, phase, q)
                if pow(1+residue, p, q) != 2:
                    continue
                for depth in range(1, 4):
                    modulus = q**(depth+2)
                    target = 1+q**depth
                    third = hensel_last(p, q, depth+2, target, -1-residue)
                    y = pow(third, p, modulus)*(target+third)*pow(target+1, -1, modulus) % modulus
                    common = gcd(phi_p(y, p, modulus), target-1)
                    assert common % q == 0 and real % common == 0
                    checks += 1
                witnesses += 1
    assert witnesses > 0
    return checks


def check_cyclotomic_norm_root():
    count = 0
    for p, q in ((5, 601), (7, 197), (11, 182711), (13, 10141)):
        n = p*p
        eta = pow(int(primitive_root(q)), (q-1)//n, q)
        delta = [pow(j, p, n) for j in range(1, p)]
        for r in (1, 2):
            modulus = q**(r+2)
            root = pow(eta, q**(r+1), modulus)
            conjugates = [[pow(root, pow(1+p, i, n)*d % n, modulus) for d in delta]
                          for i in range(p)]
            for a, b in ((q**r, 3), (3, q**r)):
                local = [prod(a-b*z for z in block) % modulus for block in conjugates]
                assert all(value % q == pow(3, p-1, q) for value in local)
                count += 1
            for phase in (1, 1+p, n-1):
                b = 2
                a = (b*pow(root, phase, modulus)+q**r) % modulus
                local = [prod(a-b*z for z in block) % modulus for block in conjugates]
                assert sorted(gcd(value, modulus) for value in local) == [1]*(p-1)+[q**r]
                integer_norm = sum(pow(a, p*(p-1-i), modulus)*pow(b, p*i, modulus)
                                   for i in range(p))
                assert prod(local) % modulus == integer_norm % modulus
                count += 1
    return count


def principal_p_root(x, p, precision):
    """Return the unique local unit root modulo p^(precision-1)."""
    modulus = p**precision
    root = pow(x % p, p**(precision-1), modulus)
    assert (pow(root, p, p*p)-x) % (p*p) == 0
    for depth in range(1, precision-1):
        step = p**depth
        error = (x-pow(root, p, p*p*step)) % (p*p*step)
        assert error % (p*step) == 0
        root += step*(error//(p*step))
    assert (pow(root, p, modulus)-x) % modulus == 0
    return root % (modulus//p)


def check_teich_precision():
    count = 0
    precision = 18
    for p in (7, 13, 19, 31):
        modulus = p**(precision+2)
        cube = pow(int(primitive_root(p)), (p-1)//3, p)
        omegas = [pow(t, p**(precision+1), modulus) for t in (1, cube, cube*cube % p)]
        for depth in (2, 3, 4):
            for perturbation in (1, 2, 3, 4):
                a = 1+p**(depth+1)
                b = omegas[1]*(1+perturbation*p**(depth+1)) % modulus
                c = principal_p_root(-pow(a, p, modulus)-pow(b, p, modulus), p, precision+2)
                total = a+b+c
                root_precision = modulus//p
                values = [principal_p_root(pow(d, p, root_precision)*pow(d-total, -1, root_precision),
                                           p, precision+1) for d in (a, b, c)]
                level = min(next(t for t in range(precision+1) if (v-1) % p**(t+1))
                            if v != 1 else precision for v in values)
                assert 2 <= level and 2*level+3 <= precision
                target_modulus = p**(2*level+3)
                # From the cubic term onward, p^2 log(v) vanishes at this precision.
                logs = [(v-1)-(v-1)**2*pow(2, -1, target_modulus) for v in values]
                assert (2*(p-1)*sum(omegas)-p*p*dot(omegas, logs)) % target_modulus == 0
                count += 1
    return count


if __name__ == "__main__":
    configurations = [
        (5, [(601, 1, 0), (12101, 1, 1)]),
        (5, [(2851, 1, 0), (4201, 1, 0), (601, 2, 1)]),
        (11, [(182711, 1, 0), (429551, 5, 1)]),
    ]
    for p, places in configurations:
        totals, order = check_rays(p, places)
        print(f"p={p}, primes={[q for q, _, _ in places]}, unit digits={totals}, wild order={order}")
    print(f"opposite-cofactor local checks: {check_opposite_primes()}")
    print(f"nontrivial common-prime checks for coordinate differences: {check_difference_resultants()}")
    print("p=37: both fixed integers factored, all ten prime factors certified")
    print(f"cyclotomic norm root at conductor and marked primes: {check_cyclotomic_norm_root()}")
    print(f"first-case local precision checks: {check_teich_precision()}")

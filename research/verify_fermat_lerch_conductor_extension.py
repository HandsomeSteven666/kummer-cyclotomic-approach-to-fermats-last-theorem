"""Exact certificates for the three conductor extensions. Requires python-flint and SymPy."""
from functools import cache
from itertools import combinations, product
from math import gcd, prod

from flint import fmpz, fmpz_mat, fmpz_poly
from sympy import Matrix, divisors, factorint, mobius, primerange, primitive_root, totient

CONDUCTORS = (48, 60, 84)
X = fmpz_poly([0, 1])
ONE = fmpz_poly([1])


@cache
def prime_support(n):
    factors = fmpz(n).factor()
    assert n > 0 and prod(int(q)**e for q, e in factors) == n
    assert all(q.is_prime() for q, _ in factors)
    return frozenset(int(q) for q, _ in factors)


def exclude_primes(primes):
    for p in primes:
        if p > 3:
            assert any(pow(b, p-1, p*p) != 1 for b in (2, 3)), p


def half_units(n):
    return [a for a in range(1, n//2 + 1) if gcd(a, n) == 1]


def primitive_basis(m):
    units = half_units(m)
    rows = []
    for q in factorint(m):
        n = m//q
        for b in half_units(n):
            rows.append([int(a % n in (b, -b % n)) for a in units])
    vectors = Matrix(rows).nullspace()
    polys = []
    for v in vectors:
        assert all(z.q == 1 for z in v)
        coeff = [0]*m
        for a, z in zip(units, v):
            coeff[a] = coeff[-a] = int(z)
        polys.append(fmpz_poly(coeff))
    assert len(polys) == primitive_count(m)
    return polys


def homogenize(f, a, b, degree):
    return sum((c*a**i*b**(degree-i) for i, c in enumerate(f) if c), fmpz_poly([]))


def six_point(m):
    basis = primitive_basis(m)
    phi = fmpz_poly.cyclotomic(m)
    rows = []
    for a, b in ((X, ONE), (-1-X, ONE), (-X, 1+X)):
        pole = homogenize(phi, a, b, phi.degree())
        rows.append([pole*homogenize(f, a, b, m) for f in basis])
    if len(basis) == 1:
        minors = [row[0] for row in rows]
        expected = X*(X+1)*(X**2+X+1)**2
    else:
        assert len(basis) == 2
        minors = [a[0]*b[1]-a[1]*b[0] for a, b in combinations(rows, 2)]
        expected = X**3*(X+1)**3*(X-1)*(X+2)*(2*X+1)*(X**2+X+1)**3
    common = minors[0].gcd(minors[1]).gcd(minors[2])
    assert common == expected
    reduced = [f//common for f in minors]
    assert all(abs(f.content()) == 1 for f in reduced)
    factors = [[h for h, _ in f.factor()[1]] for f in reduced]

    @cache
    def resultant(i, a, j, b):
        return abs(int(factors[i][a].resultant(factors[j][b])))

    supports = set()
    for a, b, c in product(*(range(len(v)) for v in factors)):
        d = gcd(resultant(0, a, 1, b), resultant(0, a, 2, c), resultant(1, b, 2, c))
        assert d > 0
        if d > 1:
            supports.add(d)
    primes = set()
    for d in sorted(supports):
        for q in sorted(primes):
            while d % q == 0:
                d //= q
        primes.update(prime_support(d))
    exclude_primes(primes)
    print(f'{m}: dimension {len(basis)}, {len(primes)} resultant primes, max {max(primes)}', flush=True)


def hnf_support(rows):
    matrix = fmpz_mat(rows).hnf()
    n = matrix.ncols()
    assert all(matrix[i, i] != 0 for i in range(n))
    assert all(matrix[i, j] == 0 for j in range(n) for i in range(j+1, matrix.nrows()))
    primes = set()
    for i in range(n):
        primes.update(prime_support(abs(int(matrix[i, i]))))
    exclude_primes(primes)
    return primes


def derivative_rows(n, t):
    cols = [j for j in range(1, n) if gcd(j, n) == 1]
    rows = []

    def add(row):
        content = gcd(*row)
        if content:
            power_of_two = content & -content
            rows.append([v//power_of_two for v in row])

    for b in range(1, 2*n):
        if gcd(b, n) != 1:
            continue
        ordinary = [t**(1+(j*pow(n, -1, b)-1) % b) for j in cols]
        add(ordinary)
        if b < n:
            beta = [j*pow(b, -1, n) % n for j in cols]
            for u in (-1, 2):
                add([v*u**h for v, h in zip(ordinary, beta)])
            add([v*2**(n-h) for v, h in zip(ordinary, beta)])  # u = 1/2
    if t == -1:
        for i in cols:
            add([int(j == i) + int(j == n-i) for j in cols])
    return rows


def three_point():
    primes = set()
    for n in range(2, 43):
        for t in (-1, 2):
            primes.update(hnf_support(derivative_rows(n, t)))
    print(f'82 derivative matrices: {len(primes)} index primes, max {max(primes, default=1)}', flush=True)
    for m in CONDUCTORS:
        units = half_units(m)
        def entry(i, j):
            k = i*pow(j, -1, m) % m
            return 2**k + 2**(m-k)
        support = hnf_support([[entry(i, j) for i in units] for j in units])
        print(f'{m}: even matrix rank {len(units)}, index primes {sorted(support)}', flush=True)


def primitive_count(m):
    return sum(int(mobius(m//d))*max(1, int(totient(d))//2) for d in divisors(m))


def cross_check_bernoulli():
    """Read the level fp numerator modulo p³ to check two digits of B_1."""
    examples = 0
    for f in (*range(3, 47), *CONDUCTORS):
        order = int(totient(f))
        p = next(r for r in primerange(f+1, 10000) if (r-1) % order == 0)
        g = int(primitive_root(p))
        units = [a for a in range(1, f) if gcd(a, f) == 1]
        local_logs = []
        for q, e in factorint(f).items():
            n = q**e
            if q != 2:
                generator = int(primitive_root(n))
                d = int(totient(n))
                powers = {pow(generator, i, n): i for i in range(d)}
                local_logs.append((d, [powers[a % n] for a in units]))
            elif e >= 2:
                signs = [int(a % 4 == 3) for a in units]
                local_logs.append((2, signs))
                d = n//4
                powers = {pow(5, i, n): i for i in range(d)}
                local_logs.append((d, [powers[((-1)**s*a) % n] for a, s in zip(units, signs)]))
        h = [0]
        for j in range(1, p):
            h.append((h[-1]+pow(j, -1, p)) % p)
        modulus = p**3
        precision = p**2
        teich_sums = [0]
        for j in range(1, p):
            term = pow(pow(j, p, precision), -1, precision)
            teich_sums.append((teich_sums[-1]+term) % precision)
        blocks = dict.fromkeys(units, 0)
        for a in range(1, f*p):
            if gcd(a, f*p) == 1:
                inverse_teich = pow(pow(a % p, p*p, modulus), -1, modulus)
                blocks[a % f] = (blocks[a % f] + a*inverse_teich) % modulus
        for exponents in product(*(range(d) for d, _ in local_logs)):
            if not any(exponents):
                continue
            chi = {}
            for k, a in enumerate(units):
                exponent = sum(b*v[k]*((p-1)//d) for b, (d, v) in zip(exponents, local_logs))
                chi[a] = pow(g, exponent, p)
            if chi[f-1] != 1:
                continue
            total = sum(blocks[a]*pow(chi[a], p*p, modulus) for a in units) % modulus
            assert total % p == 0
            left = (total//p)*pow(f, -1, precision) % precision
            right = chi[p % f]*pow(f, -1, p)*sum(chi[a]*h[a*p//f] for a in units) % p
            assert left % p == right, (p, f, exponents)
            weighted = sum(pow(chi[a], p, precision)*teich_sums[a*p//f] for a in units)
            factor = pow(chi[p % f], p, precision)*pow(pow(f, p, precision), -1, precision)
            assert left == factor*weighted % precision, (p, f, exponents)
            examples += 1
    print(f'Bernoulli-harmonic identity: {examples} even character checks at two digits', flush=True)


def characters():
    old = sum(primitive_count(m) for m in range(3, 47))
    new = [primitive_count(m) for m in CONDUCTORS]
    fixed = {m: primitive_count(m) for m in divisors(360) if 2 < m <= 46 and primitive_count(m)}
    assert old == 190 and new == [2, 1, 2]
    assert sum(fixed.values()) + 2 + 2 + 1 + 2 == 28
    print(f'characters: {fixed}, {old}+{sum(new)}={old+sum(new)}', flush=True)


if __name__ == '__main__':
    characters()
    cross_check_bernoulli()
    for conductor in CONDUCTORS:
        six_point(conductor)
    three_point()


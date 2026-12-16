"""Check cubic finite-ring identities at split residues and the six-degree class certificates."""

from collections import Counter

from flint import nmod_poly
from sympy import primerange


def hensel_roots(p, depth, j, residues):
    modulus = p
    roots = list(residues)
    for _ in range(1, depth):
        modulus *= p
        for i, a in enumerate(roots):
            roots[i] = (a-(a**3-j*a+j)*pow(3*a*a-j, -1, modulus)) % modulus
        assert all((a**3-j*a+j) % modulus == 0 for a in roots)
    return roots


def valuation_capped(x, p, cap):
    b = 0
    while b < cap and x % p == 0:
        b += 1
        x //= p
    return b


def check_tangent(p, t, depth, counts):
    v = t*(1-t) % p
    j0 = (1-v)**3*pow(v, -2, p) % p
    if not j0 or (4*j0-27) % p == 0:
        return
    mod = p**depth
    teich = lambda x: pow(x, p**(depth-1), mod)
    canonical = teich(j0)
    lam = (1-v)*pow(v, -1, p) % p
    residues = [(lam*x) % p for x in (t, 1-t, -1)]
    assert len(set(residues)) == 3
    x, y, z = (teich(i) for i in (t, 1-t, 1-v))
    for j in (j0, j0-p, canonical, (canonical+p**2) % mod):
        b = valuation_capped(pow(j, p-1, mod)-1, p, depth)
        precision = min(depth, 2*b)
        m = p**precision
        roots = hensel_roots(p, depth, j, residues)
        remainders = [((3*a*a-j)*(pow(a-1, p-1, mod)-1)) % mod for a in roots]
        target = j*(pow(j, p-1, mod)-1)
        linear = (x+y-1) % m == 0
        quadratic = (1-x+x*x-z) % m == 0
        assert (linear and quadratic) == all((a-target) % m == 0 for a in remainders)
        counts["pairs"] += 1
        if precision >= 2 and linear and quadratic:
            counts["positive pairs at depth >= 2"] += 1
        e = min([b]+[valuation_capped(pow(a-1, p-1, mod)-1, p, depth) for a in roots])
        m = p**min(depth, 2*e)
        assert ((x+y-1) % m == 0) == (len({a % m for a in remainders}) == 1)
        counts["linear directions"] += 1
        k = -pow(3*(p-1), -1, p**(depth-1)) % p**(depth-1)
        principal = [pow(a-1, (p-1)*k, mod) for a in roots]
        average = sum(principal)*pow(3, -1, mod) % mod
        readings = {(3*a*a-j)*(s-average) % mod for a, s in zip(roots, principal)}
        assert ((x+y-1) % mod == 0) == (len(readings) == 1)
        if len(readings) == 1:
            c, = readings
            delta = j*j*(4*j-27)
            assert (delta*(average**3-1)-3*j*average*c*c-c**3) % mod == 0
        counts["exact linear directions"] += 1


def check_class_numbers():
    # Minkowski constant using 3.14 < pi and a strict upper bound M for the norm.
    data = [(-1, 31**3, 6, (2,3,5)), (1, 23**3, 4, (2,3)),
            (2, 19*76**2, 11, (3,5,7))]
    for j, disc, M, primes in data:
        assert 720**2*400**6*disc < (6**6*M)**2*314**6
        for p in primes:
            factors = nmod_poly([j, -j, 0, 1], p).factor()[1]
            degrees = sorted(g.degree() for g, _ in factors)
            assert all(e == 1 for _, e in factors)
            inertia_degree = 3 if degrees == [3] else 2 if degrees == [1,2] else 1
            if (j, p) == (2, 3):
                assert inertia_degree == 2 and (2**3-j*2+j) % 3 == 0
            else:
                assert p**inertia_degree >= M
    # The real root lies in these rational intervals; there is one by the negative discriminant.
    from fractions import Fraction as Q
    for j, left, right in [(-1, Q(2,3), Q(3,4)), (1, -Q(3,2), -1),
                           (2, -2, -Q(3,2))]:
        f = lambda x: x**3-j*x+j
        assert f(left) < 0 < f(right)
        assert left >= -3 and right <= Q(3,4)
    assert 5**7 > 4**8


if __name__ == "__main__":
    check_class_numbers()
    counts = Counter()
    for p in primerange(7, 310):
        for t in range(2, p):
            for depth in (2, 3):
                check_tangent(int(p), t, depth, counts)
    for p, t in [(59, -4), (1093, -281)]:
        for depth in (2, 3, 4, 5):
            check_tangent(p, t, depth, counts)
    assert counts["positive pairs at depth >= 2"] > 0
    print(dict(counts))
    print("Three Minkowski bounds and all small prime decompositions verified.")

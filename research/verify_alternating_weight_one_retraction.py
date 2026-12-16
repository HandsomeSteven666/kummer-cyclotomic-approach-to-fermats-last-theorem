"""Check the three cusp evaluations, the S3 character, and all orbit ranks."""

from itertools import permutations
from math import comb
from flint import nmod_poly
from sympy import Matrix, primerange, symbols, cancel


def rank_mod(rows, p):
    a = [list(row) for row in rows]
    rank = 0
    for j in range(3):
        pivot = next((k for k in range(rank, len(a)) if a[k][j] % p), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        v = [x*pow(a[rank][j], -1, p) % p for x in a[rank]]
        for k in range(rank+1, len(a)):
            multiple = a[k][j] % p
            a[k] = [(x-multiple*y) % p for x, y in zip(a[k], v)]
        rank += 1
    return rank


def phases(t, p):
    return ((1+t)*pow(1-t, -1, p) % p, (2-t)*pow(t, -1, p) % p, (1-2*t) % p)


def check_unramified_cusp(p):
    """Compare R(p)/R(0) and R(-p)/R(0) in the integral cyclotomic ring."""
    modulus = p*p
    X = nmod_poly([0, 1], modulus)
    phi = nmod_poly([comb(p, j+1) for j in range(p)], modulus)
    z = 1+X
    roots = [z.pow_mod(j, phi) for j in range(p)]
    for t in (p, -p):
        n = d = nmod_poly([1], modulus)
        for u in range(1, p):
            e = -pow(u, -1, p) % p
            n = n*(1-t*roots[-u]).pow_mod(e, phi) % phi
            d = d*(1-t*roots[u]).pow_mod(e, phi) % phi
        diff = (n-(1+2*t*X)*d) % phi
        # v_pi(c_j*pi^j)=j+(p-1)v_p(c_j), with distinct residues modulo p-1.
        assert all(int(diff[j]) % (p*p if j < 2 else p) == 0 for j in range(p-1))


def check_wild_trace(p, coefficients, expected):
    g = nmod_poly(coefficients, p)
    L = nmod_poly([0] + [pow(j, -1, p) for j in range(1, p)], p)
    assert L % g == 0 and g.factor()[1] == [(g, 1)]
    assert all(L(t) for t in range(2, p))
    T = nmod_poly([0, 1], p)
    inverse = (T*(1-T)).pow_mod(p**g.degree()-2, g)
    root_value = ((T+1)*(2*T-1)*(T-2)*inverse) % g
    trace = nmod_poly([], p)
    z = root_value
    for _ in range(g.degree()):
        trace += z
        z = z.pow_mod(p, g)
    derivative = g.derivative()
    formula = (g.degree()+2*int(g[g.degree()-1])-2*int(derivative(0)/g(0))
               -2*int(derivative(1)/g(1))) % p
    assert trace == nmod_poly([expected], p) and z == root_value and formula == expected


def check():
    t = symbols("t")
    rational = Matrix([(1+t)/(1-t), (2-t)/t, 1-2*t])
    s = Matrix([-1, 1, 1])
    assert cancel(s.dot(rational) - (t+1)*(2*t-1)*(t-2)/(t*(1-t))) == 0
    assert cancel(rational[1]-rational[2]-2*(t**2-t+1)/t) == 0
    expected_cusps = ((1, 0, 1), (0, 1, -1), (-1, -1, 0))
    cusp_coordinates = ((0, -1, 1), (-1, 0, 1), (-1, 1, 0))
    orbit_counts = [0, 0, 0, 0]
    primes = list(primerange(5, 500))
    for p in primes:
        def cusp_phase(a, c):
            if not a:
                return 1
            if not c:
                return -1
            assert a == -c
            return 0
        for (a, b, c), row in zip(cusp_coordinates, expected_cusps):
            assert (cusp_phase(a, c), cusp_phase(b, c), cusp_phase(a, b)) == row
            assert s.dot(Matrix(row)) == 0
        for T in range(2, p):
            coords = (-T, T-1, 1)
            rows = [phases(-a*pow(c, -1, p) % p, p)
                    for a, b, c in permutations(coords)]
            actual = rank_mod(rows, p)
            expected = (1 if (T*T-T+1) % p == 0 else
                        2 if (T+1)*(2*T-1)*(T-2) % p == 0 else 3)
            assert actual == expected
            orbit_counts[actual] += 1
    print(f"{len(primes)} primes; rank 1/2/3 parameter counts {orbit_counts[1:]}")
    for p in primerange(5, 50):
        check_unramified_cusp(p)
    check_wild_trace(17, [1, -1, -2, 1], 14)
    check_wild_trace(107, [65, 10, 1], 53)
    print("cusp expansion through pi^(p+1) checked for 13 primes; wild traces 14 and 53")


if __name__ == "__main__":
    check()

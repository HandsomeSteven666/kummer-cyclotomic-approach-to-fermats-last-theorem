"""Exact cyclotomic overlap sieve and checks of the simultaneous three-cycle."""

from functools import cache
from math import gcd, isqrt, prod
from random import Random

from sympy import Symbol, cyclotomic_poly, factorint, primerange, resultant


@cache
def exact_factors(n):
    factors = {int(q): int(e) for q, e in factorint(n).items()}
    assert prod(q ** e for q, e in factors.items()) == n
    for q in factors:
        certify_prime(q)
    return factors


@cache
def certify_prime(n):
    if n < 10000:
        assert n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))
        return
    # For each r^e || n-1, every prime dividing n has r^e | (q-1).
    for r in exact_factors(n - 1):
        witness = next(a for a in range(2, n)
                       if pow(a, n - 1, n) == 1
                       and gcd(pow(a, (n - 1) // r, n) - 1, n) == 1)
        assert 1 < witness < n


def overlap_candidates(p, j):
    x = Symbol("x")
    m = p ** (j - 1)
    phi = cyclotomic_poly(m, x)
    norms = {abs(int(resultant(phi, x ** (r + 1) - x + 1, x)))
             for r in range(1, m) if gcd(r, m) == 1}
    assert 0 not in norms
    return sorted({q for norm in norms for q in exact_factors(norm)
                   if (q - 1) % (m * p) == 0})


def root_of_order(q, p, power):
    order = p ** power
    return next(pow(a, (q - 1) // order, q) for a in range(2, q)
                if pow(a, (q - 1) // p, q) != 1)


def test_candidate(p, j, q):
    order = p ** j
    root = root_of_order(q, p, j)
    zeta = pow(root, order // p, q)
    phases = [pow(zeta, u, q) for u in range(p)]
    fibres = {}
    for u in range(1, order):
        if u % p:
            x = pow(root, u, q)
            fibres.setdefault(pow(x, p, q), []).append(x)

    @cache
    def character(z, d):
        value = prod(pow(phases[u] - z, pow(u, d, p), q)
                     for u in range(1, p)) % q
        return pow(value, (q - 1) // p, q)

    raw_pairs = single_pairs = cubic_pairs = all_pairs = 0
    for y, first in fibres.items():
        second = fibres.get((1 - pow(y, -1, q)) % q, ())
        raw_pairs += len(first) * len(second)
        if not second:
            continue
        for z in first:
            if character(z, 1) != 1:
                continue
            for z_next in second:
                if character(z_next, 1) != 1:
                    continue
                single_pairs += 1
                if p < 7 or character(z, 3) != 1 or character(z_next, 3) != 1:
                    continue
                cubic_pairs += 1
                z_last = -pow(z * z_next, -1, q) % q
                if character(z_last, 3) == 1:
                    all_pairs += 1
    assert raw_pairs > 0
    if p < 7:
        assert single_pairs == 0
    return raw_pairs, single_pairs, cubic_pairs, all_pairs


def three_cycle_test(p, q, count=80):
    mu = root_of_order(q, p, 1)
    phases = [pow(mu, i, q) for i in range(p)]
    v_preimages = {}
    for v in range(1, q):
        v_preimages.setdefault(pow(v, p, q), []).append(v)
    points = [(z, v) for z in range(1, q)
              for v in v_preimages.get((pow(z, p, q) - 1) % q, ())]
    rng = Random(q)

    def weighted(P, z, v):
        a, b, c = P
        t = 1
        for u in range(1, p):
            phase = phases[u]
            A, B = a * phase * v - c, b * phase * v * pow(z, -1, q) + c
            Z = a * phase * z + b
            t = t * pow(B * Z * pow(A, -1, q), u, q) % q
        return t

    def central(z):
        return prod(pow(phases[u] * z - 1, u, q) for u in range(1, p)) % q

    completed = 0
    while completed < count:
        zp, vp = rng.choice(points)
        z, v = rng.choice(points)
        if pow(zp, p, q) == pow(z, p, q):
            continue
        a = rng.randrange(1, q)
        b, c = -a * zp % q, a * vp % q
        nz, nv = v * pow(z, -1, q) % q, -pow(z, -1, q) % q
        multiplier = pow(-z * pow(v, -1, q), (p - 1) // 2, q)
        multiplier = multiplier * (a * z + b) * pow(a * v - c, -1, q) % q
        assert (weighted((b, c, a), nz, nv)
                == weighted((a, b, c), z, v) * pow(multiplier, p, q) % q)
        ratio = central(nz) * pow(central(z), -1, q) % q
        assert pow(ratio, (q - 1) // p, q) == 1
        completed += 1
    return completed


if __name__ == "__main__":
    for p, q in ((5, 401), (7, 1009), (11, 2003), (13, 2861)):
        print("cycle", p, three_cycle_test(p, q), flush=True)
    checked = 0
    for p in primerange(5, 152):
        certify_prime(int(p))
        hits = overlap_candidates(p, 2)
        for q in hits:
            result = test_candidate(p, 2, q)
            print("overlap", p, q, *result, flush=True)
            assert result[-1] == 0
        checked += 1
    print("prime exponents", checked, flush=True)

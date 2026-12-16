"""Certify candidate characteristics shared by the two fixed unit-point tests."""

from functools import cache
from math import comb, prod
from random import Random

from sympy import Poly, Symbol, cyclotomic_poly, primerange, resultant

from verify_cyclic_triangular_roots import exact_factors


def candidates(p):
    x = Symbol("x")
    phi = cyclotomic_poly(p, x)
    sixth = x ** 2 - x + 1
    mult = 2 if p % 6 == 1 else 1
    fp = Poly(x ** p - 1 - (x - 1) ** p, x).exquo(
        Poly(p * x * (x - 1) * sixth ** mult, x))
    assert fp.degree() == p - 3 - 2 * mult
    assert fp.eval(0) == fp.eval(1) == 1
    assert fp.gcd(fp.diff()).degree() == 0
    # In residue characteristic ell, x0 = theta or x0 = theta*zeta,
    # where in the second case zeta may be any primitive p-th root.
    norms = {abs(int(resultant(sixth, fp.as_expr(), x)))}
    for k in range(p):
        b, d = x ** k - 1, x - x ** k
        norm = abs(int(resultant(phi, b ** 2 + b * d + d ** 2, x)))
        assert norm > 0
        norms.add(norm)
    hits = sorted({q for n in norms for q in exact_factors(n)
                   if (q - 1) % (3 * p) == 0})
    if p <= 37:
        # Compare with the independent, full resultant of the two divisors.
        c = abs(int(resultant(fp.as_expr(), x ** (2 * p) - x ** p + 1, x)))
        assert hits == sorted(q for q in exact_factors(c) if (q - 1) % (3 * p) == 0)
    return hits


def surviving_pairs(p, q):
    def primitive(r):
        return next(pow(a, (q - 1) // r, q) for a in range(2, q)
                    if pow(a, (q - 1) // r, q) != 1)

    zeta, omega = primitive(p), primitive(3)
    roots = [pow(zeta, u, q) for u in range(p)]

    @cache
    def passes(h, last_weight):
        for d in range(1, last_weight + 1, 2):
            val = prod(pow(roots[u] - h, pow(u, d, p), q)
                       for u in range(1, p)) % q
            if pow(val, (q - 1) // p, q) != 1:
                return False
        return True

    n_raw = 2 * p * (p - 1)
    results = []
    for weight in (1, 3, 5):
        left = 0
        for v in (omega, omega ** 2 % q):
            bs = [v * t % q for t in roots[1:] if passes(-v * t % q, weight)]
            cs = [v * v * t % q for t in roots
                  if passes(-pow(v * v * t, -1, q) % q, weight)]
            left += sum(passes(-c * pow(b, -1, q) % q, weight)
                        for b in bs for c in cs)
        results.append(left)
    return (n_raw, *results)


def deformed_point_test(p, q, count=40):
    x = Symbol("x")
    zeta = next(pow(a, (q - 1) // p, q) for a in range(2, q)
                if pow(a, (q - 1) // p, q) != 1)
    roots = [pow(zeta, u, q) for u in range(p)]
    values = {}
    for c in range(1, q):
        values.setdefault(pow(c, p, q), []).append(c)
    points = [(1, b, c) for b in range(1, q)
              for c in values.get((-1 - pow(b, p, q)) % q, ())]
    rng = Random(p * q)
    done = 0
    while done < count:
        a, b, c = rng.choice(points)
        s = rng.randrange(1, q)
        ps = Poly(sum(comb(p, i) // p * x ** i for i in range(1, p))
                  + (1 - pow(s, p, q)) * pow(p, -1, q), x, modulus=q)
        num = (a * s - c * x) * (b * zeta * s + c * (x + 1))
        den = (a * zeta * s - c * x) * (b * s + c * (x + 1))
        n = int(ps.resultant(Poly(num, x, modulus=q))) % q
        d = int(ps.resultant(Poly(den, x, modulus=q))) % q
        if not n or not d:
            continue
        grid = 1
        for i, zi in enumerate(roots):
            for k, zk in enumerate(roots):
                power = int(i == 0) - int(i == 1) + int(k == 1) - int(k == 0)
                grid = grid * pow(c + s * (a * zi + b * zk), power, q) % q
        assert grid == n * pow(d, -1, q) % q
        done += 1
    return done


if __name__ == "__main__":
    for p, q in ((5, 401), (7, 1009), (11, 2003), (13, 2861)):
        print("deformed", p, deformed_point_test(p, q), flush=True)
    total = [0] * 4
    candidate_count = 0
    exponent_count = 0
    for p in primerange(11, 152):
        hits = candidates(p)
        results = [surviving_pairs(p, q) for q in hits]
        assert all(row[-1] == 0 for row in results), (p, hits, results)
        counts = list(map(sum, zip(*results))) if results else [0] * 4
        total = [a + b for a, b in zip(total, counts)]
        candidate_count += len(hits)
        exponent_count += 1
        print(p, len(hits), *counts, flush=True)
    print("totals", exponent_count, candidate_count, *total, flush=True)

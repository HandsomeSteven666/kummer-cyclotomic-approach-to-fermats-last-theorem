"""Exact fixed-multiplier certificates and independent signed LTE checks."""

from math import gcd, prod
from flint import fmpz, fmpz_poly


def multipliers(k):
    polynomial = fmpz_poly.cyclotomic(k)
    x = fmpz_poly([0, 1])
    powers = [x**i % polynomial for i in range(k)]
    units = [s for s in range(k) if gcd(s, k) == 1]
    norms, seen = set(), set()
    for a in range(k):
        for b in range(k):
            if (a, b) in seen:
                continue
            seen.update(((a * s) % k, (b * s) % k) for s in units)
            element = 1 + powers[a] - powers[b]
            if not element:
                assert (3 * a) % k == 0 and a != 0 and (b - 2 * a - k // 2) % k == 0
                continue
            norm = abs(polynomial.resultant(element))
            assert norm
            norms.add(norm)
    candidates = set()
    for n in norms:
        factors = n.factor()
        assert prod(q**e for q, e in factors) == n and all(q.is_prime() for q, _ in factors)
        for q, _ in factors:
            p, remainder = divmod(q - 1, k)
            if remainder == 0 and p >= 7 and k % p and p.is_prime():
                candidates.add(int(p))
    for p in candidates:
        assert pow(2, p - 1, p * p) != 1
    return candidates


def valuation(n, r):
    assert n
    v = 0
    while n % r == 0:
        n //= r
        v += 1
    return v


def check_lte():
    checks = 0
    for p in (5, 7, 11):
        for n in (3, 5, 7, 9, 15, 27):
            for x in range(-7, 8):
                for y in range(1, 7):
                    if not x or gcd(x, y) != 1 or (x**n + y**n) * x * y % p == 0:
                        continue
                    first, second, total = x + y, x**p + y**p, x**(n*p) + y**(n*p)
                    assert gcd(first, second // first) == 1
                    for term in (first, second):
                        for r, _ in fmpz(abs(term)).factor():
                            r = int(r)
                            assert valuation(total, r) == valuation(term, r) + valuation(n, r)
                    checks += 1
    return checks


if __name__ == "__main__":
    sets = [multipliers(k) for k in range(6, 601, 6)]
    candidates = set.union(*sets)
    assert len(sets) == 100
    print("multipliers", len(sets), "distinct candidate exponents", len(candidates), "maximum", max(candidates))
    print("signed valuation checks", check_lte())

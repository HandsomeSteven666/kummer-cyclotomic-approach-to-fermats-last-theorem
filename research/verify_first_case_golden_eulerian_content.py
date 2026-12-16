"""Compare all six direct moment sums with the integral content and test (5)."""

from itertools import product
from math import comb, gcd

from sympy import primerange


def golden_contents(limit):
    eulerian = [1]
    contents = {}
    for n in range(1, limit + 1):
        u, v = 0, 0
        for coefficient in reversed(eulerian):
            u, v = coefficient + v, u + v
        contents[n] = gcd(u, v)
        old = [0] + eulerian + [0]
        eulerian = [(j + 1) * old[j + 1] + (n - j + 1) * old[j]
                    for j in range(n + 1)]
    return contents


def six_moment_test(limit):
    contents = golden_contents(limit)
    assert contents[9] == 139 and contents[11] == 59
    checks = 0
    zero_pairs = []
    for p in primerange(7, limit + 1):
        roots = [x for x in range(p) if (x * x - x - 1) % p == 0]
        if not roots:
            continue
        t = roots[0]
        z = pow(t, -1, p)
        orbit = {t, -t % p, z, -z % p, t * t % p, z * z % p}
        assert len(orbit) == 6
        powers = {x: [pow(x, a, p) for a in range(1, p)] for x in orbit}
        for m in range(2, p - 1):
            weights = [pow(a, m - 1, p) for a in range(1, p)]
            vanishes = all(sum(w * v for w, v in zip(weights, row)) % p == 0
                           for row in powers.values())
            assert vanishes == (contents[m - 1] % p == 0)
            if vanishes:
                zero_pairs.append((p, m))
            checks += 1
    return checks, zero_pairs


def gap_test():
    cases = 0
    for p in (3, 5, 7, 11):
        for d in range(min(p, 5)):
            for lower in product(range(p), repeat=d):
                polynomial = [*lower, 1]
                at_minus_one = [sum(comb(b, j) * (-1)**(b-j) * polynomial[b]
                                    for b in range(j, d + 1)) % p for j in range(d + 1)]
                allowed = [j for j in range(d + 1) if polynomial[j] or at_minus_one[j]]
                previous = -1
                for i, j in enumerate(allowed):
                    assert j - previous <= len(allowed) - i
                    previous = j
                assert d + 1 <= len(allowed) * (len(allowed) + 1) // 2
                cases += 1
    return cases


if __name__ == "__main__":
    checks, zeros = six_moment_test(199)
    print("Six-point weights checked:", checks, "inactive (p, m):", zeros)
    print("Two-centre monic polynomials checked:", gap_test())

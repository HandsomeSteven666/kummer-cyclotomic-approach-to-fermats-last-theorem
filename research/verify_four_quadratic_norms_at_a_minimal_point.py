"""Exact arithmetic for the four norms, the reflected lines and the wild cusp."""

from collections import Counter
from itertools import combinations, product
from math import gcd

from verify_first_case_eisenstein_root_descent import multiply, norm, power
from verify_cube_coordinate_eisenstein_descent import frobenius, valuation


def check_lines(counts):
    for a, b in product(range(-12, 13), repeat=2):
        beta = a, b
        if gcd(a, b) != 1 or norm(beta) <= 1 or norm(beta) % 3 == 0:
            continue
        for p, lam in product((5, 7, 11, 13, 17, 19), ((1, 0), (1, -1))):
            old = multiply(lam, power(beta, p))
            new = multiply(lam, frobenius(beta, p))
            d, e = old
            u, v = new
            for big, small in zip((d, e, d + e, d - e), (u, v, u + v, u - v)):
                if not big or not small:
                    assert big == small == 0
                    continue
                quotient, rem = divmod(big, small)
                assert rem == 0
                assert gcd(small, quotient) == (p if small % p == 0 else 1)
                assert valuation(big, 3) == valuation(small, 3)
                assert (big % p == 0) == (small % p == 0)
                assert valuation(big, p) == valuation(small, p) + int(small % p == 0)
                counts["nonzero reflected lines"] += 1


def check_supports(counts):
    for a, b in product(range(-80, 81), repeat=2):
        c = -a - b
        if not a * b * c or gcd(a, b) != 1:
            continue
        q = [d*d - d*e + e*e for d, e in ((a, b), (b, c), (c, a))]
        v = a*a + a*b + b*b
        assert all(gcd(v, t) == 1 for t in q)
        intersections = [gcd(s, t) for s, t in combinations(q, 2)]
        assert set(intersections) <= {1, 7} and intersections.count(7) <= 1
        for f in q + [v]:
            normalized = f // gcd(3, f)
            assert gcd(normalized, 3*a*b*c) == 1
        counts["primitive triples"] += 1
        counts["collisions at seven"] += intersections.count(7)


def check_wild(counts):
    for p, h, a in product((5, 7, 11, 13, 17), range(1, 4), (1, 2, 3, 4)):
        cap = p**(p*h)
        c = cap
        b = -a - c
        for (d, e), leading in zip(((a, b), (b, c), (c, a), (a, -b)),
                                   ((1, -1), (-1, 0), (0, 1), (1, 1))):
            assert (d - a*leading[0]) % cap == (e - a*leading[1]) % cap == 0
            assert gcd(norm(leading), p) == 1
            t, u = leading
            assert power(leading, 6) == power((t-u, -u), 6)
            counts["wild leading terms"] += 1


def check_seventh_order(counts):
    # After clearing the four denominators the derivative identity has degree at most six.
    for z in range(7):
        a = z*z + 3*z + 3
        b = 3*z*z + 3*z + 1
        c = z*z - z + 1
        d = z*z + z + 1
        assert 27*b*c*d - a*c*d - a*b*d - 7*a*b*c == 56*z**6
    for p, h in product((5, 7, 11, 13, 17, 19), (1, 2, 3)):
        z = p**(p*h)
        scale = z**7
        modulus = scale * p**3
        # P = numerator / conjugate(numerator).  The rational factor 3^27 cancels.
        numerator = multiply(power((3+z, -z), 27), power((1+z, z), 7))
        numerator = multiply(numerator, (1+2*z, z))
        u, v = multiply(numerator, (1, z))
        denominator = u-v, -v
        delta = -1, -2
        leading = multiply(delta, denominator)
        difference = 3*v, 6*v
        assert all((actual - 8*scale*term) % modulus == 0
                   for actual, term in zip(difference, leading))
        assert valuation(v, p) == 7*p*h
        counts["seventh-order local checks"] += 1


def main():
    counts = Counter()
    check_lines(counts)
    check_supports(counts)
    check_wild(counts)
    check_seventh_order(counts)
    for label, count in sorted(counts.items()):
        print(f"{label}: {count}")


if __name__ == "__main__":
    main()

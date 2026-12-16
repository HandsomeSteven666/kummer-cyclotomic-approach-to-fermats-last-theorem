"""Finite checks for the six axis/midpoint distances and interpolation rows."""

from itertools import combinations, product
from math import gcd


def valuation(n, p):
    assert n
    v = 0
    while n % p == 0:
        v += 1
        n //= p
    return v


def determinant(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum((-1) ** j * a * determinant(
        [r[:j] + r[j+1:] for r in rows[1:]]
    ) for j, a in enumerate(rows[0]))


def check_distances(p, h):
    count = 0
    # These inputs realize the exact local Fermat branch up to p^(ph+1).
    for a, u, lift in product((1, 2, -2), (1, 2, -1), (0, 1)):
        c = p**h * u
        t = -pow(u, p, p) * pow(a, 1-p, p) % p
        b = -a + p**(p*h-1)*(t + p*lift)
        assert (pow(a, p, p**(p*h+1)) + pow(b, p, p**(p*h+1))
                + pow(c, p, p**(p*h+1))) % p**(p*h+1) == 0
        g = gcd(a+b+c, a*b+b*c+c*a)
        values = [a*a+a*c+c*c, a*a-b*c,
                  b*b+b*c+c*c, b*b-a*c,
                  a*a+a*b+b*b, c*c-a*b]
        assert all(x % g == 0 and x % p for x in values)
        values = [x//g for x in values]
        for i, j in combinations(range(6), 2):
            assert valuation(values[i]-values[j], p) == (2*h if i//2 == j//2 else h)
            count += 1
    return count


def check_interpolation(p):
    count = 0
    for k in (4, 5):
        rows = [[pow(j, i, p) for i in range(k)] for j in range(5)]
        rows.append([0] * (k-1) + [1])
        for picked in combinations(rows, k):
            assert determinant(picked) % p
            count += 1
    return count


def check_old_rows(p):
    # At layer h the known midpoint witnesses always make the W row present.
    # Normalize u/p at the first separating digit to one.  Variables encode
    # the residues of the common block C,A and 2L-e in the ambiguous digit.
    count = 0
    for cx, ax, k in product(range(p), repeat=3):
        visible = [bool(cx or ax), bool((k-cx) % p or ax),
                   bool((k+1-cx) % p or (1+ax) % p),
                   bool((k-1-cx) % p or (1+ax) % p)]
        assert sum(visible) >= 3 or visible == [False, False, True, True]
        if k:
            assert sum(visible) >= 3
        count += 1
    return count


if __name__ == "__main__":
    primes = (5, 7, 11, 13, 17, 19)
    print("Exact valuations of pairwise differences:",
          sum(check_distances(p, h) for p in primes for h in (3, 4, 5)))
    print("Invertible interpolation minors:",
          sum(check_interpolation(p) for p in primes))
    print("First-digit patterns for the four old non-midpoint rows:",
          sum(check_old_rows(p) for p in primes))

"""Verify the six Eisenstein forms, the Fourier decomposition and the Lucas examples."""
from itertools import combinations, permutations, product
from math import gcd, isqrt, prod


def mul(x, y, m):
    a, b = x
    c, d = y
    return (a * c - b * d) % m, (a * d + b * c - b * d) % m


def scale(x, k, m):
    return tuple(k * a % m for a in x)


def add(x, y, m):
    return tuple((a + b) % m for a, b in zip(x, y))


def power(x, n, m):
    value = (1, 0)
    while n:
        if n % 2:
            value = mul(value, x, m)
        x = mul(x, x, m)
        n //= 2
    return value


def verify_forms_and_fourier(p):
    rho = (0, 1)
    q = p * p
    forms = points = 0
    for a, b in product(range(1, p), repeat=2):
        c = -a - b
        beta = (b, -a)
        bar = (a + b, a)
        numerators = ((a, 2*a), (b, -b), (-2*c, -c),
                      (b-c, 0), (a-c, a-c), (0, a-b))
        for j, expected in enumerate(numerators):
            eta = scale(power(rho, j % 3, q), 1 if j < 3 else -1, q)
            actual = add(bar, scale(mul(eta, beta, q), -1, q), q)
            assert actual == scale(expected, 1, q)
            forms += 1
    # Projectively set b=1. Work in the full quadratic algebra, also when split.
    for a in range(1, p):
        norm = (a*a + a + 1) % p
        if not norm:
            continue
        beta = (1, -a)
        z = scale(mul(beta, beta, p), pow(norm, -1, p), p)
        assert power(z, p - (1 if p % 3 == 1 else -1), p) == (1, 0)
        rows = [(0, 0)]*6
        for k in range(1, p):
            term = scale(power(z, k, p), pow(k, -1, p), p)
            rows[k % 6] = add(rows[k % 6], term, p)
        for j in range(6):
            eta = scale(power(rho, j % 3, p), 1 if j < 3 else -1, p)
            x = mul(eta, z, p)
            direct = fourier = (0, 0)
            for k in range(1, p):
                direct = add(direct, scale(power(x, k, p), pow(k, -1, p), p), p)
            for k, row in enumerate(rows):
                fourier = add(fourier, mul(power(eta, k, p), row, p), p)
            assert direct == fourier
        points += 1
    return forms, points


def rank_mod(rows, p):
    matrix = [list(row) for row in rows]
    rank = 0
    for j in range(4):
        k = next((i for i in range(rank, len(matrix)) if matrix[i][j]), None)
        if k is None:
            continue
        matrix[rank], matrix[k] = matrix[k], matrix[rank]
        pivot = matrix[rank]
        for row in matrix[rank+1:]:
            factor = row[j] * pow(pivot[j], -1, p)
            row[:] = [(x-factor*y) % p for x, y in zip(row, pivot)]
        rank += 1
    return rank


def lucas(n, modulus=None):
    a, b = 0, 1
    for _ in range(n):
        a, b = b, 4*b-7*a
        if modulus:
            b %= modulus
    return a


def prime_by_trial(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


def check_quartic_resultants():
    maps = (((0, 1), (1, 0)), ((1, -1), (1, 0)), ((1, 0), (0, 1)),
            ((1, 0), (1, -1)), ((-1, 1), (0, 1)), ((0, 1), (-1, 1)))
    signs = [(perm, (-1)**sum(perm[i] > perm[j] for i, j in combinations(range(6), 2)))
             for perm in permutations(range(6))]
    expected = (({7, 169}, {13, 49}, {9}), ({4, 100}, {5, 25}, {4}),
                ({7, 49}, {1, 9}, {1}))
    for i, k in enumerate((1, 0, -1)):
        f = [1, -2, 1-k, k, 1]
        for j, ell in enumerate((1, 0, -1)):
            values = set()
            for (a, b), (c, d) in maps:
                g = [b*b + ell*b*d + d*d,
                     2*a*b + ell*(a*d+b*c) + 2*c*d,
                     a*a + ell*a*c + c*c]
                matrix = [[0]*shift + f + [0]*(1-shift) for shift in range(2)]
                matrix += [[0]*shift + g + [0]*(3-shift) for shift in range(4)]
                det = sum(sign * prod(row[col] for row, col in zip(matrix, perm))
                          for perm, sign in signs)
                values.add(abs(det))
            assert values == expected[i][j]


if __name__ == "__main__":
    totals = [verify_forms_and_fourier(p) for p in (5, 7, 11, 13, 17, 19, 23, 31, 37)]
    rows = ((1, 1, 1, 1), (1, 0, 0, 1), (0, 1, 0, 1), (0, 0, 1, 1), (0, 0, 0, 1))
    for p, k in product((5, 7, 11), range(6)):
        for chosen in combinations(rows, k):
            assert rank_mod(chosen, p) == min(k, 4)
    n = 101789339638922239
    assert lucas(41) == -n
    factors = (2, 3, 41, 311, 1697, 784016059)
    fac_product = 1
    for q in factors:
        assert prime_by_trial(q)
        fac_product *= q
        assert gcd(pow(3, (n-1)//q, n)-1, n) == 1
    assert fac_product == n-1 and pow(3, n-1, n) == 1
    p = 491531
    assert prime_by_trial(p) and pow(7, p-1, p*p) == 1
    assert lucas(p+1, p*p) == p*131116
    check_quartic_resultants()
    print("Six numerator identities:", sum(x for x, _ in totals))
    print("Projective angles checked in the quadratic algebra:", sum(y for _, y in totals))
    print("All 32 support patterns for p=5,7,11, Lucas certificates and 54 resultants passed.")

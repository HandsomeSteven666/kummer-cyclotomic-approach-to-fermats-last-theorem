"""Checks for (S1)-(S14) on signed labels.

Only finite field linear algebra is used. An array in the kernel of the top
coefficient test need not be a cup product or come from an integral point.
Run python -X utf8 research/verify_signed_cup_inversion.py
"""
from functools import lru_cache
from itertools import combinations
from math import comb
from random import Random
from flint import nmod_mat


def center(A, p):
    # Rows and columns are indexed by 1,...,p-1.  Their reciprocal length is -1.
    rows = [-sum(row) % p for row in A]
    cols = [-sum(col) % p for col in zip(*A)]
    mean = -sum(rows) % p
    return [[(x-rows[i]-cols[j]+mean) % p for j, x in enumerate(row)]
            for i, row in enumerate(A)]


def evaluate(T, p):
    def t(x, y):
        return T[x-1][y % p-1] if y % p else 0

    I = range(1, p)
    return [[(t(i, i-j)-t(j, i-j)-t(i, i)+t(j, j)-t(i, j)+t(j, i)) % p
             for j in I] for i in I]


def inverse(B, p):
    def b(x, y):
        return B[x % p-1][y % p-1]

    C = []
    for k in range(1, p):
        out = [0]*(p-1)
        for r in range(1, p-1):
            i, j = r*k % p, (-(r+1)*k) % p
            change = (b(i, -j)-b(j, -k)-b(k, -i))*((p+1)//2) % p
            out[-j] = (out[i-1]-change) % p
        C.append(out)
    return center(C, p)


def check_inverse(p, rng):
    I = range(1, p)
    # Start from both sides, never using the binomial expansion for these tests.
    A = [[rng.randrange(p) for _ in I] for _ in I]
    T = center([[A[min(i, p-i)-1][min(j, p-j)-1] for j in I] for i in I], p)
    U = evaluate(T, p)
    assert inverse(U, p) == inverse(center(U, p), p) == T
    V = [[(A[i][j]-A[j][i]+A[-1-i][-1-j]-A[-1-j][-1-i]) % p
          for j in range(p-1)] for i in range(p-1)]
    W = inverse(V, p)
    assert W == W[::-1] and all(row == row[::-1] for row in W)
    assert center(evaluate(W, p), p) == center(V, p)


def coeff(h, i, p):
    return 0 if i >= 2*h else (-1)**i*comb(2*h, i) % p


def block(p, n):
    g = p//2
    # Only the leading block with total exponent 2n, before wrapping down.
    R = range(max(1, n-g+1), min(g, n))
    K = range(max(1, 2*n-2*g+1), n)
    assert len(R) == len(K)
    M = [[(coeff(n-r, 2*n-i, p)-coeff(n-r, i, p)) % p for r in R] for i in K]
    return R, K, nmod_mat(M, p)


@lru_cache(maxsize=None)
def inverse_block(p, n):
    R, K, M = block(p, n)
    C = M.inv()
    return {r: {(i//2, n-i//2): int(C[k, l]) for l, i in enumerate(K)
                if i % 2 == 0 and C[k, l]} for k, r in enumerate(R)}


def top_kernel(p, N, S):
    """Dimension of the top triple kernel with allowed label frequencies S."""
    triples = [t for t in combinations(S, 3) if sum(t) == N]
    if not triples:
        return 0, 0, []
    rows = {}
    for q, (a, b, c) in enumerate(triples):
        for i, j, k in ((a, b, c), (b, c, a), (c, a, b)):
            for r, row in inverse_block(p, j+k).items():
                # T(i,r,h) + T(r,i,h) must vanish.
                x = (row.get((j, k), 0)-row.get((k, j), 0)) % p
                if x:
                    v = rows.setdefault(tuple(sorted((i, r))), [0]*len(triples))
                    v[q] = (v[q]+x) % p
    M = nmod_mat(list(rows.values()), p)
    V, dim = M.nullspace()
    assert (M*V).rank() == 0
    support = [t for i, t in enumerate(triples) if any(V[i, j] for j in range(dim))]
    return len(triples), dim, support


def check_pair(p, a, b):
    # Every three-element set has a pair of one of the tested kinds.
    g = p//2
    n = a+b
    if a == 1 and b >= 3:
        rows = (1, 3)
    elif 2 <= a < b <= g-2:
        d = max(0, n-g)
        rows = (2*d+1, 2*d+2)
    else:
        return False
    assert all(0 < i < n and i != 2*a and 2*n-i < 2*g for i in rows)
    A = [[(coeff(h, 2*n-i, p)-coeff(h, i, p)) % p for h in (a, b)] for i in rows]
    assert (A[0][0]*A[1][1]-A[0][1]*A[1][0]) % p != 0
    return True


def main():
    rng = Random(220261213)
    primes = [n for n in range(5, 402) if all(n % d for d in range(2, int(n**0.5)+1))]
    matrices = tested_pairs = triples = 0
    for p in primes:
        g = p//2
        S = range(1, g)
        if p <= 101:
            for _ in range(2):
                check_inverse(p, rng)
            for n in range(2, 2*g-1):
                R, K, M = block(p, n)
                assert M.rank() == len(R)
                matrices += 1
        good = {(a, b) for a, b in combinations(S, 2) if check_pair(p, a, b)}
        tested_pairs += len(good)
        for a, b, c in combinations(S, 3):
            assert ((a, c) if a == 1 else (a, b)) in good
            triples += 1
    print("primes", len(primes), "diagonal blocks", matrices,
          "two-column minors", tested_pairs, "triples", triples, flush=True)
    for p, N in ((29, 14), (37, 27), (43, 13), (67, 67)):
        n, dim, support = top_kernel(p, N, range(1, p//2))
        print("formal top", p, N, n, dim, len(support))
        if p == 67:
            assert (n, dim, len(support)) == (70, 1, 70)
            assert {i for t in support for i in t} == set(range(4, 33))
            assert top_kernel(67, 67, range(5, 33))[1] == 0


if __name__ == "__main__":
    main()

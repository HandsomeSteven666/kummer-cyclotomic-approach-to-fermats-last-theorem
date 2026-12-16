"""Independent finite field checks for (R15)-(R21).

Use formal frequencies only. No tested input is claimed to be a Fermat point.
Run python -X utf8 research/verify_multi_edge_moments.py.
"""
from itertools import combinations
from math import comb
from flint import nmod_mat


def primes_until(bound):
    return [p for p in range(17, bound+1) if
            all(p % d for d in range(2, int(p**0.5)+1))]


def check_shifts(p):
    # The exponent vector of the h-th factor after a shift, including carries.
    for t in range(p):
        assert all(-((h-t) % p)+h == t-p*(h < t) for h in range(p))
        for u in range(p):
            assert (t+u) % p == t+u-p*int(t+u >= p)
        assert sum(h*pow(h, 2, p) for h in range(1, p)) % p == 0
        assert all(sum(h*pow(h, k, p) for h in range(1, p)) % p == 0
                   for k in range(2, p-1, 2))


def real_rows(p, a, b):
    g, n = p//2, a+b
    rows = range(a-2, a+1)

    def c(h, i):
        return 2*comb(2*h, 2*i) if 0 < i < h else 0

    def col(v):
        h = (n-v) % g
        return [(c(h, (n-i) % g)-c(h, i)) % p for i in rows]

    A, B = col(a), col(b)
    assert (A[0]*B[1]-A[1]*B[0]) % p
    if b < g-1:
        # Every additional column permitted by (R19).
        assert all(not any(col(v)) for v in range(b+2, min(g, n+1)))


def signed_rows(p, a, b):
    g, n = p//2, a+b
    if b < g-1:
        rows, degree = (2*a-2, 2*a-1), 2*n
    elif a < g-2:
        rows, degree = (2*a-1, 2*a+1), 2*n
    else:
        rows, degree = (1, 2), 2*(n-g)

    def c(h, i):
        return (-1)**i*comb(2*h, i) if 0 < i < 2*h else 0

    def col(h):
        return [(c(h, degree-i)-c(h, i)) % p for i in rows]

    A, B = col(a), col(b)
    assert (A[0]*B[1]-A[1]*B[0]) % p
    if a == g-2:
        assert [x % p for x in (30, 55, 18, 22)] == A+B


def direct(p, T, signed):
    # Evaluate every off-diagonal entry of the columns from the original
    # differences of cyclotomic labels. No binomial expansion or Fourier blocks.
    g = p//2
    I = range(1, p if signed else g+1)
    a, b = T[:2]
    rows = []
    for i, j in combinations(I, 2):
        def c(t):
            return [pow(t, 2*h, p) for h in range(1, g)]
        f = [(x-y-z) % p for x, y, z in zip(c(i-j), c(i), c(j))]
        if not signed:
            f = [(x+y-z-w) % p for x, y, z, w in zip(f, c(i+j), c(i), c(j))]
        vals = [(pow(i, 2*v, p)-pow(j, 2*v, p))*x % p for v in T for x in f]
        if signed:
            # Modulo single-variable differences, the stronger assertion.
            vals += [(x-y) % p for x, y in zip(c(i), c(j))]
        target = (pow(i, 2*a, p)*pow(j, 2*b, p)-pow(i, 2*b, p)*pow(j, 2*a, p)) % p
        rows.append(vals+[target])
    A = nmod_mat(rows, p)
    C = nmod_mat([row[:-1] for row in rows], p)
    assert A.rank() == C.rank()+1


def main():
    pairs = tests = 0
    primes = primes_until(211)
    for p in primes:
        g = p//2
        check_shifts(p)
        for a, b in combinations(range(6, g), 2):
            pairs += 1
            real_rows(p, a, b)
            signed_rows(p, a, b)
            if p <= 37:
                direct(p, [a, b] + list(range(b+2, min(a+b+1, g))), False)
                direct(p, [a] + list(range(b, g)), True)
                tests += 2
    print(len(primes), "primes,", pairs, "pairs in each family,", tests,
          "direct span tests")


if __name__ == "__main__":
    main()

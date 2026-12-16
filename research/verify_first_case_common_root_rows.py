"""Check all coefficients of the two-denominator identity including coincidences.

Use python -X utf8 research/verify_first_case_common_root_rows.py
No Fermat point is assumed: the full product and the last summand are kept.
The trace calculation is in F_p[Y]/(Y^b-u) even for nonsplit polynomials.
"""
from functools import lru_cache
from math import comb, gcd
from collections import Counter
from flint import fmpq


def fermat(a, p):
    assert a % p
    return (pow(a, p-1, p*p)-1)//p


def diagonal(i, p):
    if i == p-2:
        return 0
    c = -fmpq.bernoulli(i+1)/(i+1)
    return int(c.p)*pow(int(c.q), -1, p) % p


@lru_cache(maxsize=None)
def fbase(t, p):
    return tuple(sum(pow(n, j, p)*pow(t, n, p) for n in range(p))
                 *pow(1-t, -1, p) % p for j in range(p-1))


class Algebra:
    """Dense coefficient arrays in F_p[Y]/(Y^b-u)."""
    def __init__(self, b, u, p):
        self.b, self.u, self.p = b, u, p

    def power(self, j, t):
        # z = Y^j/t
        q, r = divmod(j, self.b)
        return r, pow(self.u, q, self.p)*pow(t, -1, self.p) % self.p

    def mult(self, v, w):
        b, p = self.b, self.p
        C = [0]*(2*b)
        for i, x in enumerate(v):
            if x:
                for j, y in enumerate(w):
                    C[i+j] += x*y
        return [(C[i]+self.u*C[b+i]) % p for i in range(b)]

    def series(self, a, t):
        # f_j(z) = [sum_{i=0}^{p-1} i^j z^i] / (1-z^p),
        # with f_j(1) replaced by the regular part.
        b, p = self.b, self.p
        n = b//gcd(a, b)
        scalar = self.power(a*n, pow(t, n, p))[1]
        E, D = [0]*b, [0]*b
        for k in range(n):
            h, c = self.power(a*p*k, pow(t, p*k, p))
            if scalar == 1:
                E[h] = c*pow(n, -1, p) % p
                D[h] = (n-1-2*k)*pow(2, -1, p)*E[h] % p
            else:
                D[h] = c*pow(1-scalar, -1, p) % p
        w = [0]*b
        w[0] = 1
        h, c = self.power(a*p, pow(t, p, p))
        w[h] -= c
        assert self.mult(D, w) == [(int(i == 0)-x) % p for i, x in enumerate(E)]
        assert not any(self.mult(D, E))
        assert self.mult(E, E) == E
        ans = []
        for j in range(p-1):
            v = [0]*b
            for i in range(p):
                h, c = self.power(a*i, pow(t, i, p))
                v[h] += c*pow(i, j, p)
            Z = self.mult(v, D)
            ans.append([(z+diagonal(j, p)*e) % p for z, e in zip(Z, E)])
        return ans


@lru_cache(maxsize=8000)
def trace(a, b, t, u, p, invert):
    R = Algebra(b, u, p)
    A, B = R.series(1, 1), R.series(a, t)
    result = []
    for i, w in enumerate(B):
        if invert:
            w = [(-1)**(i+1)*z for z in w]
            w[0] += int(i == 0)
        result.append(b*R.mult(A[p-2-i], w)[0] % p)
    return tuple(result)


def common(a, b, t, u, p):
    d = gcd(a, b)
    a0, b0 = a//d, b//d
    if pow(t, b0, p) != pow(u, a0, p):
        return 0, False
    k = pow(a0, -1, b0)
    h = (1-a0*k)//b0
    w = pow(t, k, p)*pow(u, h, p) % p
    assert w != 1 and pow(w, a0, p) == t and pow(w, b0, p) == u
    return d*pow(1-w, -1, p) % p, sum(pow(x, d, p) == w for x in range(p)) != d


def verify(a, b, t, u, p, stats):
    A, B = fbase(t, p), fbase(u, p)
    x = trace(a, b, t, u, p, False)
    y = trace(b, a, u, t, p, True)
    Z, nonsplit = common(a, b, t, u, p)
    N = p-2
    for j in range(N+1):
        product = sum(comb(N-j, k)*pow(a, N-j-k+1, p)*pow(b, j+k+1, p)
                      *A[N-j-k]*B[j+k] for k in range(N-j+1))
        left = sum(comb(j, i)*pow(a, i+1, p)*x[i] for i in range(j+1))
        right = pow(b, j+1, p)*y[j]+a*B[N]
        endpoint = int(j == N)*(fermat(a, p)-fermat(b, p))*Z
        assert (left+product-right-endpoint) % p == 0, (p, a, b, t, u, j)
        stats["rows"] += 1
        stats["coincident_rows"] += int(Z != 0)
        stats["nonsplit_common_rows"] += int(nonsplit)
        stats["nonzero_endpoint"] += int(endpoint % p != 0)


def main():
    stats = Counter()
    for p in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        tests = set()
        for a in range(1, 10):
            for b in range(1, 13):
                if a*b % p == 0:
                    continue
                tests.add((a, b, 2, 3))
                d = gcd(a, b)
                for w in (2, 3, p-1, p//2):
                    t, u = pow(w, a//d, p), pow(w, b//d, p)
                    if t != 1 and u != 1:
                        tests.add((a, b, t, u))
        for test in sorted(tests):
            verify(*test, p, stats)
        trace.cache_clear()
    print(dict(stats))
    assert all(stats[t] for t in ("nonzero_endpoint", "nonsplit_common_rows"))


if __name__ == "__main__":
    main()

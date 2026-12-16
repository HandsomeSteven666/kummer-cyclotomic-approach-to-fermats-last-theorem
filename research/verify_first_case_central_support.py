"""Exact checks on the change of modulus and the short central support test.

All prime fields here are examples for the linear identities. No example
assumes that an integer Fermat point exists. Requires python-flint.
"""
from functools import lru_cache
from itertools import combinations
from math import gcd, isqrt
from flint import nmod_mat


def prime(x):
    return x >= 2 and all(x % i for i in range(2, isqrt(x)+1))


def factors(n):
    return [i for i in range(2, n+1) if n % i == 0 and prime(i)]


def phi(n):
    out = n
    for ell in factors(n):
        out = out//ell*(ell-1)
    return out


def divisors(n):
    return [i for i in range(1, n+1) if n % i == 0]


def mu(n):
    f = factors(n)
    return 0 if any(n % (i*i) == 0 for i in f) else (-1)**len(f)


def gen(p):
    ps = factors(p-1)
    return next(x for x in range(2, p) if all(pow(x, (p-1)//l, p) != 1 for l in ps))


def change_of_modulus():
    counts = [0]*4
    for p in [43, 67, 103, 127]:
        H = [0]
        for i in range(1, p):
            H.append((H[-1]+pow(i, -1, p)) % p)

        def fq(a):
            return (pow(a, p-1, p*p)-1)//p

        @lru_cache(None)
        def D(r):
            # D_r([kp]_r) = -H_floor(kp/r)/r
            return [-(pow(r, -1, p)*H[(j*pow(p, -1, r) % r)*p//r]) % p
                    for j in range(r)]

        @lru_cache(None)
        def C(r, t):
            A = D(r)
            v = [pow(t, j, p) for j in range(r)]
            return [sum(v[j]*A[s*j % r] for j in range(1, r)) % p
                    for s in range(r)]

        def R(a, t):
            return sum(pow(t, j, p) for j in range(a)) % p

        for r in range(2, min(67, p)):
            if prime(r):
                assert sum(D(r)) % p == fq(r)
            for d in divisors(r):
                m = r//d
                div = divisors(d)
                for j in range(m):
                    assert sum(D(r)[j::m]) % p == (D(m)[j]+fq(d)*pow(m, -1, p)) % p
                    counts[0] += 1
                terms = {}
                for u in [2, 5, p-1]:
                    L = 0
                    if len(factors(d)) == 1:
                        ell = factors(d)[0]
                        L = fq(ell)*(R(r, u)-R(m, pow(u, d, p)))*pow(m, -1, p) % p
                    vals = []
                    for x in range(m):
                        left = sum(mu(d//a)*R(d//a, pow(u, m*a, p)) *
                                   sum(C(m*a, u)[x::m]) for a in div)
                        right = sum(mu(a)*C(m, pow(u, d, p))[a*x % m] for a in div)
                        assert (left-right-L) % p == 0
                        counts[1] += 1
                        counts[2] += bool(L)
                        vals.append((left-L) % p)
                    terms[u] = vals
                for i in range(1, m):
                    if gcd(i, m) != 1:
                        continue
                    for t, u in combinations(terms, 2):
                        f = sum(pow(t, d*(i*x % m), p)*terms[u][x] for x in range(m))
                        g = sum(pow(u, d*(i*x % m), p)*terms[t][x] for x in range(m))
                        assert (f-g) % p == 0
                        counts[3] += 1
    return counts


def support_matrix(p, r, w, T, extra):
    assert (r-w) % 2 == 0
    s0 = [i for i in range((r-w)//2, (r+1)//2) if gcd(i, r) == 1]
    cols = [(j, i) for j in range(3) for i in s0]
    if not cols:
        return None
    assert len(set(T+[pow(x, -1, p) for x in T])) == 6
    assert T[0]*T[1]*T[2] % p == p-1

    def pair(t, a, mod):
        return (pow(t, a % mod, p)+pow(t, -a % mod, p)) % p

    rows = []
    # Use only i = 2j in the unrestricted exchange.
    for a, b in combinations(range(3), 2):
        for j in range(1, 2*(w+1)+1):
            rows.append([(pair(T[b], i*2*j, r) if k == a else
                          -pair(T[a], i*2*j, r) if k == b else 0) % p
                         for k, i in cols])
    if extra:
        m = r//2
        for a in range(3):
            for i in range(1, (r-1)//w+1):
                if gcd(i, m) == 1:
                    rows.append([pair(T[a], i*(m-j), m) if k == a else 0
                                 for k, j in cols])
    return len(cols)-nmod_mat(rows, p).rank()


def support_checks():
    counts = [0, 0]
    for p in [503, 1019, 2027, 4091]:
        assert prime(p)
        for t in range(2, 13):
            u = pow(1-t, -1, p)
            T = [t, u, -pow(t*u, -1, p) % p]
            if len(set(T+[pow(x, -1, p) for x in T])) != 6:
                continue
            D = next(d for d in divisors(p-1) if d % 2 == 0 and
                     all(pow(x, d, p) == 1 for x in T))
            for w in range(1, 14):
                if 4*w*w >= phi(D):
                    continue
                for gap in [1, 2]:
                    n = w*(w+1)+gap
                    r = 2*n+w
                    if n < 4 or r >= p:
                        continue
                    nullity = support_matrix(p, r, w, T, False)
                    if nullity is None:
                        continue
                    assert nullity == 0
                    counts[r % 2] += 1

    # A formal example where the short exchange by itself leaves a kernel.
    m = 673
    r = 2*m
    p = next(i*r+1 for i in range(1, 80) if prime(i*r+1))
    z = pow(gen(p), (p-1)//r, p)
    T = [pow(z, m+a, p) for a in (2, 4, -6)]
    assert phi(r) > 4*12**2
    corank = [support_matrix(p, r, 12, T, extra) for extra in [False, True]]
    assert corank[0] > 0 and corank[1] == 0
    return counts, (p, r, T, corank)


if __name__ == "__main__":
    print("distribution, inversion, nonzero corrections, exchange", change_of_modulus())
    print("support tests by parity and the extra half-modulus rows", support_checks())

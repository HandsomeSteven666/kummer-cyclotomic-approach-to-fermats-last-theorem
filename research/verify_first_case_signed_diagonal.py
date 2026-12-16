"""Exact certificates for the three-point branch, including the former odd hole.

Covers positive derivative indices 1,...,limit-1 for even limit.
Uses only python-flint. The printed external integers retain all prime factors
larger than the derivative index plus two. No factorization of a Bernoulli
numerator or of an ordered Bell number is required.
"""
import argparse
from math import comb
from time import perf_counter

from flint import fmpq, fmpz, fmpz_poly as Poly


def outside(D, excluded):
    assert D > 0
    while (q := D.gcd(excluded)) > 1:
        D //= q
    return int(D)


def direct(m, p, t):
    return sum(pow(a, m-1, p)*pow(t, a, p) for a in range(1, p)) % p


def quick_identity_checks():
    # Inversion, the formal series and the independent Eulerian recursion.
    X = Poly([0, 1])
    A = X
    E = Poly([1])
    bell = [1]
    for n in range(1, 81):
        D = A.derivative()
        for j in (2*n-1, 2*n):
            bell.append(sum(comb(j, i)*bell[i] for i in range(j)))
            assert E(2) == bell[-1]
            for t in (2, -2, -1, 4, fmpq(1, 2)):
                t = fmpq(t)
                z = t/(1-t)**2
                val = A(z) if j % 2 else z*(1+t)/(1-t)*D(z)
                assert val*(1-t)**(j+1) == t*E(t)
                if t == -1 and j % 2:
                    assert val == -(2**(j+1)-1)*fmpq.bernoulli(j+1)/(j+1)
            E = (1+j*X)*E+X*(1-X)*E.derivative()
        A = X*((1+6*X)*D+X*(1+4*X)*D.derivative())


def check_mixed_identity():
    """Check (M2) before invoking any vanishing, including both correction terms."""
    tested = 0
    for p in (7, 11, 13, 17, 19, 23, 29, 31, 37):
        N = p-2
        f = {}
        for t in range(2, p):
            f[t] = [pow(1-t, -1, p)] + [
                direct(i+1, p, t)*pow(1-t, -1, p) % p for i in range(1, N+1)]
        for b in range(1, p-1):
            if (p-1) % b:
                continue
            for u in sorted({pow(a, b, p) for a in f}-{1}):
                roots = [y for y in f if pow(y, b, p) == u]
                assert len(roots) == b
                for t in sorted({2, p-1, p//2, 5}-set(roots)):
                    v = u*pow(t, -b, p) % p
                    sums = [sum(f[y][N-i]*f[y*pow(t, -1, p) % p][i]
                                for y in roots) % p for i in range(N+1)]
                    for j in range(N+1):
                        L = sum(comb(j, i)*sums[i] for i in range(j+1))
                        correction = sum(comb(N-j, k)*f[t][N-j-k]*b**(1+j+k)*f[u][j+k]
                                         for k in range(N-j+1))
                        R = b**(1+j)*f[t][N-j]*f[v][j]+b**(1+N)*f[u][N]
                        assert (L+correction-R) % p == 0
                        tested += 1
    print("mixed coefficient identities", tested, flush=True)


def certificates(limit):
    assert 4 <= limit and limit % 2 == 0
    X = Poly([0, 1])
    A = X
    fac = fmpz(2)
    t0 = perf_counter()
    even, sign, order = [], [], []
    for n in range(1, limit//2+1):
        m = 2*n
        D = A.derivative()
        fac *= m+1
        test = outside(A(2).gcd(A(fmpq(-1, 4)).p), fac)
        if test != 1:
            even.append((m, test))
        if m < limit:
            fac *= m+2
            u = abs(D(2))
            test = outside(u.gcd(D(fmpq(-2, 9)).p), fac)
            if test != 1:
                sign.append((m+1, test))
            test = outside(u.gcd((fmpz(1)<<m)-1), fac)
            if test != 1:
                order.append((m+1, test))
            A = X*((1+6*X)*D+X*(1+4*X)*D.derivative())
        if m % 1000 == 0 or m == limit:
            print("through", m, "even", even, "odd signed", sign, "resonance", order,
                  "seconds", round(perf_counter()-t0, 2), flush=True)
    for rows in (even, sign, order):
        for m, g in rows:
            factors = fmpz(g).factor()
            product = 1
            for prime, v in factors:
                p = int(prime)
                assert prime.is_prime() and p > m+1
                product *= p**v
                assert direct(m, p, 2) == 0
                if rows is order:
                    assert pow(2, m-1, p) == 1
                else:
                    assert direct(m, p, -1 if rows is even else -2) == 0
                q2 = (pow(2, p-1, p*p)-1)//p
                print("weight", m, "prime", p, "q_2", q2, flush=True)
            assert product == g
    return even, sign, order


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=10000)
    args = parser.parse_args()
    quick_identity_checks()
    check_mixed_identity()
    certificates(args.limit)

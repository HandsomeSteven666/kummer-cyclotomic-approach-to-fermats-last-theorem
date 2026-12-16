"""Exact identities of the divided multiplier rows and their wild Mellin transforms."""

from itertools import product
from math import gcd

from flint import fmpz_poly
from sympy import bernoulli, primerange, primitive_root


def units(n):
    return [s for s in range(1, n) if gcd(s, n) == 1]


def carry(s, n, d):
    r = (s*pow(d, -1, n)) % n
    h, rem = divmod(d*r-s, n)
    assert rem == 0 and 0 <= h < d
    if d > 1:
        assert h == (-s*pow(n, -1, d)) % d
    return h


def check_quotient():
    z = fmpz_poly([0, 1])
    rows = 0
    for n in (5, 7, 9, 11, 15, 21):
        group = units(n)
        x = {j: j**3-5*j+3 for j in group}
        def q(b):
            return fmpz_poly([0]+[x.get(b*s % n, 0) for s in range(1, n)])
        for b in group:
            ks = [-1, 0]+[k for k in (-2,1) if (b+n*k) % 2 == 0]
            assert len(set(ks)) == 3
            for k in (-1, 0):
                assert 2*k+(2*b)//n in (-2,-1,0,1)
            assert 2*q(2*b)(z*z) == (1+z**n)*q(b)+(1-z**n)*q(b)(-z)
            for d in range(2, n+4):
                if gcd(d, n) != 1:
                    continue
                h = fmpz_poly([])
                for s in group:
                    for j in range(carry(s, n, d)):
                        h += x[b*s % n]*z**(s+n*j)
                assert (z**n-1)*h == q(b*d)(z**d)-q(b)
                assert h(1) == sum(x[b*s % n]*carry(s,n,d) for s in group)
                assert h.derivative()(1) == sum(x[b*s % n]*(
                    s*carry(s,n,d)+n*carry(s,n,d)*(carry(s,n,d)-1)//2) for s in group)
                rows += 1
    return rows


def check_fibers():
    count = 0
    for N, H in [(5,5), (7,49), (17,17), (31,31), (35,5), (35,7), (77,11)]:
        n = N*H
        for d in [2, 3, 4, 9, 13, N+1]:
            if gcd(d,n) != 1:
                continue
            for u in units(N):
                assert sum(carry(u+k*N,n,d) for k in range(H)) == carry(u,N,d)+(d-1)*(H-1)//2
                count += 1
    return count


def residues(p):
    ds = [int(primitive_root(p)), p+1]
    moments = 0
    old = []
    expanded = []
    for k in range(p-1):
        base = [(s, pow(s,k,p)) for s in range(1,p)]
        six = [sum(v*pow(s,j,p)*sign**s for s,v in base) % p
               for j,sign in product(range(3),(-1,1))]
        extra = [sum(v*pow(s,j,p)*carry(s,p,d) for s,v in base) % p
                 for d,j in product(ds,range(2))]
        if not any(six):
            old.append(k)
        if not any(six+extra):
            expanded.append(k)
        if k % 2:
            if k == p-2:
                assert extra[2] == p-1
            else:
                B = bernoulli(k+1)
                mod_B = int(B.p)*pow(int(B.q),-1,p) % p
                for i,d in enumerate(ds):
                    assert extra[2*i] == (pow(d,k+1,p)-1)*pow(k+1,-1,p)*mod_B % p
                    moments += 1
    return old, expanded, moments


if __name__ == "__main__":
    n_identities = check_quotient()
    n_fibers = check_fibers()
    n_moments = 0
    expected = {17: ([6], []), 31: ([8,18], []), 37: ([30],[30])}
    for prime in primerange(3, 151):
        p = int(prime)
        before, after, checked = residues(p)
        n_moments += checked
        if p in expected:
            assert (before, after) == expected[p]
            print(f"lambda={p}: six-root character defects {before}; with divided rows {after}")
    print(f"{n_identities} exact polynomial quotients; {n_fibers} integer fiber sums; "
          f"{n_moments} Bernoulli moments.")

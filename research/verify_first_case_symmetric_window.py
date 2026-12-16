"""Integer certificates for active weights on all six-point orbits.

Run python -X utf8 research/verify_first_case_symmetric_window.py
Use --start and --end for a block of indices n, checking weights 2*n and
2*n+1 unless a last weight is set with --limit. Each integer resultant is
computed exactly. The auxiliary finite fields only cross-check identities.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from itertools import combinations
from math import factorial
from time import perf_counter

from flint import fmpz, fmpz_poly as Poly

X = Poly([0, 1])


def advance(A):
    # (t d/dt)^(2n-1) (1-t)^(-1) = A(t/(1-t)^2).
    D = A.derivative()
    return X*((1+6*X)*D+X*(1+4*X)*D.derivative())


def remainder(B):
    # y^deg(B) B((1-y)/y), reduced modulo y(1-y)^2-c.
    d = B.degree()
    assert B[0] == 1
    T = Poly([int(B[d])])
    for k in reversed(range(d)):
        T *= 1-X
        T[d-k] += B[k]
    a, b, c = Poly([]), Poly([]), Poly([])
    for z in reversed(T.coeffs()):
        a, b, c = X*c+z, a-c, b+2*c
    return a, b, c


def possible_factor(rows, excluded):
    # A prime larger than the cutoff giving a common root must survive.
    if not any(rows):
        raise ArithmeticError("zero remainder triple")
    g = fmpz(0)
    for R in rows:
        if R.degree() == 0:
            g = g.gcd(abs(R[0]))
    for R, S in combinations(rows, 2):
        if g == 1:
            break
        if R and S and max(R.degree(), S.degree()) > 0:
            g = g.gcd(abs(R.resultant(S)))
    if not g:
        raise ArithmeticError("elimination gave no nonzero integer")
    while (q := g.gcd(excluded)) > 1:
        g //= q
    return int(g)


def verify_evaluation(rows, m, t, p):
    # Compare with the original sums, independently of the recurrence.
    z = (1-t+t*t) % p
    if not z or t in (0, 1, p-1):
        return
    y = (1-t)**2 * pow(z, -1, p) % p
    c = y*(1-y)**2 % p
    h = sum(int(R(c))*y**i for i, R in enumerate(rows)) % p
    n = m//2
    u = t * pow(1-t, -2, p) % p
    v = (1+t) * pow(1-t, -1, p) % p
    g = h*pow(y, 1-n, p)*u % p
    if m % 2:
        g = g*v % p
    value = sum(pow(j, m-1, p)*pow(t, j, p) for j in range(1, p)) % p
    assert (g*(1-t)-value) % p == 0


def orbit_primes(p, m):
    assert fmpz(p).is_prime()
    zeros = {t for t in range(2, p)
             if sum(pow(j, m-1, p)*pow(t, j, p) for j in range(1, p)) % p == 0}
    orbits = set()
    for t in zeros:
        a = [t, (1-pow(t, -1, p)) % p, pow(1-t, -1, p)]
        orbit = frozenset(a+[pow(z, -1, p) for z in a])
        if len(orbit) == 6 and orbit <= zeros:
            orbits.add(tuple(sorted(orbit)))
    return sorted(orbits)


def work(bounds):
    start, end, limit = bounds
    A = X
    for _ in range(1, start):
        A = advance(A)
    factors = []
    h = sha256()
    for n in range(start, end+1):
        assert A.degree() == n and A[1] == 1 and A[n] == factorial(2*n-1)
        for m, B in ((2*n, A//X), (2*n+1, A.derivative())):
            if m > limit:
                continue
            R = remainder(B)
            assert max(r.degree() for r in R) <= (n-1)//3
            for t, p in [(7, 4001), (19, 4093)]:
                assert fmpz(p).is_prime() and m+1 < p
                verify_evaluation(R, m, t, p)
            g = possible_factor(R, fmpz(factorial(m+2)))
            h.update(f"{m} {g}\n".encode())
            if g != 1:
                factors.append((m, g))
        A = advance(A)
    return start, end, factors, h.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--start", type=int, default=1)
    parser.add_argument("--end", type=int)
    parser.add_argument("--limit", type=int, default=1024)
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--block", type=int, default=8)
    args = parser.parse_args()
    lo, hi = args.start, args.end or args.limit//2
    assert 1 <= lo <= hi <= args.limit//2 and args.limit < 3999
    assert args.jobs > 0 and args.block > 0
    jobs = [(i, min(i+args.block-1, hi), args.limit)
            for i in range(lo, hi+1, args.block)]
    t0 = perf_counter()
    results = []
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for a, b, factors, digest in pool.map(work, jobs):
            print(a, b, factors, digest[:16], round(perf_counter()-t0, 1), flush=True)
            results.extend(factors)
    print("Total external factors", results, flush=True)
    for m, g in results:
        if g < 10000 and fmpz(g).is_prime():
            print(m, g, orbit_primes(g, m), flush=True)


if __name__ == "__main__":
    main()

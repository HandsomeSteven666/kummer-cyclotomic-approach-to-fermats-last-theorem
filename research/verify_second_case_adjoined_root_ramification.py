"""Local computations for the second root step over Q(zeta_p).

The inputs below are p-adic models of the required valuation, not putative
global Fermat solutions. All arithmetic of integral numerators takes place
in Z[pi] with pi=1-zeta and the exact monic cyclotomic relation.
Run: python -X utf8 research/verify_second_case_adjoined_root_ramification.py
"""
from functools import lru_cache
from itertools import combinations, permutations
from math import comb, factorial
from collections import Counter
from flint import fmpz_poly as Poly, nmod_mat

PI = Poly([0, 1])
Z = 1 - PI
EVEN = (2, 4, 6, 8)


def verify(p):
    e = p - 1
    phi = Poly([(-1)**j * comb(p, j+1) for j in range(p)])
    zs = [Z**h % phi for h in range(p)]
    d = [(2-zs[h]-zs[-h]) for h in range(p)]
    logpi = Poly([0]+[-pow(factorial(i), -1, p) for i in range(1, 9)])
    # 1/b_r for B_r/(r r!) in degrees r = 2,4,6,8.
    scale = [0, 1, 24, 1, -2880, 1, 181440, 1, -9676800]

    @lru_cache(maxsize=512)
    def read_coeff(coeffs):
        # Exact division by pi in Z[pi], then substitution pi=1-exp(T).
        U = Poly(list(coeffs))
        assert U
        v = 0
        while U[0] % p == 0:
            U = (U - (U[0]//p)*phi).right_shift(1)
            v += 1
        V = U.truncate(9)(logpi).truncate(9)
        V *= pow(int(V[0]), -1, p)
        V[0] = 0
        W, J = Poly([1]), Poly([])
        for i in range(1, 9):
            W = W.mul_low(V, 9)
            J += W*((-1)**(i-1)*pow(i, -1, p))
        return (v, *(int(J[r]*scale[r] + (v if r in EVEN else v*((p+1)//2) if r == 1 else 0)) % p
                     for r in range(1, 9)))

    def read(A):
        return read_coeff(tuple(int(x) for x in (A % phi).coeffs()))

    def sub(u, v):
        return (u[0]-v[0], *((u[i]-v[i]) % p for i in range(1, 9)))

    def quotient(A, B):
        return sub(read(A), read(B))

    assert read(Poly([p])) == (e, 0, 0, 0, 0, 0, 0, 0, 0)
    for h in range(1, p):
        C = read(1-zs[h])
        assert C[0] == 1 and C[1] == h*pow(2, -1, p) % p
        assert all(C[r] == pow(h, r, p) for r in EVEN)
        assert C[3] == C[5] == C[7] == 0

    labels = range(1, p//2+1)
    cases = list(combinations(labels, 2))
    levels = Counter()
    count = 0
    special = 0
    for model in (0, 1):
        # The second model is real and generally nonrational.
        B = p**e*(1+model*d[1])-1
        S2 = (B+1)**2 % phi
        q = quotient(S2, -B)
        if model == 0:
            assert all(q[r] == 0 for r in EVEN)
        N = [(S2-B*f) % phi for f in d]
        for a, b in cases:
            # alpha=U/V. The approximation y=C/V has relative error
            # exceeding pi^8 even in the factor 1-y.
            U, V = N[a]*d[b] % phi, N[b]*d[a] % phi
            C = (U+(p-1)*V)//p
            assert p*C == U+(p-1)*V
            delta = quotient(V-U, V)
            assert delta[0] == 2*p*(p-2)
            assert quotient(V-C, V)[0] == 2*p*(p-2)-e
            for r in EVEN:
                assert delta[r] == (q[r]+(a+b)**r+(a-b)**r-2*a**r-2*b**r) % p
            if not delta[4] and not delta[6]:
                special += 1
            L = [(V-z*C) % phi for z in zs]
            # Read raw products, without the formula for their logarithms.
            marks = [[quotient(L[(k+i) % p]*L[k-i], d[i]) for i in labels]
                     for k in range(p)]
            for i, j in cases:
                exceptional = []
                for k in range(p):
                    z = sub(marks[k][i-1], marks[k][j-1])
                    assert z[0] % p == 0 and z[1] == z[3] == z[5] == z[7] == 0
                    sign = int(k in (i, p-i))-int(k in (j, p-j))
                    for r in EVEN:
                        w = (k+i)**r+(k-i)**r-(k+j)**r-(k-j)**r
                        assert z[r] == (w-2*i**r+2*j**r+sign*delta[r]) % p
                    first = next((r for r in EVEN if z[r]), 0)
                    if k and not sign:
                        assert first == 4
                    if model == 0:
                        assert (k == 0) == (first == 0)
                        assert first in (0, 4, 6, 8)
                        levels[first] += 1
                    if k and not first:
                        exceptional.append(k)
                    count += 1
                assert len(exceptional) in (0, 2)
            if model == 0 and (a, b) == (1, 2):
                # Compare the ranks in one orbit and in the regular module.
                vec = [sub(row[0], row[1])[4] for row in marks]
                all_w = [quotient(f, V)[4] for f in L]
                for col, expected in ((vec, p-2), (all_w, p)):
                    matrix = nmod_mat([[col[(i+j) % p] for j in range(p)]
                                       for i in range(p)], p)
                    assert matrix.rank() == expected
        if model == 0:
            assert special == 0
    assert special <= 1
    # The collision map is at most two-to-one even for arbitrary q.
    data = Counter(((j*j-i*i)*i*i % p, (2*i*i+j*j) % p)
                   for i, j in permutations(labels, 2))
    assert max(data.values()) <= 2
    print(p, count, dict(levels), flush=True)
    return count, levels


if __name__ == "__main__":
    total, hist = 0, Counter()
    for prime in (11, 13, 17, 19, 23, 29, 31, 37):
        n, entries = verify(prime)
        total += n
        hist.update(entries)
    print("checks", total, "rational start", dict(hist))

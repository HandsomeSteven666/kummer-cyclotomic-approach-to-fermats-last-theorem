"""Exact checks for H242-H256 and H271-H288. Run with Python and python-flint.

The rank calculation takes reductions at auxiliary split primes of *formal*
power series. It does not purport to find an integer Fermat point.
"""
from fractions import Fraction
from math import isqrt
from flint import nmod_mat


def prime(n):
    return n >= 2 and all(n % i for i in range(2, isqrt(n)+1))


def split_field(p, L):
    q = (L // p + 321) * p + 1
    while not prime(q):
        q += p
    for r in range(2, q):
        z = pow(r, (q-1)//p, q)
        if z != 1:
            return q, z
    raise AssertionError("no root of unity")


def series(p, q, z, b, L):
    # D F' = A F with D = product_i (1-X/lambda_i).
    D, A = [1], [0]
    for i, bi in enumerate(b, start=1):
        u = -pow(1-pow(z, i, q), -1, q) % q
        A = [(t + s*u + v*u*bi*pow(p, -1, q)) % q
             for t, s, v in zip(A+[0], [0]+A, D+[0])]
        D = [(t+s*u) % q for t, s in zip(D+[0], [0]+D)]
    F = [1]
    for k in range(1, L):
        F.append(sum((A[j]-(k-j-1)*D[j+1])*F[k-1-j]
                     for j in range(min(k, p-1))) * pow(k, -1, q) % q)
    return F


def rank_tests():
    counts = [0, 0, 0, 0]
    for p in [5, 7, 11, 13, 17, 19, 23, 29, 31]:
        for k in sorted({0, 1, 2, (p-1)//2, p-2}):
            b = [pow(i, -k, p) for i in range(1, p)]
            for m, n in [(2, 2), (4, 4), (p, 1)]:
                N = m*(n+1)
                L = N+(p-2)*m*(m-1)//2
                if m == p:
                    L = min(L, m*(n+p-1)+1)
                q, z = split_field(p, L)
                cols = []
                for a in range(m):
                    F = series(p, q, z, [a*v % p for v in b], L)
                    # The common scaling X -> p(1-z)^2 X is an invertible
                    # row rescaling at this split prime.
                    cols.extend([0]*j+F[:L-j] for j in range(n+1))
                assert nmod_mat(cols, q).rank() == N
                counts[0] += 1
                counts[1] += N
                counts[2] += nmod_mat([c[:N] for c in cols], q).rank() < N
                counts[3] += m == p
    return counts


def phase_test():
    count = 0
    for p in range(5, 68, 2):
        if not prime(p):
            continue
        I = range(1, p)
        for k in I:
            rho = [0]+[(i**3+11*i*i+17*i+23) % p for i in I]
            b = [0]+[pow(i, -k, p) for i in I]
            r = sum(rho[i]*b[i] for i in I) % p
            for a in I:
                assert (sum(rho[a*i % p]*b[i] for i in I)
                        - a*pow(a, k-1, p)*r) % p == 0
                count += 1
        slope = sum((1 if pow(i, -1, p) > p//2 else -1)*pow(i, -1, p)
                    for i in I)
        assert (4*slope-1) % p == 0
    return count


def constants():
    p = 2147483867
    # log(p)<21.49 by a positive truncation of exp.
    from math import factorial
    t = Fraction(2149, 100)
    assert sum(t**i/factorial(i) for i in range(61)) > p
    H = [Fraction(6*p*p, 25)/t, (4*p*p-11*p)*t]
    for a, (m, k, ub) in enumerate([(83, 9, Fraction(1, 48)),
                                     (1600, 40, Fraction(1, 1000))]):
        n = k*p
        L = m*(n+1)+(p-2)*m*(m-1)//2
        factor = [25*t*t/6, Fraction(100, 399)][a]
        est = (Fraction(k+1, m*k)+Fraction(2*m*k+m*(m-1)+3, p)*factor
               + Fraction(2*m, p*p)*factor)
        assert Fraction(n+p, m*n)+(2*L+3*p)*t/H[a] <= est < ub
        assert est < [Fraction(2083, 100000), Fraction(96, 100000)][a]
        assert 1-5*t/H[a]-est > [Fraction(97, 100), Fraction(998, 1000)][a]
        print("bound", a+1, float(est))


if __name__ == "__main__":
    constants()
    print("matrices, columns, deficient initial squares, norm variants", rank_tests())
    print("relabelled readings", phase_test())

def check_coordinate_cofactors():
    """Check the p-th root carrying the orientation and the local changes
    of variables, not the existence of a global integer solution."""
    orbits = places = products = ranks = 0
    for p in [5, 7, 11, 13, 17, 19, 23, 29, 31, 37]:
        q, z = split_field(p, p**2)
        # In the test q=1 mod p suffices since the exercise is local.
        labels = {pow(z, i, q): i for i in range(p)}
        for mu in range(p):
            r = pow(z, mu, q)
            # Lift r to the root -c/b on the chosen branch at the prime
            # dividing the small coordinate.  The constant term is r.
            degree = p+1
            F = [1]+[0]*(degree-1)
            for i in range(p):
                zeta = pow(z, i, q)
                F = [1]+[(F[k]+zeta*F[k-1]) % q for k in range(1, degree)]
            assert F == [1]+[0]*(p-1)+[1]
            z0 = r*pow(p, -1, q) % q
            assert p*r**(p-1)*z0 % q == 1
            vv = [labels[r]*pow(u, -1, p) % p for u in range(1, p)]
            assert sorted(vv) == (list(range(1, p)) if mu else [0]*(p-1))
            places += len(vv)
            orbits += 1
        for s in range(1, p, 2):
            N = 3*p
            L = N+(p-1)*p*(p-1)//2
            L = min(L, p*(2+p-1)+1)
            # Generalized log derivative recurrence for 1+z^i X, including i=0.
            # D=1+X^p, A=F'/F D.  The exponents are represented in [0,p-1].
            assert q > L
            cols = []
            for r in range(p):
                d = [0]+[r*pow(i, -s, p) % p for i in range(1, p)]
                A = [sum(d[i]*pow(z, i*(j+1), q) for i in range(p))
                     * pow(p, -1, q)*(-1)**j % q for j in range(p)]
                F = [1]
                for k in range(1, L):
                    rhs = sum(F[k-1-j]*A[j] for j in range(min(p, k)))
                    if k >= p:
                        rhs -= (k-p)*F[k-p]
                    F.append(rhs*pow(k, -1, q) % q)
                cols.extend([0]*j+F[:L-j] for j in range(3))
                for u in range(1, p):
                    assert d[p-u] == -d[u] % p
                    # Under conjugation the exponents and mu_p both invert.
                    assert pow(p-1, s-1, p) == 1
                    products += 1
            assert nmod_mat(cols, q).rank() == N
            ranks += 1
    print("cofactor orientations, places, odd labels, norm matrices",
          orbits, places, products, ranks)
    p = 2147483867
    assert Fraction(3, p)+Fraction(21, 21480) < Fraction(1, 1000)
    assert Fraction(4, 3)+Fraction(416, 700)+Fraction(3, 7*p) < Fraction(194,100)
    assert Fraction(2*(p-3), p-1) > Fraction(194,100)


if __name__ == "__main__":
    check_coordinate_cofactors()

def check_representative_ranks():
    """Check the truncated slope identities by inversion and by Bernoulli
    coefficients independently. Include irregular primes and supports where
    multiplication by 2 moves one selected label onto another."""
    from math import factorial, comb
    from random import Random
    from flint import nmod_poly
    total = blocks = collisions = missing = tests = 0
    for p in range(13, 162, 2):
        if not prime(p):
            continue
        rng = Random(p)
        b = [1]
        for n in range(1, p-2):
            b.append(-sum(comb(n+1, j)*b[j] for j in range(n))*pow(n+1, -1, p) % p)
        missing += sum(int(not b[n]) for n in range(2, p-2, 2))
        gamma = next(i for i in range(2, p)
                     if len({pow(i, n, p) for n in range(p-1)}) == p-1)
        z = [nmod_poly([pow(i, j+1, p)*pow(factorial(j+1), -1, p)
                        for j in range(p-2)], p).inverse_series_trunc(p-2)
             for i in range(1, p)]
        for twist in [0, 1]:
            ns = [n for n in range(0, p-2, 2) if b[n] and
                  (not twist or pow(2, n-1, p) != 2)]
            for i in range(1, p):
                f = z[i-1]-z[p-i-1]
                if twist:
                    j = 2*i % p
                    f = 2*f-z[j-1]+z[p-j-1]
                for n in range(p-2):
                    ans = 0 if n % 2 else (2*b[n]*pow(factorial(n), -1, p)
                          *pow(i, n-1, p)*(2-pow(2, n-1, p) if twist else 1))
                    assert int(f[n]) == ans % p
                    total += 1
            for s in range(1, len(ns)+1):
                I = [pow(gamma, j, p) for j in range(s)]
                if twist and any(2*i % p in I or -2*i % p in I for i in I):
                    collisions += 1
                mat = nmod_mat([[pow(i, n-1, p) for i in I] for n in ns[:s]], p)
                assert mat.rank() == s
                blocks += 1
            for s in range(2, min(len(ns), 7)+1):
                m = min(6, 1+(p-2)//ns[s-1])
                if m < 2:
                    continue
                codes = rng.sample(range(5**s), m)
                vectors = []
                for code in codes:
                    d = [0]*p
                    for u in range(s):
                        i, w = pow(gamma, u, p), code % 5
                        code //= 5
                        d[i] += (1+twist)*w
                        d[-i] -= (1+twist)*w
                        d[2*i % p] -= twist*w
                        d[-2*i % p] += twist*w
                    vectors.append(d[1:])
                for L in [200, 10000]:
                    q, a = split_field(p, L)
                    rows = [series(p, q, a, d, m) for d in vectors]
                    if nmod_mat(rows, q).rank() == m:
                        break
                else:
                    raise AssertionError("no split witness")
                tests += 1
    print("T slope coefficients, blocks, overlaps, irregular indices, rank tests",
          total, blocks, collisions, missing, tests)
    B, A = 2147483867, 6700000000000000
    # Check the exact floors of s*log(5)/log(B) without floating point.
    for c, D, ma, r in [(Fraction(45, 100), Fraction(215, 100), Fraction(22, 10), 1561),
                        (Fraction(25, 100), Fraction(225, 100), Fraction(66, 10), 867)]:
        s = isqrt(B*c.numerator**2)//c.denominator
        assert B**r <= 5**s < B**(r+1)
        assert 5**40 < B**3
        assert D*(ma+Fraction(1, s))*c*c < Fraction(97, 100)
        assert (2*ma+Fraction(4, 25)+Fraction(3, s))*c < 4
    assert Fraction(50, 3)*Fraction(3645, 100)**2/isqrt(A) < Fraction(1, 1000)
    assert Fraction(400, 399*isqrt(B)) < Fraction(1, 1000)
    assert Fraction(20, 11)+Fraction(1, 100) < Fraction(183, 100)
    print("H280, H281 endpoint floors", 1561, 867)


if __name__ == "__main__":
    check_representative_ranks()

def check_joint_jets():
    """Mixed lengths on all branches.  No integer Fermat point needed."""
    from itertools import product
    from random import Random
    rng = Random(491025)
    tests = rows = nonconstant = energy = 0
    for p in (5, 7, 11, 13, 17, 23):
        for d in range(1, 2+(p<=7)):
            m = p**d
            q,z = split_field(p, 6*m+1)
            for field in ("T","X"):
                I = range(int(field=="T"),p)
                lam = (1-z)%q
                scale = p*lam**(1+(field=="T"))%q
                slope = [(-pow(1-pow(z,i,q),-1,q) if field=="T"
                          else pow(z,i,q))*scale%q for i in I]
                A = list(product(range(p),repeat=d))
                powers = [[sum(v[r]*pow(i,r,p) for r in range(d))%p
                           for i in I] for v in A]
                assert len(set(map(tuple,powers)))==m
                char = [[pow(z,sum(a*b for a,b in zip(x,y)),q)
                         for y in A] for x in A]
                for D in [p-1,p,p+1]:
                    J = m*(D-p+2)
                    lengths = [[J]+[0]*(m-1),[J//m]*m,[0]*m]
                    for _ in range(J):
                        lengths[-1][rng.randrange(m)]+=1
                    for _ in range(4):
                        v=[0]*m
                        for _ in range(rng.randrange(1,J+1)):
                            v[rng.randrange(m//2+1)]+=1
                        lengths.append(v)
                    tab, labs = [],[]
                    for ib, e in enumerate(powers):
                        # Differential recurrence using the logarithmic derivative.
                        L = [sum(w*pow(u,k,q) for w,u in zip(e,slope))
                             *(-1)**(k-1)*pow(p,-1,q)%q for k in range(1,J)]
                        coeff=[1]
                        for k in range(1,J):
                            coeff.append(sum(x*y for x,y in zip(coeff[::-1],L))
                                         *pow(k,-1,q)%q)
                        for j in range(D-(sum(e)+p-1)//p+1):
                            tab.append([0]*j+coeff)
                            labs.append((ib,j))
                    for lengths_i in lengths:
                        jets = [[c[k]*char[eta][ib]%q for c,(ib,j) in zip(tab,labs)]
                                for eta,r in enumerate(lengths_i) for k in range(r)]
                        n = sum(lengths_i)
                        assert nmod_mat(jets,q).rank()==n
                        lower = sum(sorted(j for _,j in labs)[:n])
                        assert 2*m*lower >= n*n-m*n
                        tests += 1
                        rows += n
                        nonconstant += (max(lengths_i)!=min(lengths_i))
                for _ in range(160):
                    w = [rng.randrange(10000) for _ in A]
                    h = sum(w)
                    gam = rng.randint(1,1000)
                    k = [x//gam for x in w]
                    K = sum(k)
                    # 2*m*gamma times the exact completed-square identity at the actual mean.
                    a = (2*gam*sum(v*(m*x-h) for x,v in zip(w,k))-
                         gam**2*(m*sum(v*v for v in k)-K*K))
                    b = (sum((m*x-h)**2 for x in w)//m-
                         m*sum((x-gam*v)**2 for x,v in zip(w,k))+(gam*K-h)**2)
                    assert a==b
                    energy+=1
    print("Unbalanced jet tests, rows, unequal lengths, square identities:",
          tests, rows, nonconstant, energy)


def check_mass_constants():
    p=2147483867
    lo,hi = Fraction(2148,100),Fraction(2149,100)
    # Threshold constants with t=log p. The terms t^a / p^b used here
    # decrease for t>=21.48.
    assert 200*hi < p
    assert (Fraction(11,10)*2+Fraction(694,1000)*2)/lo+Fraction(60,p)<Fraction(1,5)
    assert Fraction(7,10)*hi*hi < p
    assert (11*p+1)*hi < Fraction(17,100)*(p-2)**2
    assert (p-2)*(p-1)*Fraction(178,100) - 11*p*hi > Fraction(8,5)*p*p
    assert 5*hi/isqrt(p)<Fraction(3,1000)
    assert 10*hi/Fraction(1290)+Fraction(1,1000)<Fraction(17,100)
    assert Fraction(221,100)/4 < Fraction(746,1000)**2
    assert (1-Fraction(46,100)/lo)**2*(4*lo+Fraction(8,5))>4*lo-Fraction(5,2)
    print("Endpoint and sign margins verified",p)


if __name__=="__main__":
    check_joint_jets()
    check_mass_constants()

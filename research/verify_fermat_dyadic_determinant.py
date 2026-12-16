"""Checks on (H190)-(H207) independent of any Fermat point.

Compute the signed Fueter coefficients in the group ring, reduce negatively
and positively indexed binomial products at lambda, test all leading minors
of the selected matrices, and solve for the common Frobenius phase in the
cyclic group of order p^2. At small p, check the series in a prime field
containing the p-th roots of unity before reduction at lambda.
"""
from math import isqrt, factorial
from fractions import Fraction
from flint import nmod_mat

B = 2_147_483_867


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


def operator(p, a=1, b=0):
    # (a-b sigma_r)(2-sigma_2) times the rational Stickelberger element.
    r = a*pow(b, -1, p) % p if b else 1
    v = [0]*p
    for i in range(1, p):
        j = pow(i, -1, p)
        for h, m in [(1, 2*a), (2, -a), (r, -2*b), (2*r, b)]:
            v[j*h % p] += i*m
    assert all(x % p == 0 for x in v)
    t = [(v[i]-v[-i])//p for i in range(p)]
    assert max(map(abs, t)) <= abs(a)+abs(b)
    c = sum(t[i]*pow(i, -1, p) for i in range(1, p)) % p
    assert (4*c-a+b*pow(r, -1, p)) % p == 0 and c
    return t, c


def multiply(u, v, q):
    h = [0]*len(u)
    for i, a in enumerate(u):
        for j, b in enumerate(v[:len(u)-i]):
            h[i+j] += a*b
    return [a % q for a in h]


def series(p, q, t, j, z=None):
    # z=None is the residue at lambda. Otherwise z is a primitive p-th
    # root in F_q. Work through degree p-2.
    col = [1]+[0]*(p-2)
    for i in range(1, p):
        if z is None:
            u = pow(i*j, -1, p)
        else:
            u = (1-z)*pow(1-pow(z, i*j, q), -1, q) % q
        pol = [1]
        for k in range(1, p-1):
            pol.append(-pol[-1]*u*(t[i]-(k-1)*p)*pow(k, -1, q) % q)
        col = multiply(col, pol, q)
    return col


def check_series():
    minors = cols = 0
    for p in [5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43]:
        q = next(n for n in range(2*p+1, 1000*p, 2*p) if prime(n))
        z = next(n for n in range(2, q) if pow(n, p, q) == 1)
        for a, b in [(1, 0), (2, 1), (-1, 2)]:
            t, c = operator(p, a, b)
            mat = []
            for j in range(1, p):
                col = series(p, p, t, j)
                assert all((x*factorial(n)*j**n-(-c)**n) % p == 0
                           for n, x in enumerate(col))
                mat.append(col)
                if p <= 19:
                    s = series(p, q, t, j, z)
                    one = [1]+[0]*(p-2)
                    left, right = one[:], one[:]
                    for _ in range(p):
                        left = multiply(left, s, q)
                    for i in range(1, p):
                        u = p*(1-z)*pow(1-pow(z, i*j, q), -1, q) % q
                        pol = [1, -u]+[0]*(p-3)
                        for _ in range(abs(t[i])):
                            if t[i] > 0:
                                right = multiply(right, pol, q)
                            else:
                                left = multiply(left, pol, q)
                    assert left == right
                    cols += 1
            for m in range(1, p):
                sub = nmod_mat([v[:m] for v in mat[:m]], p)
                assert sub.det()
                if m >= 2:
                    row = m//2
                    w = [(-1)**(j+row)*int(nmod_mat(
                        [v[:row]+v[row+1:m] for i, v in enumerate(mat[:m])
                         if i != j], p).det()) for j in range(m)]
                    for i in range(m):
                        assert (sum(w[j]*mat[j][i] for j in range(m))
                                - (i == row)*int(sub.det())) % p == 0
                minors += 1
    return minors, cols


def check_phases():
    count = old_fail = periods = 0
    for p in range(5, 60):
        if not prime(p):
            continue
        roots = {}
        for r in range(2, p-1):
            a, b = min(((a, b) for b in range(1, isqrt(p)+1)
                        for a in range(-isqrt(p), isqrt(p)+1)
                        if (a-b*r) % p == 0), key=lambda x: abs(x[0])+x[1])
            operator(p, a, b)
            lift = pow(r, p, p*p)
            roots[r] = (a, b, lift)
        for L in range(1, p*p):
            if L % p == 0:
                continue
            j, r = 1, L % p
            before = count
            while r != 1:
                if r != p-1:
                    a, b, lift = roots[r]
                    w = pow(L, p*j, p*p)
                    assert w == lift
                    # epsilon = zeta_p, Gamma = zeta_(p^2)^(-1+p*t).
                    # Test the affine function of t at t=0,1.
                    for t in [0, 1]:
                        g = -1+p*t
                        assert (a-b*lift+(a-b*w)*g) % (p*p) == 0
                    old_fail += (a-b*w) % (p*p) != 0
                    count += 1
                r = r*L % p
                j += 1
            if j > 2:
                assert count > before
                assert any(j % d == 0 for d in range(3, p)
                           if (p-1) % d == 0 and (d == 4 or prime(d)))
                periods += 1
    return count, old_fail, periods



def central_rank():
    # Low coefficients from rational binomial series, then reduce mod p.
    checks = cols = 0
    for p in [7, 11, 17, 19, 23, 31, 41, 43, 59, 71, 83, 97, 113, 131]:
        for m in range(2, 9):
            N = (2*m-1)*m
            if N >= p:
                continue
            a = []
            for i in range(m):
                for j in range(1, m+1):
                    left, right = [Fraction(1)], [Fraction(1)]
                    for k in range(1, N-2*i):
                        left.append(left[-1]*Fraction(j-i-(k-1)*p, k))
                        right.append(right[-1]*Fraction(j+i+(k-1)*p, k))
                    row = [0]*(2*i)
                    for k in range(N-2*i):
                        f = sum(left[h]*right[k-h] for h in range(k+1))
                        assert f.denominator == 1
                        assert f*factorial(k) % p == pow(2*j, k, p)
                        row.append(int(f) % p)
                    a.append(row)
                    cols += 1
            assert nmod_mat(a, p).rank() == m*m
            checks += 1
    return checks, cols


def central_local():
    # Lift at a prime with p not dividing ell-1.  Take B1=1, C=t.
    # Compute b(t), X/t and D/R both by modular powers and finite series.
    count = 0
    for p in [5, 7, 11, 13, 17, 19, 23, 29]:
        for ell in (2, 3, 5, 7, 13, 19, 23, 29, 31, 43, 53, 67):
            if ell == p or (ell-1) % p == 0:
                continue
            def root(v, mod):
                return pow(v, pow(p, -1, (mod//ell)*(ell-1)), mod)
            for depth in [1, 2, 4]:
                t = ell**depth
                mod = t**(p-1)
                big = mod*t**p
                b = root(1-t**p, big)
                assert (1-b) % t**p == 0
                XoverT = root(p*((1-b)//t**p)*pow(1-t, -1, mod), mod)
                U = root((b+t)*pow(1-t, -1, mod), mod)
                assert XoverT % ell == U % ell == 1
                for i, j in [(0, 1), (1, 1), (2, 1), (1, 3)]:
                    x, y = [Fraction(1)], [Fraction(1)]
                    for k in range(1, p-1):
                        x.append(x[-1]*Fraction((j-i-(k-1)*p)*t, k*p))
                        y.append(y[-1]*Fraction((j+i+(k-1)*p)*t, k*p))
                    val = sum(x)*sum(y)
                    assert (int(val.numerator)*pow(int(val.denominator), -1, mod)
                            -pow(XoverT, 2*i, mod)*pow(U, j-i, mod)) % mod == 0
                    count += 1
    return count

def numeric_checks():
    assert 1290**3 <= B and Fraction(B, B-10) < Fraction(1001, 1000)
    assert 4**10 < B and Fraction(300, 49)+10*Fraction(1, 1290) < 7
    # log B < 22, log 2 > .693, with rational comparisons.
    assert sum(Fraction(22**n, factorial(n)) for n in range(101)) > B
    assert sum(Fraction(2, (2*i+1)*3**(2*i+1)) for i in range(7)) > Fraction(693, 1000)
    assert Fraction(22**2, B) < Fraction(1, 10**6)
    assert Fraction(693, 1000)**2 / 16 - Fraction(1, 10**6) > Fraction(3, 101)



def check_positive_orbits():
    # Compare A_D theta to direct weighted coset sums, including
    # adjustment indices, for small Jacobi numbers.
    import itertools
    counts = [0, 0, 0]
    for p in range(5, 67, 2):
        if not prime(p):
            continue
        I = set(range(1, p))
        subgroups = set()
        for a in I:
            subgroup = set(pow(a, k, p) for k in I)
            subgroups.add(tuple(sorted(subgroup | {p-i for i in subgroup})))
        inv = {i: pow(i, -1, p) for i in I}
        for a, b in itertools.product(I, repeat=2):
            if (a+b) % p == 0:
                continue
            c = {i: (a*inv[i] % p+b*inv[i] % p)//p for i in I}
            if sum(i*c[i] for i in I) % p:
                continue
            slope = sum(c[i]*inv[i] for i in I) % p
            assert (slope*12*a*b*(a+b) - a*a-a*b-b*b) % p == 0
            for D in subgroups:
                reps = []
                unseen = set(I)
                ok = True
                while unseen:
                    j = min(unseen)
                    coset = {j*v % p for v in D}
                    ok &= sum(i*c[i] for i in coset) % p == 0
                    reps.append(j)
                    unseen -= coset
                ac = {j: sum(inv[i]*c[j*inv[i] % p] for i in D) for j in I}
                assert ok == all(x % p == 0 for x in ac.values())
                counts[0] += 1
                if ok:
                    counts[1] += 1
                    assert len(reps)*len(D) == p-1
                    assert len(D) > 2
                    counts[2] += bool(slope)
                    # Coefficients of the full lift minus the product
                    # of the transversal lift with A_D.
                    corr = {r*i % p: (inv[r*i % p]-inv[r]*inv[i])//p
                            for r in reps for i in D}
                    assert all(sum(inv[i]*c[j*inv[i] % p] for i in I)
                               == sum(inv[r]*ac[j*inv[r] % p] for r in reps)
                               + p*sum(corr[i]*c[j*inv[i] % p] for i in I) for j in I)
    orbits = []
    for p in [1093, 3511]:
        assert pow(2, p-1, p*p) == 1
        D = {pow(2, k, p) for k in range(p-1)}
        D |= {p-i for i in D}
        unseen = set(range(1, p))
        orbits.append((p, len(D), len(unseen)//len(D)))
        while unseen:
            orbit = {min(unseen)*i % p for i in D}
            assert sum(i for i in orbit if pow(i, -1, p) > p//2) % p == 0
            unseen -= orbit
        assert all((pow(pow(x, -1, p), p, p*p)*2
                   - pow(pow(x*pow(2, -1, p) % p, -1, p), p, p*p)) % (p*p) == 0
                   for x in D)
    return counts, orbits


def positive_rows():
    ncheck = 0
    for p in range(5, 48, 2):
        if not prime(p):
            continue
        c = [0]+[int(pow(i, -1, p) > p//2) for i in range(1, p)]
        M = [series(p, p, c, j) for j in range(1, p)]
        assert nmod_mat(M, p).rank() == p-1
        for j, col in enumerate(M, 1):
            for n, x in enumerate(col):
                assert (factorial(n)*x*pow(8*j, n, p)-(-1)**n) % p == 0
                ncheck += 1
    # Verify the numerical margins with rational arithmetic.
    assert Fraction(693, 1000)**2 / 2 - Fraction(1, 10**5) > Fraction(6, 25)
    assert 2*(B-2)*(3*B-B-1-Fraction(1, B-1))-B > 4*B**2-11*B
    return ncheck


if __name__ == "__main__":
    print("positive orbit tests", check_positive_orbits())
    print("positive Vandermonde entries", positive_rows())
    numeric_checks()
    print("minors and split field expansions", check_series())
    print("lifted shifts, shifts needing correction, higher orders", check_phases())
    print("central rank checks and columns", central_rank())
    print("central local expansions", central_local())

"""Independent finite and rational checks for (D1)-(D32).

Check the inequalities at the left endpoint, count zeros directly, and form
the actual divisor matrices on the cyclic group of all roots involved.
Finite checks supplement the proofs and do not verify any external theorem.
Run python -X utf8 research/verify_logarithmic_detection_and_joint_side_rank.py.
"""
from fractions import Fraction as Q
from math import factorial, lcm, isqrt
from flint import nmod_mat

B = 2147483867


def check_bounds():
    # 21.48 < log B < 21.49 by bounding the remainder of the exp series.
    lo, hi = Q(2148, 100), Q(2149, 100)
    def exp_part(t):
        return sum(t**i/factorial(i) for i in range(101))
    assert exp_part(lo)+2*lo**101/factorial(101) < B < exp_part(hi)
    n = (B-1)//2
    assert Q(100002, 10**5)*(hi+Q(200003, n)-Q(31, 10)) < Q(1002, 1000)*(hi-3)
    assert Q(100002, 10**5)*(hi+Q(200003, n)) < Q(1002, 1000)*hi
    # For 1/2 log x + 1 divided by sqrt x, use x >= 0.7 p^2 log^2 p.
    assert (1+Q(5, 4)*lo)/(Q(8, 10)*B*lo) < Q(1, 10**6)
    assert (Q(1002, 1000)*Q(1000001, 1000000))**2 < Q(979, 1000)**2*Q(105, 100)
    assert Q(2004, 5000)*Q(1000001, 1000000) < Q(402, 1000)
    assert Q(500, B)*hi**2 < Q(7, 10000)
    assert (4*(5*lo+1)+4*lo*(4*lo+1)) < 18*lo**2
    assert 64*(400*hi**2+2) < B
    assert 3**16 < B
    for families, k, rank, D, ratio in [(1, 17, 3, 2286, Q(39, 100000)),
                                         (3, 10, 5, 1961, Q(33, 100000))]:
        size = families*k
        chi = families*k*(k+1)
        assert factorial(size)*factorial(k)**families * B**rank < (D-1)**size
        assert 2/(lo-3)+Q(rank, size) < 1
        R = (Q(105, 100)*(hi-3)**2+Q(1, B*B))*D+Q(3, 2)
        assert R/B < ratio and 8*chi*ratio < 1
        assert (4*chi+8*size)*ratio < 1
        e0 = Q(B-2*size, 2*D)
        assert 4*chi*(Q(D, B)+Q(3, 2)/e0) < 1
        print("family", families, "D", D, "upper 8 chi R/p", float(8*chi*R/B))


def isprime(q):
    return q >= 2 and all(q % d for d in range(2, isqrt(q)+1))


def check_zero_count():
    # Evaluate the rational function on the p roots without any derivative.
    count = 0
    for p in range(67, 250):
        if not isprime(p):
            continue
        for e in range(8, 2*p, 2):
            q = p*e+1
            if not isprime(q):
                continue
            w = next(pow(i, e, q) for i in range(2, q) if pow(i, e, q) != 1)
            roots = [pow(w, i, q) for i in range(p)]
            for x, y, h, a0 in [(2, 3, 1, e), (7, 11, 2, 0), (3, 5, 3, 2*e)]:
                a = (a0+p//2) % p-p//2
                R = (h*e+abs(a)+p-1)//p
                chi = 2*h
                U = chi*(4*R-1)+1
                if 2*U-2+chi >= p or U-1 >= e or 4*R >= q:
                    continue
                m = sum((pow(z, a, q)*pow(pow(z, h, q)-x, e, q)
                         -pow(pow(z, h, q)-y, e, q)) % q == 0 for z in roots)
                assert 4*R*m <= (U-1)+p*(3*R-1)+e*h+abs(a)
                count += 1
    return count


def generator(q):
    fac = [n for n in range(2, q) if (q-1) % n == 0 and isprime(n)]
    return next(w for w in range(2, q) if
                all(pow(w, (q-1)//d, q) != 1 for d in fac))


def divisor_check(q, logs, k=17):
    # On mu_N, j*exponent == +/- exponent(a) modulo N.
    scale = lcm(*range(1, k+1))
    N = (q-1)*scale
    rows = {}
    for h, loga in enumerate(logs):
        for j in range(1, k+1):
            for sign in (1, -1):
                start = sign*loga*(scale//j)
                for i in range(j):
                    mask = (start+i*(N//j)) % N
                    row = rows.setdefault(mask, [0]*(3*k))
                    row[k*h+j-1] += sign
    assert nmod_mat(list(rows.values()), 65537).rank() == 3*k


def check_divisors():
    counts = {1: 0, -1: 0}
    for q in range(47, 1300):
        if not isprime(q):
            continue
        w = generator(q)
        logs = {pow(w, j, q): j for j in range(q-1)}
        for p in range(11, min(140, q)):
            if not isprime(p) or q % p not in (1, p-1):
                continue
            sign = 1 if q % p == 1 else -1
            if ((q-sign)//p) % p == 0:
                continue
            powers = {}
            for x in range(2, q-1):
                powers.setdefault(pow(x, p, q), []).append(x)
            taken = 0
            for x in range(2, q-1):
                for y in powers.get((1-pow(x, p, q)) % q, []):
                    a = (x, y, -x*pow(y, -1, q) % q)
                    if any(t in (1, q-1) for t in a):
                        continue
                    if len({s*v % q for t in a for s in (1, -1)
                            for v in (t, pow(t, -1, q))}) != sum(
                                2 if t*t % q == q-1 else 4 for t in a):
                        continue
                    divisor_check(q, [logs[v] for v in a])
                    even_divisor_check(q, [logs[v] for v in a])
                    counts[sign] += 1
                    taken += 1
                    if taken == 5:
                        break
                if taken == 5:
                    break
    return counts



def principal_parts_check():
    # Matrix of the negative Laurent coefficients of
    # (1+(1+u)H/u)^s Q(u,H), with Q unrestricted below total degree M.
    from math import comb
    count = tight = 0
    for q in [43, 97, 131]:
        for R in [1, 2, 3, 4, 5]:
            M = 4*R
            rows = [(i, j) for j in range(1, M) for i in range(1, j+1)]
            cols = [(a, b) for b in range(M-1) for a in range(M-1-b)]
            for s in [1, 2, -3, 9, 13, q//2, -q//3, q-1]:
                mat = []
                for i, j in rows:
                    row = []
                    for a, b in cols:
                        k = j-b
                        row.append(comb(s % q, k)*comb(k, a+i) % q if k >= a+i else 0)
                    mat.append(row)
                rank = nmod_mat(mat, q).rank()
                assert rank <= 4*R*R
                tight += rank == 4*R*R
                count += 1
    return count, tight


def sharper_bounds():
    hi = Q(2149, 100)
    for h, k, r0, D0, per_mille in [(1, 17, 3, 2286, 469),
                                    (2, 14, 5, 3170, 891),
                                    (3, 12, 6, 2714, 850)]:
        n, chi = h*k, h*k*(k+1)
        assert factorial(n)*factorial(k)**h * B**r0 < (D0-1)**n
        assert Q(2, 1)/(Q(2148, 100)-3)+Q(r0, n) < 1
        R = (Q(105, 100)*(hi-3)**2+Q(1, B*B))*D0+Q(3, 2)
        assert (4*R+1)*chi/B < Q(per_mille, 1000)
        assert 8*chi*D0*200 < B
        print("subset", h, "D0", D0, "(4R+1)chi/p", float((4*R+1)*chi/B))


def sharper_zero_count():
    # Count common roots with Z^p-1 via gcd, also for the minus sign.
    from flint import nmod_poly
    counts = {1: 0, -1: 0}
    extra = {1: 0, -1: 0}
    for p in range(47, 240):
        if not isprime(p):
            continue
        for e in range(4, 2*p, 2):
            for sign in [1, -1]:
                q = p*e+sign
                if not isprime(q):
                    continue
                Z = nmod_poly([0, 1], q)
                ring = Z**p - 1
                for x, y, h, a0 in [(2, 3, 1, e), (7, 11, 2, 0), (3, 5, 3, 2*e)]:
                    a = (a0+p//2) % p-p//2
                    R = (h*e+abs(a)+p-1)//p
                    chi = 2*h
                    if (4*R+1)*chi >= p or 2*chi*R >= e or 4*R >= q:
                        continue
                    test = (Z**max(a, 0)*(Z**h-x)**e - Z**max(-a, 0)*(Z**h-y)**e)
                    m = ring.gcd(test).degree()
                    assert 4*R*m <= 2*chi*R+p*(3*R-1)+e*h+abs(a)
                    counts[sign] += 1
                    if chi*(8*R-1) >= p or chi*(4*R-1) >= e:
                        extra[sign] += 1
    return counts, extra

def even_bounds():
    from flint import fmpz_mat
    from math import gcd
    t = Q(2149, 100)
    # The complex gamma factor contributes at most -2.41 here.
    margin = Q(12, 5)
    assert Q(100002, 10**5)*(t+Q(200003, B-1)-Q(241, 100)) < Q(1002, 1000)*(t-margin)
    assert (Q(2004, 1000)*Q(1000001, 1000000))**2 < Q(998, 1000)**2*Q(404, 100)
    pi0 = Q(314159, 100000)
    def phi(d):
        return sum(gcd(i, d) == 1 for i in range(1, d+1))
    data = []
    for h, k, a, r, D in [(1, 12, 0, 2, 1142), (0, 0, 12, 2, 1655),
                           (2, 9, 0, 3, 1158), (1, 10, 8, 3, 1453),
                           (2, 9, 6, 4, 1484)]:
        m = h*k
        n = m+a
        rows = []
        for i in range(n):
            v = [0]*n
            v[i] = i % k+1 if i < m else i-m+1
            rows.append((v, 3 if i < m else 2))
        if m:
            rows.append((list(range(1, k+1))*h+[0]*a, 3))
        for d in range(1, a+1):
            rows.append(([0]*m+[phi(d)*(j % d == 0) for j in range(1, a+1)], 1))
        W = sum(w for v, w in rows)
        G = [[sum((6//w)*v[i]*v[j] for v, w in rows) for j in range(n)] for i in range(n)]
        det = int(fmpz_mat(G).det())
        assert det > 0
        radius_squared = Q(18*(n-2)*D*D, 4*n*W)
        assert (pi0*radius_squared)**n > (factorial(n//2)*(n-2)*B**r)**2*det
        chi = h*k*(k+1)+a*(a+1)+sum(phi(d) for d in range(1, a+1))
        R = Q(404, 100)*(t-margin)**2*D+1
        ratio = (4*R+1)*chi/B
        assert ratio < Q(96, 100)
        assert 8*chi*D < B
        data.append((h, k, a, chi, W, D, int(ratio*1000)+1))
    print("even lattices (h,k,a,chi,W,D,ceiling per mille)", data)


def even_divisor_check(q, logs, k=12):
    # Divisors on G_m. The central denominator has multiplicity two.
    scale = lcm(*range(1, k+1))
    N = (q-1)*scale
    rows = {}
    for h, loga in enumerate(logs):
        for j in range(1, k+1):
            for sign in (1, -1):
                start = sign*loga*(scale//j)
                for i in range(j):
                    mask = (start+i*(N//j)) % N
                    rows.setdefault(mask, [0]*(3*k))[k*h+j-1] += 1
            if h == 2:
                for i in range(j):
                    rows.setdefault(i*(N//j), [0]*(3*k))[k*h+j-1] -= 2
    assert nmod_mat(list(rows.values()), 65537).rank() == 3*k


def even_zero_count():
    from flint import nmod_poly
    count = 0
    for p in range(41, 220):
        if not isprime(p):
            continue
        for e in range(4, 2*p, 2):
            q = p*e+1
            if not isprime(q):
                continue
            Z = nmod_poly([0, 1], q)
            ring = Z**p-1
            for j in [1, 2, 3]:
                X = Z**j
                num = (2-X)*(2*X-1)
                for den, chi in [(X, 2*j), ((1-X)**2, 3*j)]:
                    D = 2*j
                    R = (e*D+p-1)//p
                    if (4*R+1)*chi >= p or 2*chi*R >= e or 4*R >= q:
                        continue
                    m = ring.gcd(num**e-den**e).degree()
                    assert 4*R*m <= 2*chi*R+p*(3*R-1)+e*D
                    count += 1
    return count


if __name__ == "__main__":
    even_bounds()
    print("even zero counts", even_zero_count())
    check_bounds()
    print("zero estimates", check_zero_count())
    print("three-family divisor matrices", check_divisors())
    sharper_bounds()
    print("principal parts, tight", principal_parts_check())
    print("sharper zero counts, new cases", sharper_zero_count())

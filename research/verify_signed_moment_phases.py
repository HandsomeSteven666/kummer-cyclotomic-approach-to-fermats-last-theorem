"""Checks for R22-R43. Uses python-flint, no integer Fermat hypotheses."""
from itertools import combinations
from math import isqrt
from random import Random
from flint import nmod_mat


def prime(n):
    return n > 1 and all(n % x for x in range(2, isqrt(n)+1))


def tame(p, q):
    # zeta lifts a p-th root of unity at q.  In a shifted branch put
    # y = zeta^s(1+c q^p).  Strip q^p from the only nonunit factor.
    assert q % p == 1
    z = next(t for t in (pow(x, (q-1)//p, q) for x in range(2, q)) if t != 1)
    logz = {pow(z, i, q): i for i in range(p)}
    char = [None]+[logz[pow(i, (q-1)//p, q)] for i in range(1, q)]
    L = [0]+[char[(1-pow(z, i, q)) % q] for i in range(1, p)]
    # Exact product rather than just the linearized expression.
    mod = q**(p+1)
    xi = pow(z, q**p, mod)
    assert xi % q == z and pow(xi, p, mod) == 1
    count = 0
    for c in [1, 2, 3, p, q-1]:
        for s in range(p):
            y = pow(xi, s, mod)*(1+c*q**p) % mod
            eta = (1-pow(y, p, mod)) % mod
            assert eta == (-p*c % q)*q**p
            D = 1
            for h in range(1, p):
                u = (1-pow(xi, h, mod)*y) % mod
                if (h+s) % p == 0:
                    assert u % q**p == 0
                    u //= q**p
                assert u % q
                D = D*pow(u, -h, q) % q
            assert char[D] == s*char[eta//q**p] % p
            assert (-sum(h*L[h] for h in range(1, p))) % p == 0
            count += 1
    return count


def columns(p):
    evens = list(range(2, p-1, 2))
    rng = Random(p)
    full = chosen = discarded = 0
    # j=1 retains the entire simultaneous weight space.
    for N in range(0, p-1, 2):
        labels = [(k, (N-k) % (p-1)) for k in evens if k != N]
        M = nmod_mat([[(pow(i, k, p)-1) *
                       (pow(i-1, b, p)-pow(i, b, p)-1) % p
                       for i in range(2, p)] for k, b in labels], p)
        assert M.rank() == len(labels)
        full += len(labels)
        # Random formal supports, including even/odd pair collisions.
        for size in [1, 2, min(isqrt(p), len(evens)-1)]:
            J = set(rng.sample(evens[1:], size))
            J0 = {k for k in J if rng.randrange(4)}
            Spos = {k for k in J if rng.randrange(4)}
            Sneg = {p-k for k in J0 if rng.randrange(4)}
            pairs = [(a, c) for S in [Spos, Sneg] for a, c in combinations(S, 2)]
            T = {(2-a) % (p-1) for a in J0}
            T |= {(a+c) % (p-1) for a, c in pairs}
            assert len(T) <= len(J)**2
            if N in T:
                discarded += 1
                continue
            assert all((a+c-N) % (p-1) for a, c in pairs)
            # Direct double sum at a representative and check the projected
            # columns against the coefficients of the original product.
            even = {k: rng.randrange(p) for k in evens}
            s = {k: rng.randrange(p) for k in range(p-1)}
            val = [sum(s[k]*pow(i, k, p) for k in s) % p for i in range(p)]
            r = [sum(even[k]*pow(i, k, p) for k in evens) % p for i in range(p)]
            for i in [2, 3, (p+1)//2, p-1]:
                projected = -sum(pow(t, -N, p)*(val[t*i % p]-val[t]) *
                                 (r[(i-1)*t % p]-r[t*i % p]-r[t])
                                 for t in range(1, p)) % p
                assert projected == sum(s[k]*even[b]*int(M[l, i-2])
                                        for l, (k, b) in enumerate(labels)) % p
                chosen += 1
    return full, chosen, discarded


def triangle_blocks(p):
    from math import comb
    # Bernoulli recurrence through p-3, including at the upper endpoint N=p-1.
    bern = [1]
    for j in range(1, p-2):
        bern.append(-sum(comb(j+1, k)*bern[k] for k in range(j))
                    * pow(j+1, -1, p) % p)
    weights = list(range(0, p-1, 2))
    count = cases = endpoints = 0
    for N in range(2, p, 2):
        lab = [(k, (N-k) % (p-1)) for k in weights if (N-k) % (p-1)]
        M = nmod_mat([[(pow(i, k, p)-1)*pow(i-1, d, p)-pow(i, k+d, p)+1
                       for i in range(2, p)] for k, d in lab], p)
        assert M.rank() == len(lab)
        count += len(lab)
        if N == 2:
            continue
        y = {k: -2*comb(N, k)*bern[N-k]*pow(N, -1, p) % p
             for k in range(2, N, 2)}
        assert (6*y[N-2]+N-1) % p == 0
        Z = nmod_mat([[y.get(k, 0) for k, d in lab]], p)*M
        for i in range(2, p):
            assert int(Z[0, i-2]) == (pow(i, N-1, p)-i) % p
            cases += 1
            endpoints += int(N == p-1)
    return count, cases, endpoints


def triangle_tame(p, q):
    # Use a=q, b=1 and the prescribed first-order lifts of three p-th roots.
    # The individual determinants may have negative nonzero (mod p)
    # valuations, but the product around a triangle is a local pseudo-unit.
    z = next(t for t in (pow(x, (q-1)//p, q) for x in range(2, q)) if t != 1)
    logz = {pow(z, i, q): i for i in range(p)}
    char = [None]+[logz[pow(i, (q-1)//p, q)] for i in range(1, q)]
    m = q*q
    xi = pow(z, q, m)
    assert xi % q == z and pow(xi, p, m) == 1
    half = pow(2, -1, p)
    L = [0]+[(char[(1-pow(z, i, q)) % q]+char[p]-i*half*char[z]) % p
             for i in range(1, p)]
    rng = Random(q+p)
    s = [0]+[rng.randrange(p) for _ in range(p-1)]
    Y = [pow(xi, s[i], m)*(1+q*(pow(z, i, q)-1)*pow(p, -1, q)) % m
         for i in range(p)]
    assert all((pow(Y[i], p, m)*(1+q)-1-q*pow(z, i, q)) % m == 0
               for i in range(p))

    def shifted(i, j):
        y = Y[i]*pow(Y[j], -1, m) % m
        valuation, unit = 0, 1
        for h in range(1, p):
            u = (1-pow(xi, h, m)*y) % m
            if not u % q:
                valuation -= h
                u //= q
            assert u % q
            unit = unit*pow(u, -h, q) % q
        return valuation, unit

    checks = 0
    for i in range(1, p):
        for j in {1, 2, p-i, (i+3) % p} - {i, 0}:
            A, B, C = shifted(i, j), shifted(j, 0), shifted(0, i)
            assert (A[0]+B[0]+C[0]) % p == 0
            ans = char[A[1]*B[1]*C[1] % q]
            assert ans == ((s[i]-s[j])*L[(i-j) % p]-s[i]*L[i]+s[j]*L[j]
                           +half*char[z]*(s[i]*j-s[j]*i)) % p
            checks += 1
    return checks, checks*int(not char[z])


def sparse_branches(p):
    from itertools import product
    from math import factorial
    # Work modulo (pi^(p-1)) = (p) in O_K, then test full rank separately
    # at a split auxiliary prime.  The latter is only a check on examples.
    from flint import nmod_poly
    X = nmod_poly([1, -1], p)
    s = min(8, (p-2)//4)
    m = min(6, 1+(p-2)//(2*s))
    if min(s, m) < 2:
        return 0, 0
    assert 2*s*(m-1) < p-1
    subsets = {}
    for e in product([0, 1], repeat=s):
        u = sum((i+1)*x for i, x in enumerate(e)) % p
        subsets.setdefault(u, []).append(e)
    group = max(subsets.values(), key=len)
    group = group[:m]
    m = len(group)
    if m < 2:
        return 0, 0
    val = []
    for e in group:
        u = {j*(i+1) % p: j*(e[i]-group[0][i]) for i in range(s) for j in [1, -1]}
        assert sum(i*c for i, c in u.items()) % p == 0
        slope = sum(c*X**i for i, c in u.items())
        R = [nmod_poly([1], p)]+[nmod_poly([], p) for _ in range(m-1)]
        for i, c in u.items():
            if not c:
                continue
            H = [c**k*pow(factorial(k), -1, p)*X**(i*k) for k in range(m)]
            R = [sum(R[j]*H[k-j] for j in range(k+1)).truncate(p-1) for k in range(m)]
        assert all((factorial(k)*R[k]-slope**k).truncate(p-1).is_zero()
                   for k in range(m))
        val.append(slope)
    for f, g in combinations(val, 2):
        pol = (f-g).truncate(p-1)
        assert any(pol[j] for j in range(2*s+1))
    for a in range(2, 500, 2):
        q = a*p+1
        if not prime(q):
            continue
        z = next(t for t in (pow(x, a, q) for x in range(2, q)) if t != 1)
        rows = []
        for e in group:
            U = [1]+[0]*(m-1)
            for i in range(s):
                for j in [1, -1]:
                    c = j*(e[i]-group[0][i])
                    b = pow(z, j*(i+1), q)
                    H = [1]
                    for k in range(1, m):
                        H.append(H[-1]*b*(c-(k-1)*p)*pow(k, -1, q) % q)
                    U = [sum(U[v]*H[k-v] for v in range(k+1)) % q for k in range(m)]
            rows.append(U)
        if nmod_mat(rows, q).rank() == m:
            return m, m*m
    raise AssertionError("no witness on tested list")


def check_triangles():
    total = [0]*7
    for p in range(11, 102, 2):
        if not prime(p):
            continue
        for k, c in enumerate(triangle_blocks(p)):
            total[k] += c
        for d in (p, p*p):
            q = 2*d+1
            while not prime(q):
                q += 2*d
            for k, c in enumerate(triangle_tame(p, q)):
                total[3+k] += c
        for k, c in enumerate(sparse_branches(p)):
            total[5+k] += c
    print("triangle columns, inverse entries, endpoints, local, q_v=0, sparse rows, entries", total)
    B = 2147483867
    assert 3000*2148*3+2100*100*B < 33*B*2148*3
    assert 1000*399*B+17600000*(isqrt(B)+1) < 26*40*399*(B-1)
    assert 2**(40*31) < B**40
    print("checked constants at B", B)


if __name__ == "__main__":
    check_triangles()
    tests = [0, 0, 0]
    branches = 0
    for p in range(11, 102, 2):
        if not prime(p):
            continue
        for i, num in enumerate(columns(p)):
            tests[i] += num
        for a in [2, 2*p]:
            q = a*p+1
            while not prime(q):
                q += p
            branches += tame(p, q)
    print("columns, direct projections, excluded weight blocks", tests)
    print("local specializations", branches)

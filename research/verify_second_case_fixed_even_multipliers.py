"""Fixed-multiplier norm certificates for q=kp+1 in Case II."""

from math import gcd, prod
from itertools import combinations_with_replacement
from sys import argv

from flint import fmpz, fmpz_poly, nmod_mat
from sympy import divisors, primerange, primitive_root


EXPECTED = {
    8: (1, [], [17], []),
    10: (4, [], [], []),
    14: (1, [], [], []),
    16: (3, [], [10597], [7]),
    20: (3, [], [], []),
    22: (5, [31], [2593], []),
    26: (8, [], [], []),
    28: (6, [], [], []),
    32: (5, [11], [1031], []),
}

SEEDS = dict(zip(range(6, 62, 2), (
    139, 89, 131, 277, 659, 593, 739, 461, 419, 1033, 443, 1709, 2131,
    929, 443, 829, 1103, 1481, 967, 2069, 1427, 1489, 2351, 3797, 2539,
    1289, 3539, 2221,
)))

UNSCALED_EXCEPTIONS = {
    8: [], 10: [], 14: [353], 16: [7], 20: [], 22: [5491039],
    26: [1277, 61463], 28: [], 32: [53, 1547538359],
}


def norm_sets(k):
    x = fmpz_poly([0, 1])
    phi = fmpz_poly.cyclotomic(k)
    powers = [x**i % phi for i in range(k)]
    units = [a for a in range(k) if gcd(a,k) == 1]
    visited = set()
    sums, shifts, ap = set(), set(), set()
    for a in range(k):
        shifts.add(abs(int(phi.resultant(k//2+powers[a]))))
        for b in range(k):
            if (a,b) in visited:
                continue
            visited.update(((a*i)%k, (b*i)%k) for i in units)
            sums.add(abs(int(phi.resultant(1+powers[a]+powers[b]))))
            shifts.add(abs(int(phi.resultant(k//2+powers[a]-powers[b]))))
            if a or b:
                ap.add(abs(int(phi.resultant(2-powers[a]-powers[b]))))
    assert 0 not in sums | shifts | ap
    return sums, shifts, ap


def unscaled_sum_exceptions(k):
    x = fmpz_poly([0, 1])
    phi = fmpz_poly.cyclotomic(k)
    powers = [x**i % phi for i in range(k)]
    norms = {abs(int(phi.resultant(k+2*a-b)))
             for a in powers for b in [fmpz_poly([]), *powers]}
    assert 0 not in norms
    failures = []
    for p,q in sorted(primitive_pair_factors(norms, k)):
        generator = int(primitive_root(q))
        group = {pow(generator,p*i,q) for i in range(k)}
        if (pow(p,p-1,q)+2)%q in group | {0}:
            failures.append(p)
    if k in UNSCALED_EXCEPTIONS:
        assert failures == UNSCALED_EXCEPTIONS[k]
    return failures


def primitive_pair_factors(norms, k):
    primes = set()
    for n in norms:
        fac = fmpz(n).factor()
        assert all(q.is_prime() for q, _ in fac) and prod(q**e for q,e in fac) == n
        for q, _ in fac:
            if (q-1) % k:
                continue
            p = (q-1)//k
            if p >= 7 and k%p and p.is_prime():
                primes.add((int(p),int(q)))
    return primes


def local(p, q, k):
    gen = int(primitive_root(q))
    group = {pow(gen,p*j,q) for j in range(k)}
    assert len(group) == k
    no_neighbors = all((-1-u)%q not in group for u in group)
    ell = pow(p,p-1,q)
    half = (ell+2)*pow(2,-1,q) % q
    strong_c = half != 0 and half not in group
    ap_free = all((2-u)%q not in group for u in group if u != 1)
    k0 = (2*pow(ell,p,q)-pow(ell+2,p,q))%q
    ratio = pow((ell+2)*pow(ell,-1,q),p,q)
    ap_equivalence = (k0 != 0 and k0 in group) == (ratio == 1)
    return no_neighbors, strong_c, ap_free, ap_equivalence


def certify(k):
    sums, shifts, ap = norm_sets(k)
    prop = [primitive_pair_factors(z,k) for z in (sums,shifts,ap)]
    candidates = sorted(set.union(*prop))
    c_bad, delta_bad, forced_bad = [], [], []
    for p,q in candidates:
        ok, c, ap_ok, eq = local(p,q,k)
        if not ok: forced_bad.append(p)
        if ok and not c: c_bad.append(p)
        if ok and not eq: delta_bad.append(p)
        assert ok or (p,q) in prop[0]
        assert c or (p,q) in prop[1]
        assert ap_ok or (p,q) in prop[2]
    print(k, 'candidate pairs', len(candidates), 'not forced by subgroup', forced_bad,
          'C exceptions among forced', c_bad, 'AP test exceptions among forced', delta_bad,
          flush=True)
    data = (len(candidates), forced_bad, c_bad, delta_bad)
    if k in EXPECTED:
        assert data == EXPECTED[k]
    return data


def verify_seed(k, q):
    p, rem = divmod(q-1, k)
    assert rem == 0 and fmpz(p).is_prime() and fmpz(q).is_prime() and gcd(k,p) == 1
    h = (q+1)//2
    generator = int(primitive_root(q))
    subgroup = {pow(generator, p*i, q) for i in range(k)}
    # Independent power test for the subgroup and the shared generator labels.
    assert subgroup == {a for a in range(1, q) if pow(a, k, q) == 1}
    for s in subgroup:
        for t in subgroup:
            a, b, c = (h*(s-t-k)%q, h*(t-s-k)%q, h*(s+t+k)%q)
            assert (a+c)%q == s and (b+c)%q == t and p*(a+b)%q == 1
            assert a*b*c%q and (pow(a, p, q)+pow(b, p, q)+pow(c, p, q))%q
    assert all((k+2*z)%q for z in subgroup)
    alpha = pow(k,p,q)
    beta = pow((k+2*alpha)*pow(k,-1,q), p,q)
    assert beta != 1 and (2-beta)%q not in subgroup | {0}
    assert all(z%q not in subgroup | {0} for z in (2, (pow(p,p-1,q)+2)*h))


def verify_coordinates():
    # These samples satisfy the modular hypotheses of (5), without assuming a Fermat point.
    p, q = 7, 71
    assert pow(2, 10, q) != 1
    for c in (p*q, 2*p*q):
        a, b = c-1, 1
        assert pow(-a, p, c) == 1 and (a+b)%q == 0
        c_odd = p*q
        base_primes = []
        for h in (c_odd-2, c_odd+2):
            witnesses = [int(ell) for ell, e in fmpz(h).factor()
                         if e%p and pow(int(ell),10,q) != 1]
            assert witnesses and all(c%ell for ell in witnesses)
            base_primes.append(witnesses[0])
        assert base_primes[0] != base_primes[1]
        for ell in base_primes:
            for j in (1,2,3):
                base = pow(-a,ell**(j-1),q)
                assert sum(pow(base,i,q) for i in range(ell))%q == ell%q
        # Complete factorizations for the two small layers belonging to ell=3.
        for j in (1,2):
            base = (-a)**(3**(j-1))
            value = 1+base+base*base
            fact = fmpz(value).factor()
            assert prod(r**e for r,e in fact) == value
            for r, _ in fact:
                assert r.is_prime() and gcd(int(r),2*p*a*b*c) == 1
                assert pow(-a,3**j,int(r)) == 1 and pow(-a,3**(j-1),int(r)) != 1
            assert any(e%p and pow(int(r),10,q) != 1 for r,e in fact)
    # The survivor beta=1 occurs even with both non-adjacency and linear exclusion.
    p, k = 431, 8
    q = k*p+1
    assert fmpz(q).is_prime() and fmpz(p).is_prime() and local(p,q,k) == (True,True,True,True)
    assert pow((k+2*pow(k,p,q))*pow(k,-1,q),p,q) == 1
    # The expansion in (8) uses the p-adic order of the difference, independently of global roots.
    for p in (7,11,1093,3511):
        h = 3
        depth = min(p-2,2*h-2)
        modulus = p**(depth+1)
        d = p*p+1
        x = 2*d+p**(2*h-2)
        z = x+pow(p,p-2,modulus)
        phi = sum(pow(z,j,modulus)*pow(x,p-1-j,modulus) for j in range(p))%modulus
        assert phi == p*pow(2*d,p-1,modulus//p)


def allowable_small_support(p):
    primes = set(primerange(3,102)) | {d+1 for d in divisors(p-1) if fmpz(d+1).is_prime()}
    assert all(pow(r,p-1,p*p) != 1 for r in primes - {2,p})
    support = []
    for r in sorted(primes - {2,p}):
        assert r < p
        inverse = pow(p,-1,r-1)
        l = pow(p,p-1,r)
        possible = (l+2)%r == 0  # c=0 forces the A phase at r<p.
        for a in range(r):
            b = pow((-1-pow(a,p,r))%r,inverse,r)
            if not a*b and pow(r,p-1,p*p) != 1:
                continue
            m = pow((a+1)%r,inverse,r)
            v = pow((b+1)%r,inverse,r)
            n = pow(p*(a+b)%r,inverse,r)
            assert n != 0
            x = -p*(m+v)*pow(2*n,-1,r)%r
            possible |= (l+2*pow(x,p,r))%r == 0
        if possible:
            support.append(r)
    return support


def quadratic_support(p):
    support = allowable_small_support(p)
    expected = {
        1093: [3,19,37,47,59,61,67,89,101],
        3511: [3,13,17,37,53,59,61,67,71,83,97],
    }
    assert support == expected[p]
    indices = list(combinations_with_replacement(range(len(support)),2))
    rows = {1: [], 2: []}
    forced_d = []
    for k in range(2,4*p+1,2):
        q = k*p+1
        if k%p == 0 or not fmpz(q).is_prime():
            continue
        gen = int(primitive_root(q))
        step, group, z = pow(gen,p,q), set(), 1
        for _ in range(k):
            group.add(z)
            z = z*step%q
        if any((-1-z)%q in group for z in group):
            continue
        fixed = (pow(p,p-1,q)+2)%q
        if not fixed:
            continue
        step, logs, z = pow(gen,k,q), {}, 1
        for i in range(p):
            logs[z] = i
            z = z*step%q
        marks = [logs[pow(r,k,q)] for r in support]
        fixed_log = logs[pow(fixed,k,q)]
        two_log = logs[pow(2,k,q)]
        for kappa in (1,2):
            shift = two_log if kappa == 2 else 0
            a, d = (fixed_log-shift)%p, (two_log-shift)%p
            row = [marks[i]*marks[j]*(1 if i == j else 2)%p for i,j in indices]
            row.extend(-(a+d)*x%p for x in marks)
            if kappa == 1:
                row.append(a*d%p)
            elif a:
                forced_d.append(q)
            rows[kappa].append(row)
    ranks = {k:(len(rs),len(rs[0]),nmod_mat(rs,p).rank()) for k,rs in rows.items()}
    assert (ranks[1],ranks[2],len(forced_d),forced_d[0],forced_d[-1]) == {
        1093: ((107,55,55),(107,54,54),106,17489,4713017),
        3511: ((319,78,78),(319,77,77),319,35111,49266353),
    }[p]
    assert all(cols == rank for _,cols,rank in ranks.values())
    print("quadratic p, support, (rows,columns,ranks), forced distinct D primes, first, last:",
          p,support,ranks,len(forced_d),forced_d[0],forced_d[-1])


if __name__ == "__main__":
    for k in map(int, argv[1:] or EXPECTED):
        certify(k)
        print("  L+2 exceptions (without filtering non-adjacency):", unscaled_sum_exceptions(k))
    for k,q in SEEDS.items():
        verify_seed(k,q)
    verify_coordinates()
    print(f"Verified {len(SEEDS)} three-root Frobenius seeds and both coordinate parities.")
    for p in (1093,3511):
        quadratic_support(p)

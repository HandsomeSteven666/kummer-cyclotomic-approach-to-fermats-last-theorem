"""Exact split-prime moment and integer-start certificates for real norm descent."""

from collections import Counter
from math import gcd

from flint import fmpz_mat, nmod_poly
from sympy import discrete_log, isprime, primerange, primitive_root
from verify_real_norm_conjugate_sieve import spectrum


def add_sets(left, right, n):
    return {(a+b) % n for a in left for b in right}


def overlaps(p, weights):
    n = p-1
    double = add_sets(weights, weights, n)
    triple = add_sets(double, weights, n)
    shifted = lambda values, s: {(v+s) % n for v in values}
    rivals = triple | shifted(double,-2) | shifted(weights,-4) | shifted(double,-4)
    return sorted(shifted(weights,-6) & rivals)


def surviving_moments(p, weights):
    """Remove isolated W and V terms and isolated diagonal V^2 terms in the identity."""
    n = p-1
    U = set(weights)
    V,W = U.copy(),U.copy()
    while V:
        blocks = {}
        def record(i,term):
            blocks.setdefault(i % n,set()).add(term)
        for w in W:
            record(w-4,('w',w))
            for u in U:
                record(w+u-2,('wu',))
                for t in U:
                    record(w+u+t,('wuu',))
        for v in V:
            record(v-6,('v',v))
            for u in U:
                record(v+u-4,('vu',))
            for t in V:
                record(v+t-2,('v2',v) if v==t else ('cross',))
                for u in U:
                    record(v+t+u,('vvu',))
        isolated = {next(iter(terms)) for terms in blocks.values() if len(terms)==1}
        rem_v = {item[1] for item in isolated if item[0] in ('v','v2')}
        rem_w = {item[1] for item in isolated if item[0]=='w'}
        if not rem_v and not rem_w:
            break
        V -= rem_v
        W -= rem_w
    return sorted(V)


def annihilator(p, weights):
    n = p-1
    gen = int(primitive_root(p))
    row = {1:1}
    factors = []
    for k in weights:
        g = gcd(n,k)
        if g > 2:
            d, a = pow(gen,n//g,p), 1
        else:
            a = 2 if pow(2,n//2,p) == 1 else 4
            log_a = int(discrete_log(p,a,gen))
            d = pow(gen, (log_a//g)*pow(k//g,-1,n//g) % (n//g), p)
        assert pow(d,k,p) == a
        if (d,a) not in factors:
            factors.append((d,a))
    if not any(a == 1 for d,a in factors):
        factors.append((gen,1))
    for d,a in factors:
        nxt = Counter()
        for i,c in row.items():
            di = d*i % p
            nxt[min(di,p-di)] += c
            nxt[i] -= a*c
        row = {i:c for i,c in nxt.items() if c}
    assert row and sum(row.values()) == 0
    assert all(sum(c*pow(i,k,p) for i,c in row.items()) % p == 0 for k in weights)
    return factors,row


def start_certificate(p,ell,root,row,labels=12):
    e = (ell-1)//p
    one = nmod_poly([1],ell)
    result = None
    degrees = []
    for i in range(1,min(labels,(p-1)//2)+1):
        left = right = guard = one
        for j,c in row.items():
            v = pow(root,i*j % p,ell)
            h = pow(2-v-pow(v,-1,ell),-1,ell)
            factor = nmod_poly([h,-1],ell)
            guard = guard*factor
            if c>0:
                left = left*factor**c
            else:
                right = right*factor**(-c)
        condition = guard*(left**e-right**e)
        assert condition
        result = condition if result is None else result.gcd(condition)
        degrees.append(result.degree())
        if result.degree() == 0:
            break
    return degrees


def universal_bound(p,ell,relation):
    e = (ell-1)//p
    support = len(relation)
    B = sum(j*abs(c) for j,c in relation.items())
    S = sum(relation)
    N = p-1-2*support
    if N>2*e*B:
        return 'degree'
    if N>0 and N**3>324*p*e*B*S and N*ell>24*p*e*B:
        return 'common zeros'
    return None


def small_relation(p,ell,weights):
    # Reduction only proposes integer relations. Each proposed relation and bound is checked exactly.
    r = len(weights)
    for size in range(r+1,min(15,(p-1)//2)+1):
        basis = [[int(j == i)*j for j in range(1,size+1)]
                 + [p*pow(i,k,p) for k in weights] for i in range(1,size+1)]
        basis += [[0]*size+[int(j==i)*p*p for j in range(r)] for i in range(r)]
        for row in fmpz_mat(basis).lll().tolist():
            if any(row[size:]):
                continue
            relation = {j:int(v)//j for j,v in enumerate(row[:size],1) if v}
            assert relation and all(int(row[j-1])==j*c for j,c in relation.items())
            assert all(sum(c*pow(j,k,p) for j,c in relation.items())%p==0 for k in weights)
            if any(c%ell==0 for c in relation.values()):
                continue
            criterion = universal_bound(p,ell,relation)
            if criterion:
                return criterion,relation
    return None


def check_independent_rows():
    # Exhaust every pair of projective local parameters, including a pole in either row.
    p,ell = 53,107
    e = (ell-1)//p
    assert isprime(ell) and universal_bound(p,ell,{1:-4,2:1}) == 'degree'
    xi = pow(int(primitive_root(ell)),e,ell)
    rows = []
    for j,c in ((1,-4),(2,1)):
        values = [pow(2-pow(xi,j*i,ell)-pow(xi,-j*i,ell),-1,ell) for i in range(1,p)]
        rows.append([[pow((h-t)%ell,e*c,ell) if h!=t else 0 for h in values]
                     for t in range(ell)]+[[1]*(p-1)])
    largest = 0
    for a,left in enumerate(rows[0]):
        for b,right in enumerate(rows[1]):
            if a==b==ell:
                continue
            counts = Counter(x*y%ell for x,y in zip(left,right) if x and y)
            multiplicity = max(counts.values())
            assert multiplicity <= 24 and len(counts)>1
            largest = max(largest,multiplicity)
    print('independent rows',p,ell,'nonhigh pairs',(ell+1)**2-1,'maximum multiplicity',largest)


def check_missing_top(p,ell,k):
    # Compare ordinary labels only. Both singular values remain completely free in each comparison.
    xi,ms = moments(p,ell,[k])
    assert ms[k]==0 and ms[2*p-8-k]!=0
    g = (p-1)//2
    e = (ell-1)//p
    log = {pow(xi,i,ell):i for i in range(p)}
    trace = [(pow(xi,i,ell)+pow(xi,-i,ell)) % ell for i in range(p)]
    def row(b,a):
        values = []
        for i in range(1,g+1):
            s = trace[b*i%p]
            w = (trace[b*a%p]-s)*pow(2-s,-1,ell)%ell
            values.append(None if not w else log[pow(w,e,ell)])
        return values
    candidates = {a:row(1,a) for a in range(1,g+1)}
    for b in range(2,g+1):
        weight = pow(b,k,p)
        others = [row(b,a) for a in range(g+1)]
        candidates = {a:start for a,start in candidates.items() if any(
            len({(y-weight*x)%p for x,y in zip(start,other) if x is not None and y is not None})<=1
            for other in others)}
        if not candidates:
            break
    assert not candidates
    print('vanishing top moment',p,ell,k,'last conjugate',b,flush=True)


def moments(p,ell,weights):
    e = (ell-1)//p
    xi = pow(int(primitive_root(ell)),e,ell)
    logs = {}
    v = 1
    for i in range(p):
        logs[v] = i
        v = v*xi % ell
    assert len(logs) == p and v == 1
    values = [0]*p
    for root,i in logs.items():
        if i:
            values[i] = logs[pow(1-root,e,ell)]
    return xi,{k:-sum(pow(i,(-k)%(p-1),p)*values[i] for i in range(1,p)) % p
               for k in set(weights) | {p-3,p-5,p-7}}


def check_row(p,ell,xi):
    # Recover moments independently from all labels of completed rows, with a free singular value.
    n = p-1
    e = (ell-1)//p
    log = {pow(xi,i,ell):i for i in range(p)}
    M = lambda i: (log[pow(1-pow(xi,i % p,ell),e,ell)]-i*e*pow(2,-1,p)) % p
    co = {j:-sum(pow(i,n-j,p)*M(i) for i in range(1,p)) % p for j in range(0,n,2)}
    for b,a,delta in [(2,3,11),(3,0,0),(4,5,0)]:
        ev = lambda i: sum(m*pow(i,j,p) for j,m in co.items()) % p
        def value(i):
            args = (b*(i-a),b*(i+a),b*i)
            base = ev(args[0])+ev(args[1])-2*ev(args[2])
            if i not in {a,p-a}:
                assert (base-M(args[0])-M(args[1])+2*M(args[2])) % p == 0
            return base+delta*(a != 0 and i in {a,p-a})
        u,v,w,t = [-sum(pow(i,2*s,p)*value(i) for i in range(1,p)) % p for s in range(1,5)]
        x,z = pow(b,-2,p),a*a
        A,B,C = [co[n-2*j] for j in (1,2,3)]
        assert (u+2*delta*z) % p == 0
        assert (v-z*(u+12*A*x)) % p == (w-z*z*(u+30*A*x)-30*B*x*x*z) % p == 0
        assert (t-z**3*(u+56*A*x)-140*B*x*x*z*z-56*C*x**3*z) % p == 0


def run(p, *, ell=None, weights=None, verbose=True):
    if weights is None:
        weights = spectrum(p)
    if ell is None:
        ell = next(e*p+1 for e in range(2,10000,2) if isprime(e*p+1))
    assert isprime(p) and isprime(ell) and (ell-1)%p == 0
    xi,ms = moments(p,ell,weights)
    n = p-1
    A,B,C = [ms[n-j] for j in (2,4,6)]
    collision = overlaps(p,weights)
    surviving = surviving_moments(p,weights)
    factors,row = annihilator(p,weights)
    degrees = start_certificate(p,ell,xi,row)
    invariants = ((2*A*C-3*B*B)%p,(63*A*C-125*B*B)%p)
    h = gcd(n,*(k-weights[0] for k in weights))
    coset_ok = h>8 and ((weights[0]+2)%h != 0 or invariants[1] != 0) and (
        (weights[0]+4)%h != 0 or invariants[0] != 0)
    if not (degrees[-1] == 0 and A and B and all(ms[k] for k in weights)):
        return None
    assert (not surviving and n-2 not in weights) or coset_ok or h>8
    assert pow(2,n,p*p) != 1 or (p == 3511 and (pow(3,n,p*p)-1)//p == 7)
    if verbose and p < 700:
        check_row(p,ell,xi)
    result = (p,ell,xi,weights,[ms[k] for k in weights],(A,B,C),collision,surviving,h,invariants,
              factors,sorted(row.items()),degrees,(pow(2,n,p*p)-1)//p)
    if verbose:
        print(*result,flush=True)
    return result


def verify_interval(bound):
    ranks, attempts_used, label_counts = Counter(),Counter(),Counter()
    retries = []
    analytic = Counter()
    moment_tests = Counter()
    missed = []
    max_e = (0,0)
    for p in primerange(13,bound+1):
        weights = spectrum(p)
        if not weights:
            continue
        attempt = 0
        for e in range(2,2000,2):
            if not isprime(e*p+1):
                continue
            attempt += 1
            result = run(p,ell=e*p+1,weights=weights,verbose=False)
            if result is not None:
                break
        else:
            raise AssertionError(('uncertified exponent',p))
        ranks[len(weights)] += 1
        attempts_used[attempt] += 1
        label_counts[len(result[-2])] += 1
        moment_tests['coefficient elimination' if not result[7] and p-3 not in weights
                     else 'subgroup'] += 1
        if attempt>1:
            retries.append((p,e*p+1))
        max_e = max(max_e,(e,p))
        direct = small_relation(p,e*p+1,weights)
        if direct:
            analytic[direct[0]] += 1
        else:
            missed.append(p)
    print('bound',bound,'ranks',dict(ranks),'prime attempts',dict(attempts_used),
          'labels',dict(label_counts),'largest cofactor',max_e,'retries',retries,
          'moment tests',dict(moment_tests),'direct real-state tests',dict(analytic),
          'no short certificate found',missed,flush=True)
    if bound>=3511:
        from polylog_checks import case
        case3511 = case(3511)
        assert not case3511['Li2_Li4_full_orbit_candidates']
        print('3511 first-case L2 orbit',case3511['Li2_full_orbit_candidates'],
              'L4 values',[x['Li4'] for x in case3511['values_on_orbit_of_2']])


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bound',type=int,help='also verify every irregular exponent up to this bound')
    args = parser.parse_args()
    check_independent_rows()
    check_missing_top(37,2591,34)
    check_missing_top(37,32783,32)
    for exponent in (37,491,617,647,8191,16843,27361,524287):
        assert run(exponent) is not None
    for p,ell,k,d,count in ((8191,376787,7680,16,13),(524287,8388593,400910,4,1851)):
        assert pow(d,k,p)==2 and universal_bound(p,ell,{1:-2,d:1})=='degree'
        N,B,S = p-5,d+2,d+1
        degree_limit = (N-1)//(2*B)
        common_zero_limit = (N**3-1)//(324*p*B*S)
        assert N>24*B and sum(bool(isprime(e*p+1)) for e in range(2,degree_limit+1,2))==count
        print(p,'degree cofactor limit',degree_limit,'primes',count,'common-zero limit',common_zero_limit)
    balanced = {1:4,2:-1,3:-1,4:-1,5:-2,6:1}
    assert sum(balanced.values())==0 and universal_bound(691,6911,balanced)=='degree'
    assert all(sum(c*pow(j,k,691) for j,c in balanced.items())%691==0 for k in spectrum(691))
    if args.bound:
        verify_interval(args.bound)

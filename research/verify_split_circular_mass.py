"""Certificates for the shared split-prime factor of the original coordinate sum."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from math import gcd, isqrt

from flint import nmod_mat
from sympy import factorint, isprime, primerange, primitive_root

from verify_fermat_root_differences_and_split_support import (
    collision_degree, higher_order_bound, irregular_weights, single_prime_bound, split_cost,
)
from verify_split_norm_moments import moments


def short_relation(p, k):
    seen = {}
    for pair in combinations_with_replacement(range(1, (p+1)//2), 2):
        value = sum(pow(i, -k, p) for i in pair) % p
        if value in seen:
            return seen[value], pair
        seen[value] = pair
    raise AssertionError((p, k))


def verify_quadratic_phases(p, k, pair):
    # Subtract the average phase. All translation differences then live on one character.
    left, right = pair
    for b in range(1, p):
        phase = lambda i: (7 + 3*pow(b*i, -k, p)) % p
        assert (sum(map(phase, left))-sum(map(phase, right))) % p == 0


def unit_witness(p, spectrum):
    for e in range(2, 2*p+1, 2):
        ell = e*p+1
        if isprime(ell):
            _, ms = moments(p, ell, spectrum)
            if all(ms[k] for k in spectrum):
                return ell, [ms[k] for k in sorted(spectrum)]
    raise AssertionError((p, spectrum))


def split_cover(p, spectrum):
    old = split_cost(p, spectrum)
    g = (p-1)//2
    parts = []
    for q in factorint(g):
        if q == 2:
            continue
        visible = {w for w in range(2, p-1, 2) if (w-1) % q == 0}
        restricted = {1} | {w % q for w in spectrum if w % q}
        costs = {}
        def add(method, value, multiplier=1):
            if value and multiplier*value < p:
                costs[method] = multiplier*value
        add('all', collision_degree(g,len(visible | spectrum),p,p-1))
        add('cosets', collision_degree(g//q,sum(w % q == 0 for w in spectrum),p,p-1),q)
        add('subgroup', collision_degree(q,len(restricted),p,p-1))
        local = collision_degree(q,1,p,p-1)
        global_degree = collision_degree(g-g//q,len(spectrum),p,p-1)
        if local and global_degree:
            add('convolution',global_degree,2*local)
        if not costs:
            return old, old
        parts.append(min(costs.values()))
    return (min(old,sum(parts)), old) if parts else (old,old)


def check_convolution():
    p, q = 157, 13
    g = (p-1)//2
    generator = int(primitive_root(p))
    step = pow(generator,(p-1)//q,p)
    lift = [pow(step,j,p) for j in range(q)]
    def difference(labels, weights, degree):
        seen = {}
        for labels_used in combinations_with_replacement(labels,degree):
            signature = tuple(sum(pow(x,w,p) for x in labels_used) % p for w in weights)
            if signature in seen:
                result = Counter(seen[signature])
                result.subtract(labels_used)
                return result
            seen[signature] = labels_used
        raise AssertionError((weights,degree))
    local = difference(lift,[1],3)
    unsigned = lambda x: min(x%p, -x%p)
    omitted = {unsigned(pow(generator,i,p)) for i in range(g//q)}
    allowed = [i for i in range(1,g+1) if i not in omitted]
    global_relation = difference(allowed,[62,110],3)
    convolved = Counter()
    for x,a in local.items():
        for y,b in global_relation.items():
            convolved[unsigned(x*y)] += a*b
    degrees = {62,110} | {w for w in range(2,p-1,2) if (w-1) % q == 0}
    assert any(convolved.values()) and sum(convolved.values()) == 0
    assert all(sum(v*pow(i,w,p) for i,v in convolved.items()) % p == 0 for w in degrees)
    print('integer convolution',p,q,'degree',sum(v for v in convolved.values() if v>0),
          'annihilated weights',sorted(degrees))


def check_two_weights():
    systems = 0
    for p in (13,17,19):
        points = sorted({t*t % p for t in range(1,p)})
        forms = [(0,1)] + [(1,a) for a in range(p)]
        s = p-3
        h = -(s-1)*pow(2,-1,p) % p
        for a,b in forms:
            for c,d in forms:
                matrix = []
                for x in points:
                    P,Q = (a+b*x) % p, (c+d*x) % p
                    matrix.append([P*P, P*P*x, -h*P*Q, -h*P*Q*x, (1-h)*Q**3])
                left = nmod_mat([row[:-1] for row in matrix],p)
                solvable = left.rank() == nmod_mat(matrix,p).rank()
                assert solvable == ((a*d-b*c) % p == 0)
                systems += 1
    print('two-character cubic identity, projective pairs checked',systems)


def check_conjugate_multiplier():
    p = 491
    for left, right in combinations((292,336,338),2):
        delta = right-left
        weights = (1,1+delta,1-delta)
        values = {i:tuple(pow(i,w,p) for w in weights) for i in range(1,31)}
        signatures = {}
        for group in combinations_with_replacement(values,4):
            signature = tuple(sum(column) % p for column in zip(*(values[i] for i in group)))
            if signature in signatures:
                break
            signatures[signature] = group
        else:
            raise AssertionError((p,weights))
        first = signatures[signature]
        coeff = Counter(first)
        coeff.subtract(group)
        coeff = {j:e for j,e in coeff.items() if e}
        assert coeff and sum(abs(e) for e in coeff.values()) <= 8
        for t in range(1,p):
            for w in weights:
                assert sum(e*pow(t*j,w,p) for j,e in coeff.items()) % p == 0
        order = (p-1)//gcd(delta,p-1)
        # A general value at the one exceptional projective point is allowed.
        bad = sum(sum(e*t*j*(7 if pow(t*j,delta,p)==1 else 3)
                      for j,e in coeff.items()) % p != 0 for t in range(1,p))
        assert bad*order <= (p-1)*len(coeff)
        print('conjugate multiplier',p,delta,first,group,'exceptional embeddings',bad)


def cancellation_cost(p, spectrum):
    """Worst cost over the possible actual supports of the first real norm."""
    n = p-1
    best_for_support = []
    for size in range(len(spectrum)+1):
        for actual in combinations(sorted(spectrum), size):
            residual = sorted(spectrum.difference(actual))
            if not actual or gcd(n,*actual) > 2 or not residual:
                best_for_support.append(1)
                continue
            common = gcd(n, *(w-residual[0] for w in residual))
            costs = []
            if common > 2:
                limit = 2*(isqrt(p)+1)
                for cost in range(3, limit+1):
                    if any(pow(cost-b,common,p) == pow(b,common,p)
                           for b in range(1,(cost-1)//2+1)):
                        costs.append(cost)
                        break
                subgroup_degree = collision_degree(common//2,1,p,p-1)
                if subgroup_degree:
                    costs.append(2*subgroup_degree)
            if len(residual) == 2:
                order = n//common
                delta = residual[1]-residual[0]
                weights = {w % n for w in (1,1+delta,1-delta)}
                degree = collision_degree(n//2,len(weights),p,p-1)
                if degree and order > max(3,2*degree):
                    costs.append(Fraction(2*degree*order,order-2*degree))
            if not costs:
                return None
            best_for_support.append(min(costs))
    return max(best_for_support)


def main():
    check_convolution()
    check_two_weights()
    check_conjugate_multiplier()
    counts = {1: Counter(), 2: Counter()}
    smallest = {}
    faithful = 0
    savings = []
    full_counts = Counter()
    minimum_full = (Fraction(1), None)
    triple_results = []
    for p in primerange(37, 10000):
        spectrum = irregular_weights(p)
        if not spectrum:
            continue
        r = len(spectrum)
        ell, readings = unit_witness(p, spectrum)
        faithful += r == 1 and gcd(p-1, next(iter(spectrum))) == 2
        split, old = split_cover(p, spectrum)
        if split < old:
            savings.append((old-split,p,old,split))
        # A joint unit witness gives a norm-one root. The archimedean comparison costs one.
        gamma = Fraction(p-split-1,p)
        assert gamma > Fraction(1,2)
        beta = min(single_prime_bound(p, spectrum)[0], higher_order_bound(p, spectrum)[0])
        guaranteed = int(gamma // beta)+1
        cost = cancellation_cost(p, spectrum)
        if cost is not None:
            full_gamma = Fraction(p-split-cost,p)
            assert full_gamma > Fraction(1,2)
            full_counts[r, int(full_gamma // beta)+1] += 1
            if full_gamma < minimum_full[0]:
                minimum_full = (full_gamma,p)
        if r == 3:
            triple_results.append((p,str(cost),str(full_gamma) if cost is not None else None))
        group = min(r, 2)
        counts[group][guaranteed] += 1
        if group not in smallest or gamma < smallest[group][0]:
            smallest[group] = (gamma,p)
        if p in (37,59,67,149,157,263,347,491,839,8191,9923):
            pair = None
            if r == 1:
                k, = spectrum
                pair = short_relation(p,k)
                verify_quadratic_phases(p,k,pair)
            print(p, sorted(spectrum), 'unit',ell,readings,'split cost',split,'mass',gamma,
                  'single block',beta,'at least',guaranteed,'real pair',pair)
    for group, distribution in counts.items():
        print('index group',group,'total',sum(distribution.values()),'minimum mass',
              smallest[group],'count distribution',sorted(distribution.items()))
    print('faithful singleton weights',faithful)
    print('improved split costs',len(savings),'largest savings',sorted(savings,reverse=True)[:5])
    print('full-zero exponents by index',
          {r:sum(count for (j,_),count in full_counts.items() if j==r) for r in (1,2,3)},
          'minimum mass',minimum_full,'minimum prime count',min(n for _,n in full_counts),
          'triples',triple_results)
    assert sum(full_counts.values()) == 497 and min(n for _,n in full_counts) >= 2
    assert len(savings) == 390 and faithful == 219


if __name__ == '__main__':
    main()

"""Check the variable-degree parity argument and the odd-character relation on completed rows."""

from itertools import product
from math import comb, gcd

from flint import nmod_mat, nmod_poly
from sympy import isprime, primitive_root

from verify_split_norm_moments import annihilator, moments, start_certificate
from verify_real_norm_conjugate_sieve import spectrum
from verify_fermat_real_ratio_prime_rank import certify


def characteristic(p, generator, odd):
    poly = nmod_poly([1],p)
    for w in odd:
        poly *= nmod_poly([-pow(generator,w,p),1],p)
    return [int(c) for c in poly]


def relation_rank(p,odd,phases):
    gen = int(primitive_root(p))
    coeff = characteristic(p,gen,odd)
    weights = list(range(2,p-1,2))
    bs = [pow(gen,i,p) for i in range(len(coeff))]
    diagonals = [sum(c*a*pow(b,j,p) for c,a,b in zip(coeff,phases,bs))%p for j in weights]
    assert phases[0] and diagonals.count(0)<=len(odd)
    matrix = []
    for j in weights:
        row = []
        for s in weights:
            entry = 0 if s<j else comb(s,j-1)*sum(c*pow(b,s,p)*pow(-a,s-j+1,p)
                                for c,b,a in zip(coeff,bs,phases))
            row.append(entry%p)
        assert row[weights.index(j)] == -j*diagonals[weights.index(j)]%p
        for w in odd:
            row.append(sum(c*pow(b,w,p)*pow(a,p-1-j,p) for c,b,a in zip(coeff,bs,phases))%p)
        matrix.append(row)
    dim = len(weights)+len(odd)-nmod_mat(matrix,p).rank()
    assert dim<=len(odd)+diagonals.count(0)
    return diagonals.count(0),dim


def row_coeffs(p,poly,b,a,defect):
    n = p-1
    values = []
    for i in range(1,p):
        values.append((sum(v*(pow(b*(i-a),s,p)-pow(b*i,s,p)) for s,v in poly.items())
                       +defect*int(i==a))%p)
    return [0]+[-sum(v*pow(i,n-j,p) for i,v in enumerate(values,1))%p for j in range(1,n)]


def check_profile(p,h,k,l,poly,t,defect_weight=None):
    gen = pow(int(primitive_root(p)),(p-1)//h,p)
    start = row_coeffs(p,poly,1,1,int(defect_weight is not None))
    for i in range(h):
        u = pow(gen,i,p)
        defect = 0 if defect_weight is None else pow(u,defect_weight,p)
        row = row_coeffs(p,poly,u,pow(u,t,p),defect)
        assert all(row[j]==start[j]*pow(u,k if j%2==0 else l,p)%p for j in range(1,p-1))


def check_subgroup_profiles():
    p = 13
    n,g = p-1,(p-1)//2
    gen = int(primitive_root(p))
    tested = possible = 0
    for top in (4,6,8,10):
        for mask in range(1<<(top//2-1)):
            degrees = [j for j in range(2,top,2) if mask & (1<<(j//2-1))]+[top]
            M = [sum(pow(x,s,p) for s in degrees)%p for x in range(p)]
            rows = {}
            for b in range(1,p):
                choices = set()
                for a in range(1,p):
                    base = [(M[b*(i-a)%p]-M[b*i%p])%p for i in range(p)]
                    for defect in range(p):
                        F = base.copy()
                        F[a] = (F[a]+defect)%p
                        even = tuple((F[i]+F[-i]-F[1]-F[-1])%p for i in range(2,g+1))
                        odd = tuple((F[i]-F[-i])%p for i in range(1,g+1))
                        choices.add((even,odd))
                rows[b] = choices
            zero = ((0,)*(g-1),(0,)*g)
            assert all(zero not in choices for choices in rows.values())
            for h in (3,4,6,12):
                H = [pow(gen,i*(n//h),p) for i in range(1,h)]
                for k,l in product({j%h for j in range(2,n,2)}, {j%h for j in range(1,n,2)}):
                    survivors = rows[1]
                    for u in H:
                        ev,od = pow(u,k,p),pow(u,l,p)
                        survivors = {(x,y) for x,y in survivors if
                                     (tuple(ev*v%p for v in x),tuple(od*v%p for v in y)) in rows[u]}
                        if not survivors:
                            break
                    tested += 1
                    if survivors:
                        possible += 1
                        single = 2*(k-l)%h==0 and all((s-k)%h==0 for s in degrees)
                        assert single or (top==4 and k%h==2%h),(degrees,h,k,l)
    print('independent subgroup systems',tested,'containing nonhigh rows',possible,flush=True)


def tables(p,ell,weights):
    assert isprime(ell) and (ell-1)%p==0 and weights==spectrum(p)
    gen = int(primitive_root(p))
    xi,ms = moments(p,ell,weights)
    e = (ell-1)//p
    log = {pow(xi,i,ell):i for i in range(p)}
    M = [0]+[(log[pow(1-pow(xi,i,ell),e,ell)]-i*e*pow(2,-1,p))%p for i in range(1,p)]
    assert all(M[-i]==M[i] for i in range(1,p))
    odd = [(1-k)%(p-1) for k in weights]
    coeff = characteristic(p,gen,odd)
    factors = [(pow(gen,j,p),c) for j,c in enumerate(coeff) if c]
    return xi,ms,M,factors


def check_retention(p,M,factors):
    # If any branch is nonhigh, translate the conjugations so it is the first one.
    # At most one unsigned label per factor is unusable, so one entire block remains valid.
    s = len(factors)
    g = (p-1)//2
    block_size = 6
    assert (s+1)*block_size<=g
    counts = []
    for block in range(s+1):
        labels = list(range(1+block*block_size,1+(block+1)*block_size))
        groups = []
        for pos,(b,c) in enumerate(factors):
            group = []
            for a in range(1 if pos==0 else 0,g+1 if pos==0 else p):
                if a in labels or p-a in labels:
                    continue
                group.append(tuple(c*(M[b*(i-a)%p]-M[b*(i+a)%p])%p for i in labels))
            groups.append(group)
        cut = s//2
        def vectors(part):
            for rows in product(*part):
                yield tuple(sum(column)%p for column in zip(*rows))
        left = set(vectors(groups[:cut]))
        hits = sum(tuple(-x%p for x in v) in left for v in vectors(groups[cut:]))
        counts.append(hits)
    assert not any(counts),(p,counts)
    return counts


def arithmetic(p,ell,check_start=True):
    weights = spectrum(p)
    xi,ms,M,factors = tables(p,ell,weights)
    assert all(ms[k] for k in weights)
    hits = check_retention(p,M,factors)
    degrees = []
    if check_start:
        _,relation = annihilator(p,weights)
        degrees = start_certificate(p,ell,xi,relation)
        assert degrees[-1]==0
    highest = next((j,v) for j in range(p-3,1,-2)
                   if (v:=-sum(pow(i,p-1-j,p)*M[i] for i in range(1,p))%p))
    quotient=(pow(2,p-1,p*p)-1)//p
    assert quotient
    print('arithmetic',p,ell,xi,weights,[ms[k] for k in weights],
          'top moments',[ms[p-3],ms[p-5]],'odd recurrence',factors,
          'block hits',hits,'start degrees',degrees,'highest',highest,'Fermat quotient',quotient,flush=True)


def check_first_step_bounds():
    p, k = 59, 44
    assert spectrum(p) == [k]
    g = (p-1)//2
    unsigned = lambda a: min(a % p, -a % p)
    phases = [unsigned(pow(b, -(k+1), p)) for b in range(1, g+1)]
    assert len(set(phases)) == g and gcd(p-1, k) == 2
    assert certify(p, 2) == 1
    print('first-step rank', p, 'coset size', g, 'zero-reading primes at least', g-1)

    p, k = 8191, 7680
    assert spectrum(p) == [k]
    n = p-1
    order = gcd(n, k)
    kernel_generator = pow(int(primitive_root(p)), n//order, p)
    orbit = [pow(kernel_generator, i, p) for i in range(order)]
    assert len(set(orbit)) == order == 30
    assert sum(pow(b, -k, p) for b in orbit) % p == order
    cutoff = (p-10)//6
    count = sum(m != k for q in range(1, cutoff+1) for m in (6*q,6*q+2))
    size_bound = 1 + max(p*(p-2), ((p-2)**3+107)//108)
    assert (count, size_bound) == (2725, 5084741254)
    print('kernel first step', p, 'real order', order//2, 'zero-reading primes at least',
          count, 'degree-one size at least', size_bound)


if __name__=='__main__':
    check_profile(37,6,2,5,{8:1,14:3},3,2)
    check_profile(37,36,2,3,{2:-2,4:1},-1)
    check_profile(37,36,32,5,{2:1},3)
    check_subgroup_profiles()
    p=23
    pairs = [relation_rank(p,[3,7],(1,a,b)) for a,b in product(range(p),repeat=2)]
    print('formal rank checks',len(pairs),'maximum pivot losses',max(z for z,_ in pairs),
          'maximum joint nullity',max(d for _,d in pairs),flush=True)
    arithmetic(157,1220833)
    arithmetic(491,5305747)
    check_first_step_bounds()

"""Exact reflection-centre, character-support and integer prime-mass checks."""

import json
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from math import comb, gcd
from pathlib import Path
from fractions import Fraction

from flint import fmpz_mat, nmod_mat, nmod_poly
from sympy import factorint, isprime, primitive_root
from sympy.ntheory.modular import crt

from verify_fermat_root_differences_and_split_support import (
    collision_degree, higher_order_bound, irregular_weights,
)
from verify_split_norm_moments import annihilator, start_certificate


@lru_cache(None)
def pivot_minors(rank):
    # Minimal-prefix pivot gaps: h_1=0 and h_j <= 2j-3 (j>=2).
    gaps = [(0,)]
    values = []
    for size in range(1,rank+1):
        for h in gaps:
            matrix = [[comb(2*j-1,i) for i in h] for j in range(1,size+1)]
            det = int(fmpz_mat(matrix).det())
            assert det > 0
            values.append(det)
        if size < rank:
            gaps = [h+(i,) for h in gaps for i in range(h[-1]+1,2*size)]
    return tuple(values)


def check_centres(p, degree, centres):
    # All the rows in this space are constructed before testing at *every* centre.
    T = nmod_poly([0,1],p)
    rows = []
    for i,c in enumerate(centres):
        x = T-c
        f = x**degree+(i+2)*x**(degree-2)+(i*i+1)*x**3
        rows.append(f-f[0])
    found = set()
    for tail in product(range(p),repeat=len(rows)-1):
        # All rows are monic of degree 'degree'. Normalize that leading coefficient to 1.
        coeff = (1-sum(tail),)+tail
        f = sum((v*h for v,h in zip(coeff,rows)),nmod_poly([],p))
        c = -int(f[degree-1])*pow(degree,-1,p) % p
        if all((int(f((c+i)%p))+int(f((c-i)%p))-2*int(f(c)))%p==0
               for i in range(1,(p+1)//2)):
            found.add(c)
    by_derivatives = set()
    for c in range(p):
        a = [[sum(int(f[v])*comb(v,d)*pow(c,v-d,p) for v in range(d,degree+1)) % p
              for f in rows] for d in range(2,degree,2)]
        if nmod_mat(a+[[1]*len(rows)],p).rank() > nmod_mat(a,p).rank():
            by_derivatives.add(c)
    assert set(centres) <= found == by_derivatives
    assert len(found) <= len(rows)*(len(rows)+1)//2
    print('reflection centres',p,degree,centres,sorted(found))


def moments(p,ell):
    g = (p-1)//2
    e = (ell-1)//p
    xi = pow(int(primitive_root(ell)),e,ell)
    root = 1
    logs = {}
    for i in range(p):
        logs[root] = i
        root = root*xi % ell
    assert len(logs)==p and root==1
    values = [0]*p
    for root,i in logs.items():
        if i:
            values[i] = (logs[pow(1-root,e,ell)]-e*i*pow(2,-1,p)) % p
    assert all(values[i]==values[-i] for i in range(1,g+1))
    # Evaluate the even multiplicative Fourier transform by one chirp convolution.
    gen = int(primitive_root(p))
    powers = [1]
    for _ in range(1,p-1):
        powers.append(powers[-1]*gen % p)
    chirp = [powers[i*i%(p-1)] for i in range(g)]
    left = [values[powers[j]]*chirp[j] % p for j in reversed(range(g))]
    right = [powers[-i*i%(p-1)] for i in range(2*g-1)]
    conv = nmod_poly(left,p)*nmod_poly(right,p)
    inv = pow(g,-1,p)
    ms = [int(conv[g-1+i])*chirp[i]*inv % p for i in range(g)]
    for i in {1,g//3,g-1}:
        direct = -sum(values[j]*pow(j,-2*i,p) for j in range(1,p)) % p
        assert direct == ms[i]
    return xi,ms


def fast_cover(p,spectrum):
    g = (p-1)//2
    ds = []
    for q in factorint(g):
        if q == 2:
            continue
        opts = []
        b = collision_degree(g//q,sum(w%q==0 for w in spectrum),p,100)
        if b:
            opts.append(q*b)
        b = collision_degree(q,len({1}|{w%q for w in spectrum if w%q}),p,100)
        if b:
            opts.append(b)
        # Each chosen local bound needs only the inequality at its tested degree.
        conditions = g//q+sum((w-1)%q!=0 for w in spectrum)
        lim = min(min(opts,default=100),100)
        if conditions <= lim:
            b = collision_degree(g,conditions,p,lim)
            if b:
                opts.append(b)
        ds.append(min(opts))
    return sum(ds) if ds else collision_degree(g,len(spectrum),p,100)


def costs(p,r):
    if r == 0:
        return Fraction(1)
    if r == 1:
        return Fraction(3)
    assert all(v%p for v in pivot_minors(r))
    m = 1+r*r
    g = (p-1)//2
    b = collision_degree(g,r*r,p,100)
    assert b is not None
    # Split primes into those handled by the pair product and the low smooth rows.
    best = None
    for length in range(m+1,min(2*m,g)+1):
        low_pairs = Fraction(length*(length-r),2*r*r)
        theta = min(Fraction(length-m),low_pairs)
        nu = sum((i+j)//gcd(i,j) for j in range(2,length+1) for i in range(1,j))
        bound = Fraction(nu)/theta+2*b
        best = bound if best is None else min(best,bound)
    assert best is not None
    return best


def arithmetic(p,weights):
    assert irregular_weights(p)==set(weights)
    for e in range(2,300,2):
        ell=e*p+1
        if isprime(ell):
            xi,ms=moments(p,ell)
            if all(ms[w//2] for w in weights):
                break
    else:
        raise AssertionError(p)
    active = sum(m!=0 for m in ms[1:])
    rank = len(weights)*2
    clean = all(v%p for v in pivot_minors(rank))
    _, relation = annihilator(p,weights)
    degrees = start_certificate(p,ell,xi,relation)
    quotient = (pow(2,p-1,p*p)-1)//p
    assert degrees[-1] == 0 and clean and active > rank**4 and quotient
    print('integer start',p,weights,'ell',ell,'xi',xi,'units',[ms[w//2] for w in weights],
          'moments',active,'top',ms[-1],'start degrees',degrees,'rank',rank,
          'small-minor test',clean,'Fermat quotient',quotient,flush=True)


def check_completion():
    p = 17
    x = nmod_poly([0,1],p)
    n = p-1
    for top in (2,6,14):
        for a in (0,1,4,15):
            for defect in (0,3):
                t = 5
                y = t*(x-a)
                smooth = y**top-(t*x)**top
                f = smooth+defect*(x**n-(x-a)**n)
                samples = [(int(smooth(i))+defect*int(i==a))%p for i in range(1,p)]
                # The row has an arbitrary constant on nonzero labels.
                correction = (samples[0]-int(f(1)))%p
                assert all((v-int(f(i))-correction)%p==0 for i,v in enumerate(samples,1))
                assert (-sum(samples)-int(f(0))-correction)%p==0
                assert all((int(f(i))+int(f((a-i)%p)))%p==0 for i in range(p))
                assert f.degree() == (-1 if a==0 else (p-2 if defect else top-1))
    # At this prime a positive characteristic-zero minor vanishes.
    found = False
    for h in ((0,1,i,j) for i in (2,3) for j in range(i+1,6)):
        square = [[comb(b,i) for i in h] for b in (1,3,5,7)]
        if int(fmpz_mat(square).det())%17 == 0:
            assert nmod_mat(square,p).rank()<4
            assert nmod_mat(square+[[comb(9,i) for i in h]],p).rank()==4
            print('singular Pascal minor repaired',p,h)
            found = True
    assert found
    h = (0,1,3,5,7,9)
    p = 691
    rows = [[comb(b,i) for i in h] for b in range(1,14,2)]
    assert int(fmpz_mat(rows[:-1]).det()) == 353792
    assert nmod_mat(rows[:-1],p).rank()==5 and nmod_mat(rows,p).rank()==6


def check_local_construction():
    # Section 6 works for every odd prime. At p=5 the full unit condition
    # can already be checked on small splitting primes.
    p = 5
    primes = [q for q in range(11,1000,5)
              if isprime(q) and not any(moments(p,q)[1][1:])][:3]
    assert len(primes) == 3
    u = 1
    for q in primes:
        u *= q**4
    s = p**14*u**p
    moduli = [25,*primes,2,3,7,11]
    offset,period = map(int,crt(moduli,[1,1,1,1,0,0,0,0]))
    a = offset+((s//2-offset)//period)*period
    b = s-a
    assert gcd(a,b)==1 and 3*a>s and 3*b>s
    numerator = a**p+b**p
    cofactor,rem = divmod(numerator,p*s)
    assert rem == 0 and cofactor%25==1
    prime_powers = [q**3 for q in [p,*primes,2,3,7,11]]
    roots = []
    for q in [p,*primes,2,3,7,11]:
        start = 1 if q in [p,*primes] else (s//(p**3*u))%q
        if q==p:
            roots.append(next(x for x in range(1,q**3,q)
                              if pow(x,p,q**3)==cofactor%q**3))
            continue
        value = start
        modulus = q
        for _ in range(2):
            correction = ((cofactor-value**p)//modulus)*pow(p*value**(p-1),-1,q)
            value += modulus*(correction%q)
            modulus *= q
        assert pow(value,p,q**3)==cofactor%q**3
        roots.append(value)
    joint,modulus = map(int,crt(prime_powers,roots))
    assert (numerator+(-p**3*u*joint)**p)%modulus==0
    print('simultaneous local construction',p,primes,'places tested',len(roots))


def main():
    check_completion()
    check_local_construction()
    for p,d,c in ((13,11,(0,1,4)),(17,13,(2,5,7)),(19,17,(0,1,3,8))):
        check_centres(p,d,c)
    for r in range(1,7):
        minors=pivot_minors(r)
        print('Pascal test',r,len(minors),max(minors))
    table = json.loads(Path(__file__).with_name('second_case_depth_sparse_checks.json').read_text())
    spectra = defaultdict(list)
    for p,k,_ in table['residues_mod_p_squared']:
        spectra[p].append(k)
    by_size = Counter(map(len,spectra.values()))
    assert by_size=={1:12462,2:3143,3:510,4:74,5:5}
    minima = {}
    for p,weights in spectra.items():
        if p<10000:
            continue  # Previously checked on every one of the first 497 irregular exponents.
        r = len(weights)
        d = fast_cover(p,weights)
        cost = costs(p,r-1)
        gamma = 1-(d+cost)/p
        # A single degree-32 relation with k matching embeddings gives
        # ell**v_ell(u) < u**(32*g/(p*k)); use the first-order bound.
        g = (p-1)//2
        signatures = comb(g+31,32)
        k = 0
        while signatures > p**(r+k+1):
            k += 1
        assert k and gamma > Fraction(32*g,p*k)
        assert gamma > Fraction(57,67)
        if r not in minima or gamma < minima[r][0]:
            minima[r]=(gamma,p,d,cost)
        if p in (12613,78233):
            beta = higher_order_bound(p,set(weights))[0]
            print('full-zero mass',p,d,cost,gamma,'individual',beta,
                  'number at least',int(gamma//beta)+1,flush=True)
    print('minimum certified exponents above 10000',minima,flush=True)
    for p in (12613,78233):
        arithmetic(p,spectra[p])


if __name__=='__main__':
    main()

"""Exact gcd and cubic-fibre checks for the first-case reciprocal half sums."""

from collections import Counter
from math import lcm
from flint import nmod_poly, fmpz_mod_poly_ctx
from sympy import primerange, sqrt_mod


def root_polynomial(p):
    h=(p-1)//2
    coeff=[0]+[pow(i,-1,p) for i in range(1,h+1)]
    x=nmod_poly([0,1],p)
    common=nmod_poly(coeff,p).gcd(nmod_poly(coeff[::-1],p))
    if common.degree()>0:
        common=common.gcd(x.pow_mod(p,common)-x)
    return common*pow(int(common.leading_coefficient()),-1,p)


def read_fibres(poly,p):
    roots={int(r) for r,_ in poly.roots() if r!=p-1}
    fibres={}
    for r in roots:
        s=(r**3+3*r+1)*pow(r,-2,p)%p
        fibres.setdefault(s,set()).add(r)
    ordinary={s for s,R in fibres.items() if len(R)==3 and (4*s-15)%p}
    diagonal={2, -pow(4,-1,p)%p}<=roots
    return ordinary,diagonal


def check_salems(p):
    if pow(5,(p-1)//2,p)!=1:
        return
    mod=fmpz_mod_poly_ctx(p*p)
    x=mod.gen()
    salem=x**4-2*x**3-2*x*x-2*x+1
    w=pow(5,(p+1)//4,p) if p%4==3 else int(sqrt_mod(5,p))
    w=(w-p*((w*w-5)//p)*pow(2*w,-1,p))%(p*p)
    assert w*w%(p*p)==5
    traces=[1+w,1-w]
    eps=[1 if pow((2+v)%p,(p-1)//2,p)==1 else -1 for v in (w,-w)]
    factors=[x*x-c*x+1 for c in traces]
    assert factors[0]*factors[1]==salem
    L=lcm(p-eps[0],p-eps[1])
    total=x.pow_mod(L,salem)-1
    assert all(int(t)%p==0 for t in total.coeffs())
    pieces=[x.pow_mod(p-e,f)-1 for e,f in zip(eps,factors)]
    assert (not total)==all(not piece for piece in pieces)
    for f in factors:
        assert total%f == x.pow_mod(L,f)-1
    return [int(t)//p for t in total.coeffs()]


if __name__=='__main__':
    hist=Counter()
    examples={}
    maxima=[]
    possible=[]
    for prime in primerange(7,15000):
        p=int(prime)
        poly=root_polynomial(p)
        x=nmod_poly([0,1],p)
        remaining=poly//poly.gcd(x*x-1)
        hist[remaining.degree()]+=1
        if remaining.degree()>=4:
            maxima.append((p,str(remaining)))
        if p in {59,103,1093,3511}:
            examples[p]=str(poly)
        if remaining.degree()>=4:
            ordinary,diagonal=read_fibres(poly,p)
            if ordinary or diagonal:
                possible.append((p,sorted(ordinary),diagonal))
        if p<300:
            check_salems(p)
    print('Degrees after removing +/-1:',dict(sorted(hist.items())))
    print('Examples:',examples)
    print('At least two reciprocal pairs:',maxima)
    print('Surviving fibres:',possible)
    assert not possible
    for prime in (16843,2124679):
        full=root_polynomial(prime)
        assert full.degree()==0
        print('Wolstenholme exponent, full rational gcd:',prime,full)
    prime=(1<<89)-1
    u=4
    for _ in range(87):
        u=(u*u-2)%prime
    assert u==0
    # In the Mersenne example the discriminant 5 splits. Extract its square
    # root by the (p+1)/4 power to avoid factoring p-1 in sqrt_mod.
    residue=check_salems(prime)
    assert residue and any(residue)
    print('Golden quartic quotient coefficients at 2^89-1:',residue)

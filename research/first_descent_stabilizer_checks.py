"""Exact ordinary-number-field and abstract-label checks; no Fermat source."""
from pathlib import Path
from math import gcd
import hashlib
import json
from stabilizer_subfield_checks import Cyclotomic

ROOT=Path(__file__).resolve().parent


def norm_real(C,v):
    out=C.one
    for j in range(1,(C.p+1)//2):
        out=C.mul(out,C.sigma(v,j))
    assert not any(out[1:])
    return out[0]


def label(x,p):
    x%=p
    return min(x,p-x)


cases=[]
norm_checks=fixed_checks=inverse_checks=0
for p in (7,13,17,37):
    C=Cyclotomic(p)
    h=(p-1)//2
    z=C.reduce([0,1])
    kappa=C.sub(C.scale(C.one,2),C.add(z,C.sigma(z,p-1)))
    U=C.sub(C.scale(C.one,5),kappa)
    values={j:C.sigma(U,j) for j in range(1,h+1)}
    N=norm_real(C,U)
    assert N>1 and gcd(N,p)==1
    for i in range(1,h+1):
        for j in range(i+1,h+1):
            n=norm_real(C,C.sub(values[i],values[j]))
            assert abs(n)==p
            norm_checks+=1
    swaps=[]
    for a in range(2,h+1):
        for b in range(1,h+1):
            ab=label(a*b,p)
            same=C.mul(values[b],values[a])==C.mul(U,values[ab])
            inverse=C.mul(values[b],U)==C.mul(values[a],values[ab])
            assert same==(b==1)
            assert inverse==(label(a*a,p)==1 and b==a)
            fixed_checks+=1
            inverse_checks+=1
            if inverse:
                swaps.append(dict(collision_label=a,galois_label=b,common_scalar=-1))
    cases.append(dict(p=p,field_degree=h,ordinary_U=U,norm_U=N,
                      pairwise_conjugate_coprimality_proved_by_norms=True,
                      swap_pairs=swaps,
                      scope='Ordinary U=5-kappa; no Fermat factor p-th root is claimed'))

label_checks=0
for n in range(2,26):
    for a in range(1,n):
        for b in range(n):
            same=sorted([b,a])==sorted([0,(a+b)%n])
            inverse=sorted([b,0])==sorted([a,(a+b)%n])
            assert same==(b==0)
            assert inverse==(b==a and 2*a%n==0)
            label_checks+=1

names=['FIRST_DESCENT_PROJECTIVE_STABILIZER.md','first_descent_stabilizer_checks.py',
       'REAL_REFLECTION_PRINCIPALIZATION.md','SECOND_CASE_PAIR_COLLISION.md',
       'STABILIZER_SUBFIELD_NORMAL_FORM.md','GALOIS_STATE_AND_RATIONALITY.md',
       'SIGN_SWAP_INVOLUTION_DESCENT.md']
report=dict(scope='Exact checks of general ideal-label argument; examples are not Fermat states',
            cases=cases,conjugate_difference_norm_checks=norm_checks,
            fixed_ratio_checks=fixed_checks,inverse_ratio_checks=inverse_checks,
            cyclic_multiset_checks=label_checks,
            alternative_odd_order_descent_constructed=False,
            sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'first_descent_stabilizer_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(conjugate_difference_norm_checks=norm_checks,
                      fixed_ratio_checks=fixed_checks,inverse_ratio_checks=inverse_checks,
                      cyclic_multiset_checks=label_checks,
                      alternative_odd_order_descent_constructed=False)))

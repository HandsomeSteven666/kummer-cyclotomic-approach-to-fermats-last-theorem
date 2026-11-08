"""Polynomial witnesses for the low-weight three-character path criterion."""
from pathlib import Path
from itertools import combinations
from math import comb,isqrt
import hashlib
import json
import sympy as sp

ROOT=Path(__file__).resolve().parent

def prime(n):
    return n>1 and all(n%d for d in range(2,isqrt(n)+1))

def primitive(p):
    divisors=[d for d in range(2,p) if (p-1)%d==0 and prime(d)]
    return next(g for g in range(2,p) if all(pow(g,(p-1)//d,p)!=1 for d in divisors))

def det3(M,p):
    a,b,c=M[0];d,e,f=M[1];g,h,i=M[2]
    return (a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g))%p

t=sp.symbols('t')
integer_checks=[]
for r,s in ((2,4),(2,12),(4,6),(6,10),(8,14)):
    F=lambda ell:(t-1)**ell-(t+1)**ell
    R=lambda ell:((t-1)**ell+(t+1)**ell)/2-1-t**ell
    H=sp.Poly(sp.expand(F(r)*R(s)-F(s)*R(r)),t)
    degree=s-1 if r==2 else r+s-3
    leading=-2*s*(s-1) if r==2 else r*s*(r-s)
    assert H.degree()==degree and H.LC()==leading
    integer_checks.append(dict(r=r,s=s,degree=degree,leading_coefficient=leading,
                               polynomial=str(H.as_expr())))

a,b=sp.symbols('a b')
Fr,Fs,Rr,Rs,Ur,Us=sp.symbols('Fr Fs Rr Rs Ur Us')
assert sp.expand(sp.Matrix([[Fr,Fs],[Ur+Rr,Us+Rs]]).det()
                 -(Fr*Rs-Fs*Rr+Us*Fr-Ur*Fs))==0

profiles=[]
for p in (7,11,13,17,37,157):
    g=primitive(p)
    half=pow(2,-1,p)
    weights=list(range(2,p-1,2))
    ts=list(range(2,p-1))
    F={ell:[(pow(x-1,ell,p)-pow(x+1,ell,p))%p for x in ts] for ell in weights}
    R={ell:[((pow(x-1,ell,p)+pow(x+1,ell,p))*half-1-pow(x,ell,p))%p for x in ts] for ell in weights}
    for r,s in combinations(weights,2):
        if r+s>p-1:continue
        values=[(fr*rs-fs*rr)%p for fr,fs,rr,rs in zip(F[r],F[s],R[r],R[s])]
        index=next(i for i,v in enumerate(values) if v)
        witness=ts[index]
        degree=s-1 if r==2 else r+s-3
        leading=(-2*s*(s-1) if r==2 else r*s*(r-s))%p
        assert degree<=p-4 and leading
        scales=[1,g,g*g%p]
        M=[[pow(x,r+s,p),pow(x,r,p),pow(x,s,p)] for x in scales]
        d=det3(M,p)
        assert d
        lambdas=[pow(g,r+s,p),pow(g,r,p),pow(g,s,p)]
        vandermonde=1
        for i in range(3):
            for j in range(i+1,3):
                vandermonde=vandermonde*(lambdas[j]-lambdas[i])%p
        assert d==vandermonde
        profiles.append(dict(p=p,r=r,s=s,degree_bound=degree,leading_coefficient_mod_p=leading,
                             witness_ratio=witness,H_value=values[index],primitive_root=g,
                             scaling_character_matrix=M,scaling_determinant=d))

names=['LOW_WEIGHT_PATH_CUP_SCALING_CRITERION.md','low_weight_path_cup_checks.py',
       'SYMMETRIC_CUP_RELATIONS_REMOVE_PATH_MODE.md','GLOBAL_CUP_CONSTRAINT_FROM_FERMAT_STATE.md',
       'CUP_GRAPH_ELIMINATION_AND_INJECTIVE_BOUNDARY.md','SECOND_CASE_PAIR_COLLISION.md']
report=dict(scope='General written low-weight path theorem; finite polynomial and character witnesses',
            exact_integer_polynomials=integer_checks,determinant_expansion_verified=True,
            finite_scalar_weight_profiles=profiles,profile_count=len(profiles),
            actual_path_cup_hypotheses_verified_for_any_new_prime=False,
            high_weight_sum_case_proved=False,all_exponents_proved=False,
            sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'low_weight_path_cup_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(integer_polynomials=len(integer_checks),finite_weight_pairs=len(profiles),
                      high_weight_case_proved=False,new_actual_prime_case=False,
                      all_exponents_proved=False)))

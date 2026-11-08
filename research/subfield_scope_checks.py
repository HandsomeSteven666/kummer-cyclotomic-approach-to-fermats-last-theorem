"""Real cyclotomic arithmetic for the constraint audit; no Fermat solution."""
from pathlib import Path
from math import comb, gcd
import hashlib
import json
from stabilizer_subfield_checks import Cyclotomic

ROOT=Path(__file__).resolve().parent


def norm_real(C, v):
    out=C.one
    for j in range(1,(C.p+1)//2):
        out=C.mul(out,C.sigma(v,j))
    assert not any(out[1:])
    return out[0]


norm_cases=[]
for p in (7,13,17):
    C=Cyclotomic(p)
    kappa=C.reduce([2,-1]+[0]*(p-3)+[-1])
    assert norm_real(C,kappa)==p
    for x,y in [(1,2),(2,-1),(-3,1)]:
        s=x+y
        Q=C.sub(C.scale(C.one,s*s),C.scale(kappa,x*y))
        value=(x**p+y**p)//s
        assert value*s==x**p+y**p
        assert norm_real(C,Q)==value
        norm_cases.append(dict(p=p,x=x,y=y,norm_Q=value,norm_kappa=p))

p=17
C=Cyclotomic(p)
kappa=C.reduce([2,-1]+[0]*(p-3)+[-1])
ka=C.sigma(kappa,4)
U=C.sub(C.scale(C.one,5),kappa)
V=C.power(U,p)
# Divided difference of (5-X)^p, evaluated integrally at kappa, sigma(kappa).
S=C.zero
for n in range(1,p+1):
    inner=C.zero
    for j in range(n):
        inner=C.add(inner,C.mul(C.power(kappa,n-1-j),C.power(ka,j)))
    S=C.add(S,C.scale(inner,comb(p,n)*5**(p-n)*(-1)**n))
assert C.mul(C.sub(kappa,ka),S)==C.sub(V,C.sigma(V,4))
alpha=C.scale(C.mul(C.mul(kappa,ka),S),-1)
beta=C.add(V,C.mul(ka,S))
assert C.sigma(alpha,4)==alpha and C.sigma(beta,4)==beta
assert C.add(alpha,C.mul(beta,kappa))==C.mul(V,kappa)
minor_witness=next((dict(i=i,j=j,value=alpha[i]*beta[j]-alpha[j]*beta[i])
                    for i in range(p-1) for j in range(i+1,p-1)
                    if alpha[i]*beta[j]!=alpha[j]*beta[i]),None)
assert minor_witness is not None  # QQ-linear independence => alpha/beta is not rational.
assert sum(U)%p==5  # zeta=1 mod the unique p-prime.
norm_U=norm_real(C,U)
assert norm_U>1
assert norm_U==1597 and norm_U%(p*p)!=1
counterexample=dict(p=p,subgroup_generator=4,relative_degree=2,
                    U=U,norm_U=norm_U,alpha=alpha,beta=beta,
                    coefficient_independence_minor=minor_witness,
                    alpha_over_beta_rational=False,
                    scope='Actual totally positive integer; not a Fermat-source U')

degree_cases=[]
for p in (7,13,17,37,103):
    h=(p-1)//2
    for d in range(2,h+1):
        if h%d:
            continue
        f=h//d
        assert gcd(h,f)==f
        assert (gcd(h,f)==1)==(f==1)
        assert gcd(h,p)==1
        degree_cases.append(dict(p=p,stabilizer_order=d,fixed_field_degree=f,
                                 gcd_degree_with_half_conductor=gcd(h,f),
                                 theorem_2_1_degree_hypothesis=(f==1),
                                 relative_two_dimensional_codimension=d-2))

names=['SUBFIELD_CONSTRAINT_SCOPE_AUDIT.md','subfield_scope_checks.py',
       'STABILIZER_SUBFIELD_NORMAL_FORM.md','stabilizer_subfield_checks.json']
report=dict(scope='Exact arithmetic and degree-hypothesis audit; no full FLT proof',
            absolute_norm_cases=norm_cases,quadratic_counterexample=counterexample,
            degree_cases=degree_cases,
            sources=[dict(url='https://arxiv.org/html/2605.20860v2',version='2026-05-31',
                          read_scope='Definition 1.3, Theorems 1.1/1.4/2.1, section 3 opening; not whole proof',
                          body_date='August 24, 2026',imported_as_proof_dependency=False),
                     dict(url='https://arxiv.org/abs/2607.27774',
                          read_scope='Search candidate only; original abs/HTML fetch failed',
                          imported_as_proof_dependency=False)],
            sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'subfield_scope_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(norm_checks=len(norm_cases),
                      quadratic_actual_integer_norm=norm_U,
                      rational_coefficient_ratio_rejected=True,
                      subfield_degree_cases=len(degree_cases),
                      uniform_Fermat_exclusion_proved=False)))

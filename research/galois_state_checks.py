"""Exact checks supporting Galois covariance and rationality loss in historical descent.

The rational-map examples are not Fermat solutions or historical states.
"""
from pathlib import Path
from math import isqrt
from fractions import Fraction
from collections import Counter
import json,hashlib
import sympy as s

T,Y,c,A,B,z,t,Ag,Bg=s.symbols('T Y c A B z t Ag Bg')
R=-(T+2)*(T+c)/(T*T+c-2)
q1=A*A+T*A*B+B*B
q2=A*A+(T*T-2)*A*B+B*B
identities={
    'new_ratio_from_quadratic_forms':-(T+2)*q1/q2-R.subs(c,(A*A+B*B)/(A*B)),
    'quadratic_over_new_ratio':(R+1)*T*T+(c+2)*T+R*(c-2)+2*c,
    'cross_difference':((T+1)*(t*t+c-2)-(t+1)*(T*T+c-2))-(t-T)*(T*t+T+t-(c-2)),
    'covariance_error_if_state_is_frozen':((Ag+z*Bg)/(1-z)-(A+z*B)/(1-z))-((Ag-A)+z*(Bg-B))/(1-z)
}
identities['normalized_factor_pair_difference']=(A+z*B)/(1-z)-(A+t*B)/(1-t)-(A+B)*(z-t)/((1-z)*(1-t))
results={name:str(s.cancel(expr)) for name,expr in identities.items()}
assert all(value=='0' for value in results.values())


def real_cyclotomic(p):
    prev=s.Integer(2);curr=T;total=1+curr
    for k in range(2,(p-1)//2+1):
        nxt=s.expand(T*curr-prev)
        prev,curr=curr,nxt;total+=curr
    return s.Poly(s.expand(total),T)


examples=[]
for p in [5,7,13,17]:
    assert all(p%d for d in range(2,isqrt(p)+1))
    psi=real_cyclotomic(p)
    for x,y in [(1,1),(1,2),(1,-2)]:
        C=s.Rational(x*x+y*y,x*y)
        equation=Y*(T*T+C-2)+(T+2)*(T+C)
        raw=s.Poly(s.resultant(psi.as_expr(),equation,T),Y)
        primitive=raw.clear_denoms()[1].primitive()[1]
        assert primitive.degree()==(p-1)//2 and primitive.is_irreducible
        assert primitive.TC()==primitive.LC()
        examples.append({'p':p,'x':x,'y':y,'c':str(C),'degree':primitive.degree(),
                         'minimal_polynomial_of_R':str(primitive.as_expr()),
                         'absolute_norm_R':(-1)**primitive.degree()})

relative=[]
for p in [5,7,13,17]:
    psi=real_cyclotomic(p).as_expr()
    def mod_rat(expr):
        num,den=s.cancel(expr).as_numer_denom()
        num=s.rem(num,psi,T);den=s.rem(den,psi,T)
        return s.rem(num*s.invert(den,psi,T),psi,T)
    base=mod_rat(R.subs(c,s.Rational(5,2)))
    power2=2%p;d=1
    while power2 not in [1,p-1]:power2=2*power2%p;d+=1
    value=s.Integer(1);current=base
    for _ in range(d):
        value=mod_rat(value*current)
        current=mod_rat(current.subs(T,T*T-2))
    assert mod_rat(current-base)==0 and value==(-1)**d
    relative.append({'p':p,'x':1,'y':2,'order_sigma2_on_real_field':d,
                     'relative_norm_R':int(value)})

support=[]
for p in [5,13,17,29,37]:
    u=next(a for a in range(1,p) if a*a%p==p-1)
    exps=[0,1,-1,u,-u,u+1,u-1,1-u,-1-u]
    counts=Counter(a%p for a in exps)
    nonconstant=[counts[a] for a in range(1,p)]
    rational=(len(set(nonconstant))==1)
    assert rational==(p==5)
    support.append({'p':p,'u':u,'coefficients':[counts[a] for a in range(p)],
                    'norm_T_plus_one_is_rational':rational})

assert (1+2+4)%7==0 and all(v%7 for v in [1,2,4])
root=Path(__file__).resolve().parent
report={'scope':'Exact symbolic identities, small rational-map examples, and support checks; not Fermat solutions or all-prime computational proof.',
        'identities':results,'rational_map_examples':examples,'order_two_norm_support':support,
        'relative_norm_examples':relative,
        'abstract_average_example':{'field':7,'group_order':3,'orbit':[1,2,4],'sum_mod_7':0,'scope':'Abstract representation example; not a claim about the actual obstruction space at p=7.'},
        'sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
(root/'galois_state_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(f'{len(results)} symbolic identities and {len(examples)} full-degree rational-map examples verified.')

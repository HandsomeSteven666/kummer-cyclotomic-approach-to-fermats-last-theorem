from pathlib import Path
from fractions import Fraction
from math import comb
import json,hashlib

ROOT=Path(__file__).resolve().parent
B=[Fraction(1)]
for n in range(1,311):
    B.append(-sum(Fraction(comb(n+1,j))*B[j] for j in range(n))/Fraction(n+1))

def qvalue(p,n):
    # For high n the Euler factor already vanishes at the requested precision.
    mod=p*p
    x=B[n]/n
    assert x.denominator%p
    return (1-pow(p,n-1,mod))*x.numerator*pow(x.denominator,-1,mod)%mod

affine=[]
for p in (5,7,11):
    for k in range(2,p-1,2):
        q0,q1=qvalue(p,k),qvalue(p,k+p-1)
        for j in range(p):
            value=qvalue(p,k+j*(p-1))
            assert value==(q0+j*(q1-q0))%(p*p)
            affine.append([p,k,j,value])

old=json.loads((ROOT/'one_log_character_depth_checks.json').read_text())
cases=[];profiles=[]
for p in (37,103,157):
    t=next(x for x in old['cases'] if x['p']==p)['scalars_mod_p2']
    results=[]
    for kstr,tk in t.items():
        k=int(kstr);mod=p*p;q0,q1=qvalue(p,k),qvalue(p,k+p-1)
        predicted=((1-k)*q0+k*q1)%mod
        assert predicted==tk
        results.append([k,q0,q1,predicted])
        if q0%p==0:
            assert q1%p==0
            A=q0//p;Delta=((q1-q0)%mod)//p
            root=(-A*pow(Delta,-1,p)%p) if Delta else None
            assert (A+k*Delta)%p==tk//p
            profiles.append(dict(p=p,k=k,A=A,Delta=Delta,root_digit=root,
                                 deep_scalar_div_p=tk//p,deep=False))
    cases.append(dict(p=p,characters=results))

v=B[284]/284
assert v.numerator%(37*37)==0 and v.denominator%37
assert profiles[0]['root_digit']==7
synthetic=[]
for A,D in [(3,1),(1,0),(0,0)]:
    p,k=7,4
    roots=[j for j in range(p) if (A+j*D)%p==0]
    synthetic.append(dict(p=p,k=k,A=A,Delta=D,roots=roots,deep=(A+k*D)%p==0,
                          scope='Affine model only; not asserted to be a Bernoulli branch'))
assert synthetic[0]['Delta'] and synthetic[0]['deep']
names=['SECOND_ORDER_LIFT_DIGIT.md','second_order_lift_checks.py',
       'BERNOULLI_DEPTH_BRIDGE.md','ONE_LOG_CHARACTER_DEPTH.md',
       'one_log_character_depth_checks.json']
report=dict(scope='Finite cross-checks of the general affine lifting proof, no uniform root-digit exclusion',
            affine_small_cases=affine,full_character_cases=cases,irregular_profiles=profiles,
            example284=dict(index=284,p=37,p2_divisibility=True),synthetic_models=synthetic,
            sources=[dict(url='https://arxiv.org/pdf/math/0411498',version='2004-11-22',
                          read_scope='Definitions in section 2 and section 5/Remark 5.3 excerpts only'),
                     dict(url='https://www.bernoulli.org/~bk/pdivbn.pdf',version='undated single-page author note',
                          read_scope='One-page statements; historical computation is not a current universal result')],
            sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'second_order_lift_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(affine_checks=len(affine),character_checks=sum(len(x['characters']) for x in cases),
                     irregular_profiles=profiles,actual_deep_example_claimed=False,
                     uniform_exclusion_proved=False)))

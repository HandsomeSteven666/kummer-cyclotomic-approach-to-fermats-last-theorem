from pathlib import Path
from fractions import Fraction
from math import comb
import json,hashlib

ROOT=Path(__file__).resolve().parent

def bernoullis(n):
    B=[Fraction(1)]
    for k in range(1,n+1):
        B.append(-sum(Fraction(comb(k+1,j))*B[j] for j in range(k))/Fraction(k+1))
    return B

def mul(a,b,p,mod):
    c=[0]*p
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[(i+j)%p]=(c[(i+j)%p]+x*y)%mod
    top=c.pop()
    return [(x-top)%mod for x in c]

def power(a,n,p,mod):
    out=[1]+[0]*(p-2)
    while n:
        if n%2:out=mul(out,a,p,mod)
        a=mul(a,a,p,mod);n//=2
    return out

def direct_log(p,g,precision):
    # Used only at precision 3: all omitted terms have lambda-order >=3(p-1).
    assert precision==3
    work=p**4;target=p**3
    a=[0]*p;phase=((1-g)*pow(2,-1,p))%p
    for j in range(g):a[(phase+j)%p]+=1
    top=a.pop();a=[(x-top)%work for x in a]
    theta=power(a,p-1,p,work);theta[0]=(theta[0]-1)%work
    xpower=[1]+[0]*(p-2);out=[0]*(p-1)
    for n in range(1,(3*p-4)//2+1):
        xpower=mul(xpower,theta,p,work)
        if n%p==0:
            assert all(x%p==0 for x in xpower)
            term=[x//p*pow(n//p,-1,target)%target for x in xpower]
        else:term=[x*pow(n,-1,target)%target for x in xpower]
        sign=1 if n%2 else -1
        out=[(x+sign*y)%target for x,y in zip(out,term)]
    return out

finite=[]
for p in (37,103,157):
    previous=json.loads((ROOT/'one_log_character_depth_checks.json').read_text())
    t=next(c for c in previous['cases'] if c['p']==p)['scalars_mod_p2']
    values=[];mod=p*p
    for kstr,tk in t.items():
        k=int(kstr)
        S=sum(pow(a,k*p,p**4) for a in range(p))%p**4
        assert S%(p*p)==0
        correction=p*pow(6,-1,mod)%mod if k==2 else 0
        recovered=(S//(p*p)*pow(k,-1,mod)-correction)%mod
        assert recovered==tk
        values.append([k,S,correction,recovered])
    finite.append(dict(p=p,all_characters=values,deep_indices=[int(k) for k,v in t.items() if v==0]))

small=[];B=bernoullis(196)
for p,g in [(5,2),(7,3)]:
    mod=p**3;x=direct_log(p,g,3)
    result=[]
    for k in range(2,p-1,2):
        scalar=sum(pow(i,k*p*p,mod)*x[i] for i in range(1,p-1))*pow((p-1)*(pow(g,k*p*p,mod)-1),-1,mod)%mod
        v=B[k*p*p]/(k*p*p)
        assert v.denominator%p
        bern=v.numerator*pow(v.denominator,-1,mod)%mod
        assert scalar==bern
        result.append([k,scalar,bern])
    small.append(dict(p=p,g=g,precision=3,direct_log=x,comparisons=result))
names=['BERNOULLI_DEPTH_BRIDGE.md','bernoulli_depth_bridge_checks.py',
       'ONE_LOG_CHARACTER_DEPTH.md','one_log_character_depth_checks.json',
       'MIXED_DEPTH_RESIDUE_CRITERION.md']
report=dict(scope='Finite cross-checks of the written all-precision bridge, not an all-prime depth bound',
            precision2_cases=finite,precision3_small_cases=small,
            source=dict(url='https://arxiv.org/html/2309.15692v2',version='2024-12-19',
                        reading='Selected Mahler/measure, interpolation and value-at-one sections; no main conjecture proof audited'),
            sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'bernoulli_depth_bridge_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(precision2_characters=sum(len(c['all_characters']) for c in finite),
                     precision3_characters=sum(len(c['comparisons']) for c in small),
                     k2_correction_verified=True,all_prime_depth_bound=False)))

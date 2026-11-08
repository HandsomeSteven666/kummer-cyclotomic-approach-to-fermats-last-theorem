from pathlib import Path
from math import comb
from fractions import Fraction
import json,hashlib
from exact_cyclotomic_checks import determinant

ROOT=Path(__file__).resolve().parent
def vp(n,p):
    if not n:return 10**6
    n=abs(n);v=0
    while n%p==0:n//=p;v+=1
    return v

traces=[]
for p in (5,7,11):
    for n in range(1,4*p+1):
        values=[]
        for i in range(p-1):
            t=sum((-1)**j*comb(n,j)*(p-1 if (i+j)%p==0 else -1) for j in range(n+1))
            values.append(t)
        expected=(n+p-2)//(p-1)
        assert min(vp(v,p) for v in values)==expected
        traces.append([p,n,expected])

def shift(a,j,p):
    c=[0]*p
    for i,v in enumerate(a):c[(i+j)%p]+=v
    top=c.pop()
    return [x-top for x in c]

norms=[]
for p in (5,7):
    for x,y in [(1,p-1),(1,2*p-1),(2,p-2)]:
        s=x+y
        F=(x**p+y**p)//s
        assert F%p==0 and s%p==0
        for j in range(1,p):
            # beta_j=-y-(s/p)*sum_{a=1}^{p-1} a*zeta^{ja}.
            coeff=[0]*p;coeff[0]=-y
            for a in range(1,p):coeff[j*a%p]-=(s//p)*a
            top=coeff.pop();coeff=[v-top for v in coeff]
            columns=[shift(coeff,i,p) for i in range(p-1)]
            mat=[list(row) for row in zip(*columns)]
            value=determinant(mat)
            assert value==F//p
            norms.append([p,x,y,j,value])

models=[]
for p in (5,7,11):
    for s in (3,4):
        level=7;Q=1+p**s;root=Fraction(1);coeff=Fraction(1)
        # Uniform tail bound: v_p(binomial(2/p,j)*p^(s*j))
        # >= (s-1)j-v_p(j!), so j>=2*level is beyond precision.
        for j in range(1,2*level):
            coeff=coeff*(Fraction(2,p)-(j-1))/j
            root+=coeff*(p**s)**j
        assert root.denominator%p
        R=root.numerator*pow(root.denominator,-1,p**level)%(p**level)
        assert pow(R,p,p**level)==pow(Q,2,p**level)
        assert vp(pow(R,p-1,p**level)-1,p)==s-1
        models.append(dict(p=p,input_depth=s,output_depth=s-1,
                           input_norm=Q,output_norm_mod_p7=R,
                           scope='Local norm model only; not a historical state'))

# Finite orbit test of the conditional faithful-character conclusion.
orbits=[]
for p in (7,13):
    h=(p-1)//2
    for weights in ([1],[2],[1,2]):
        from math import gcd
        stabilizers=[a for a in range(h) if all((a*w)%h==0 for w in weights)]
        d=h
        for w in weights:d=gcd(d,w)
        assert len(stabilizers)==d
        orbits.append(dict(p=p,weights=weights,stabilizer_size=d))
names=['NORM_DEPTH_TRANSFER.md','norm_depth_transfer_checks.py',
       'HISTORICAL_DESCENT_CONDITIONAL.md','LOCAL_POWER_FILTRATION.md',
       'SECOND_CASE_PAIR_COLLISION.md','GALOIS_STATE_AND_RATIONALITY.md',
       'FURTWANGLER_COFACTOR_CONGRUENCES.md']
report=dict(scope='Exact trace, norm and local model checks for a written necessary condition; no forced-collision theorem',
            trace_ideal_cases=traces,rational_beta_norm_cases=norms,
            local_models=models,synthetic_orbits=orbits,
            sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'norm_depth_transfer_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(trace_cases=len(traces),norm_determinants=len(norms),
                     local_norm_models=len(models),forced_global_collision_proved=False)))

from pathlib import Path
from math import gcd
from fractions import Fraction
import json,hashlib

ROOT=Path(__file__).resolve().parent
cases=[];total=0
for p in (7,11,13,37):
    for k in range(2,p-1,2):
        m=(1-k)%(p-1);d=gcd(m,p-1)
        def mul(x,y):
            return ((x[0]+pow(x[1],m,p)*y[0])%p,x[1]*y[1]%p)
        def power(x,n):
            out=(0,1)
            for _ in range(n):out=mul(out,x)
            return out
        count=0;auto=0
        for b in range(1,p):
            f=next(n for n in range(1,p) if pow(b,n,p)==1)
            geometric=sum(pow(b,m*j,p) for j in range(f))%p
            for u in range(p):
                actual=power((u,b),f)
                assert actual==(u*geometric%p,1)
                predicted=pow(b,m,p)!=1 or u==0
                assert (actual==(0,1))==predicted
                if predicted:count+=1
                if pow(b,m,p)!=1 and actual==(0,1):auto+=1
                total+=1
        density=Fraction(count,p*(p-1))
        assert density==1-Fraction(d,p)
        cases.append(dict(p=p,k=k,m=m,kernel_size=d,elements=count,
                          relative_split_density=[density.numerator,density.denominator],
                          absolute_split_density=[1,p*(p-1)],automatic_elements=auto))

local=json.loads((ROOT/'support_class_invariant_checks.json').read_text())['finite_fields']
positive=[]
for row in local:
    if row['all_circular_trivial']:
        p,N=row['p'],row['N']
        assert N>=p*p+p+1
        positive.append(dict(p=p,ell=N,lower_bound=p*p+p+1))
assert positive
sample=next(row for row in cases if row['p']==37 and row['k']==32)
assert sample['relative_split_density']==[36,37]
names=['RATIONAL_PRIME_SPLITTING_PROFILE.md','rational_splitting_profile_checks.py',
       'SUPPORT_CLASS_INVARIANT.md','support_class_invariant_checks.json',
       'SECOND_CASE_PRIMARY_RADICAL.md','SMALL_RESIDUE_BOUNDARY.md']
report=dict(scope='Finite group identities and existing finite-residue examples; no density-to-FLT implication',
            semidirect_cases=cases,group_elements_checked=total,
            all_circular_split_examples=positive,
            source=dict(url='https://www.jmilne.org/math/CourseNotes/ANT.pdf',version='3.08, 2020-07-19',
                        read_scope='Theorem 8.31 and Corollary 8.32 statements with nearby explanation; not whole theorem proof'),
            sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'rational_splitting_profile_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(group_cases=len(cases),group_elements_checked=total,
                     faithful_p37_relative_density='36/37',
                     global_contradiction_proved=False)))

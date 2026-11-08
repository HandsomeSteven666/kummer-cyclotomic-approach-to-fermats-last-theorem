from pathlib import Path
from math import isqrt
import hashlib,json
import sympy as s

root=Path(__file__).resolve().parent
r,p=s.symbols('r p',nonzero=True)
b0=1/r-1; b1=(p-1)*(r-1/r**2); total=s.cancel(r*r*(b1-(r+1/r+1)*b0))
assert s.expand(total-p*(r**3-1))==0
cases=[]
for prime,N in [(7,43),(13,157),(3,7)]:
    assert all(N%d for d in range(2,isqrt(N)+1))
    z=next(x for x in range(2,N) if pow(x,prime,N)==1)
    roots=[pow(z,j,N) for j in range(1,prime)]; e=(N-1)//prime
    assert e==prime-1
    def possible(a,b):
        return all(pow((a+b*x)%N,e,N)==pow((a*x+b)%N,e,N)
                   for x in roots if (a+b*x)%N and (a*x+b)%N)
    survivors=[a for a in range(N) if possible(a,1)]
    if prime>=7: assert survivors==[1,N-1] and not possible(1,0)
    else: assert survivors==[1,3,5,6]
    cases.append({'p':prime,'N':N,'survivors':survivors,'infinity_survives':possible(1,0),
                  'scope':'p=3 is a negative control, not a covered theorem case' if prime==3 else 'boundary test'})
names=['SMALL_RESIDUE_BOUNDARY.md','residue_boundary_checks.py','SECOND_CASE_SMALL_RESIDUE.md']
report={'scope':'Boundary algebra and finite checks, not global collision or FLT',
        'symbolic_coefficient_identity_verified':True,'cases':cases,
        'sha256':{n:hashlib.sha256((root/n).read_bytes()).hexdigest() for n in names}}
(root/'residue_boundary_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(cases))

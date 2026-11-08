from pathlib import Path
from math import isqrt
import hashlib,json

root=Path(__file__).resolve().parent
cases=[]
for p,N in [(7,29),(11,89),(7,43)]:
    assert all(N%d for d in range(2,isqrt(N)+1))
    z=next(x for x in range(2,N) if pow(x,p,N)==1)
    roots=[pow(z,j,N) for j in range(1,p)]
    assert len(set(roots))==p-1 and N-1 not in roots
    e=(N-1)//p
    def possible(a,b):
        assert (pow(a+b,e,N)-pow(a+b,e,N))%N==0
        assert (pow(a-b,e,N)-pow(b-a,e,N))%N==0
        return all(pow((a+b*x)%N,e,N)==pow((a*x+b)%N,e,N)
                   for x in roots if (a+b*x)%N and (a*x+b)%N)
    survivors=[a for a in range(N) if possible(a,1)]
    assert survivors==[1,N-1] and not possible(1,0)
    cases.append({'p':p,'N':N,'e':e,'old_bound_covers':e<p-3,'new_bound_covers':e<p-1,
                  'surviving_ratios':survivors,'infinity_survives':False})
names=['SMALL_RESIDUE_ENDPOINT_REFINEMENT.md','residue_endpoint_checks.py','SECOND_CASE_SMALL_RESIDUE.md']
report={'scope':'Endpoint identities and selected finite checks, not a theorem at e=p-1 or full FLT',
        'cases':cases,'sha256':{n:hashlib.sha256((root/n).read_bytes()).hexdigest() for n in names}}
(root/'residue_endpoint_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(cases))

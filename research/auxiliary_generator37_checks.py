from pathlib import Path
from math import isqrt
import hashlib,json

root=Path(__file__).resolve().parent
p,q,z=37,149,16
assert all(p%d for d in range(2,isqrt(p)+1))
assert all(q%d for d in range(2,isqrt(q)+1))
eigen=[[m,sum(pow(a,-m,p) for a in range((p+1)//2,p))%p] for m in range(1,p-1,2)]
assert [m for m,v in eigen if v==0]==[5]
assert dict(eigen)[3]==4
exponents=[34,1,26,10,16,10,9,7,12,9,34,26,12,33,33,7,1]
u0=1
for a,v in zip(range(2,19),exponents):
    phase=(1-a)*pow(2,-1,p)%p
    eta=pow(z,phase,q)*sum(pow(z,j,q) for j in range(a))%q
    u0=u0*pow(eta,v,q)%q
u=pow(u0,36,q)
assert (u0,u,pow(u,4,q))==(57,6,104)
assert pow(z,37,q)==1 and z!=1
assert (q-1)//p==4 and 4<=p-1 and pow(2,4,q)==16
names=['SECOND_CASE_AUXILIARY_GENERATORS.md','auxiliary_generator37_checks.py',
       'GLOBAL37_INPUTS.md','UNIT37_GLOBAL_LOCAL_OBSTRUCTION.md',
       'SECOND_CASE_PAIR_COLLISION.md','SMALL_RESIDUE_BOUNDARY.md']
report={'scope':'Finite inputs for the written class-field and descent proof; not machine verification of class field theory or all FLT',
        'all_odd_theta2_eigenvalues':eigen,'u0_mod_149':u0,'u_mod_149':u,
        'nontrivial_artin_symbol':104,'two_symbol':16,'norm':149,
        'generation_justification':'The written proof first bounds the class quotient dimension by one via Kummer duality and real units; a nonzero symbol then proves generation',
        'sha256':{n:hashlib.sha256((root/n).read_bytes()).hexdigest() for n in names}}
(root/'auxiliary_generator37_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps({'only_allowed_odd_character':5,'nonzero_artin_symbol':104,'two_symbol':16,'new_uniform_existence_theorem':False}))

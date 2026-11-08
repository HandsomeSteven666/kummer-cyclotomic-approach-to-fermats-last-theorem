from pathlib import Path
import hashlib,json
import sympy as s

root=Path(__file__).resolve().parent
A,B,Tj,Tk,kap=s.symbols('A B Tj Tk kap',nonzero=True)
kj,kk=2-Tj,2-Tk
Qj,Qk,Q0=A*A+Tj*A*B+B*B,A*A+Tk*A*B+B*B,(A+B)**2
assert s.cancel(Qj/kj-Qk/kk-(1/kj-1/kk)*Q0)==0
z,u,v=s.symbols('z u v',nonzero=True)
assert s.expand((u-v)*(1-1/(u*v))-(u+1/u-v-1/v))==0
# The general identity specialises to the old 1,2 coefficient.
T=s.symbols('T')
coefficient=s.cancel((2-T)*(1/(2-T)-1/(2-(T*T-2))))
assert s.cancel(coefficient-(T+1)/(T+2))==0
names=['SECOND_CASE_PAIR_COLLISION.md','pair_collision_checks.py',
       'HISTORICAL_DESCENT_CONDITIONAL.md','GALOIS_STATE_AND_RATIONALITY.md']
report={'scope':'Three exact identities supporting the written conditional descent; no collision-existence theorem is certified',
        'symbolic_identities_checked':3,'old_pair_specialisation_matches':True,
        'sha256':{n:hashlib.sha256((root/n).read_bytes()).hexdigest() for n in names}}
(root/'pair_collision_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps({'identities_checked':3,'collision_existence_proved':False}))

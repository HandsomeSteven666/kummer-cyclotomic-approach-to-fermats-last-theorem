from pathlib import Path
import hashlib,json

root=Path(__file__).resolve().parent
p,N,zeta=37,149,16
e=(N-1)//p
roots=[pow(zeta,j,N) for j in range(1,p)]
assert len(set(roots))==p-1 and e<p-3
def possible(a,b):
    good=0
    for z in roots:
        x,y=(a+b*z)%N,(a*z+b)%N
        if x and y:
            good+=1
            if pow(x,e,N)!=pow(y,e,N): return False
    assert good>=p-3
    return True
survivors=[a for a in range(N) if possible(a,1)]
assert survivors==[1,N-1] and not possible(1,0)
assert pow(2,e,N)==16
names=['SECOND_CASE_SMALL_RESIDUE.md','small_residue_checks.py',
       'SECOND_CASE_ARTIN_COLLISION.md','GALOIS_STATE_AND_RATIONALITY.md']
report={'scope':'Finite residue condition only, not a class-group generator or complete FLT certificate',
        'p':p,'residue_field_size':N,'exponent':e,'affine_ratios_checked':N,
        'survivors':survivors,'projective_infinity_survives':False,'two_power_symbol':16,
        'sha256':{n:hashlib.sha256((root/n).read_bytes()).hexdigest() for n in names}}
(root/'small_residue_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps({'surviving_ratios':survivors,'infinity_survives':False,'all_149_affine_ratios_checked':True}))

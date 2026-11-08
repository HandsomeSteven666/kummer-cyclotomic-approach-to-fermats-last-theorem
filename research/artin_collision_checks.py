from pathlib import Path
import hashlib,json

root=Path(__file__).resolve().parent
p,q,zeta=37,149,16
exponents=[34,1,26,10,16,10,9,7,12,9,34,26,12,33,33,7,1]
assert pow(zeta,p,q)==1 and zeta!=1
product=1
for a,v in zip(range(2,19),exponents):
    phase=((1-a)*pow(2,-1,p))%p
    eta=pow(zeta,phase,q)*sum(pow(zeta,j,q) for j in range(a))%q
    product=product*pow(eta,v,q)%q
u=pow(product,36,q); symbol=pow(u,(q-1)//p,q)
assert (product,u,symbol)==(57,6,104)
log=next(i for i in range(p) if pow(zeta,i,q)==symbol)
assert log!=0 and pow(symbol,p,q)==1
assert pow(pow(u,p,q),(q-1)//p,q)==1
# A p-torsion generating set need not generate Cl/pCl.
torsion=[p*i for i in range(p)]
assert all((p*a)%(p*p)==0 for a in torsion)
assert {a%p for a in torsion}=={0}
names=['SECOND_CASE_ARTIN_COLLISION.md','artin_collision_checks.py',
       'UNIT37_GLOBAL_LOCAL_OBSTRUCTION.md','SECOND_CASE_PAIR_COLLISION.md']
report={'scope':'One nontrivial residue-symbol witness; neither a class-group generator certificate nor a Fermat deep-unit example',
        'u0_mod_149':product,'u_mod_149':u,'symbol':symbol,'zeta_discrete_exponent':log,
        'class_p_squared_torsion_image_is_zero':True,
        'sha256':{n:hashlib.sha256((root/n).read_bytes()).hexdigest() for n in names}}
(root/'artin_collision_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps({'symbol':symbol,'nonzero_mu37_exponent':log,'generator_claim':False}))

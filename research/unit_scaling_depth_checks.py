from pathlib import Path
from itertools import product
import hashlib,json

ROOT=Path(__file__).resolve().parent
cases=[]
for p,indices in [(37,[2,32]),(103,[2,24])]:
    data=json.loads((ROOT/f'generic_unit_log_{p}.json').read_text())
    scalar_data=json.loads((ROOT/'one_log_character_depth_checks.json').read_text())
    scalars=next(c for c in scalar_data['cases'] if c['p']==p)['scalars_mod_p2']
    mod=p*p;h=(p-1)//2
    for k in indices:
        t=scalars[str(k)]
        G=[-1%mod]+[(pow(pow(i,p,mod),-k,mod)-1)%mod for i in range(1,p-1)]
        b=[p*x%mod for x in G]
        if t%p:
            c=-p*pow(t,-1,mod)%mod
        else:
            assert t and t%p==0
            c=-pow(t//p,-1,p)%p
        f=[c*pow(h,-1,mod)*pow(pow(a,p,mod),-k,mod)%mod for a in range(2,h+1)]
        L=[sum(f[j]*data['logarithms_zeta_basis'][j][i] for j in range(h-1))%mod
           for i in range(p-1)]
        assert all((a+bb)%mod==0 for a,bb in zip(L,b))
        assert all(a%p==0 for a in L)
        trace=(p-1)*b[0]-sum(b[1:])
        assert trace%mod==0
        cases.append(dict(p=p,k=k,target_log_zeta=b,global_unit_exponents_mod_p2=f,
                          restoring_log_zeta=L,
                          restoring_unit_global_pth=(all(a%p==0 for a in f)),
                          scope='Restoration of a norm-zero local unit, not an asserted historical state'))

models=[]
p=5
for depths in [(0,1),(0,2)]:
    M=[[p**depths[0],0],[0,p**depths[1]]];b=(0,p)
    solutions=[]
    for f in product(range(p*p),repeat=2):
        if all((sum(a*x for a,x in zip(row,f))+b[i])%(p*p)==0 for i,row in enumerate(M)):
            solutions.append(f)
    assert bool(solutions)==(depths[1]<=1)
    # Enumerate the permitted unit log image in the local p-power layer.
    image=set()
    for f in product(range(p*p),repeat=2):
        v=tuple(sum(a*x for a,x in zip(row,f))%(p*p) for row in M)
        if all(x%p==0 for x in v):image.add(v)
    whole=p**2;quotient_size=whole//len(image)
    deep=sum(s>=2 for s in depths)
    assert quotient_size==p**deep
    models.append(dict(depths=depths,deep_dimension=deep,trace_zero_quotient_size=quotient_size,
                       restorations=len(solutions),scope='Synthetic lattice; not actual cyclotomic units'))

# The norm component is not removable by any global real unit.
norms=[]
for p in (5,7,37):
    h=(p-1)//2;B=1+p*p
    assert pow(pow(B,h,p**3),p-1,p**3)!=1
    norms.append(dict(p=p,local_unit=B,norm_depth=2,
                      cannot_restore_by_global_units=True,actual_historical_state=False))
names=['UNIT_SCALING_AND_DEPTH_OBSTRUCTION.md','unit_scaling_depth_checks.py',
       'generic_unit_log_37.json','generic_unit_log_103.json',
       'one_log_character_depth_checks.json','NORM_DEPTH_TRANSFER.md',
       'LOCAL_POWER_FILTRATION.md','HISTORICAL_UNIT_CLASS_DYNAMICS.md']
report=dict(scope='Actual unit-log restoration certificates plus clearly marked local/synthetic models; no universal restoration theorem',
            restoration_cases=cases,synthetic_lattices=models,norm_obstructions=norms,
            sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'unit_scaling_depth_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(actual_unit_log_restorations=len(cases),
                     shallow_restorations_not_global_pth=sum(not c['restoring_unit_global_pth'] for c in cases),
                     synthetic_deep_failure_verified=True,all_prime_restoration_proved=False)))

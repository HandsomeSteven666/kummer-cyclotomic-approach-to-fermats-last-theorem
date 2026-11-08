from pathlib import Path
from fractions import Fraction
from math import comb
import json,hashlib

ROOT=Path(__file__).resolve().parent

def bernoullis(n):
    out=[Fraction(1)]
    for k in range(1,n+1):
        out.append(-sum(Fraction(comb(k+1,j))*out[j] for j in range(k))/Fraction(k+1))
    return out

cases=[]
for p in (37,103,157):
    data=json.loads((ROOT/f'generic_unit_log_{p}.json').read_text())
    mod=p*p;h=(p-1)//2;K=list(range(2,p-1,2))
    B=bernoullis(p-3)
    generators=[g for g in range(2,h+1) if len({pow(g,j,p) for j in range(p-1)})==p-1][:3]
    assert len(generators)==3
    outputs=[];reconstructions=0
    for g in generators:
        x=data['logarithms_zeta_basis'][g-2]
        t={k:sum(pow(i,p*k,mod)*x[i] for i in range(1,p-1))
               *pow((p-1)*(pow(g,p*k,mod)-1),-1,mod)%mod for k in K}
        rebuilt=[0]*(p-1)
        for k in K:
            c=t[k]*(pow(g,p*k,mod)-1)%mod
            rebuilt[0]=(rebuilt[0]-c)%mod
            for i in range(1,p-1):
                rebuilt[i]=(rebuilt[i]+c*(pow(pow(i,p,mod),-k,mod)-1))%mod
        assert rebuilt==x
        reconstructions+=1
        assert all(t[k]%p==B[k].numerator*pow(B[k].denominator*k,-1,p)%p for k in K)
        outputs.append(t)
    assert all(t==outputs[0] for t in outputs)
    t=outputs[0]
    shallow=[k for k in K if t[k]%p==0]
    assert not [k for k in K if t[k]==0]
    assert len(shallow)==data['saturation']['smith_exponents_one']
    power_comparisons=[]
    for k in K:
        if k==2:continue
        total=sum(pow(a,k*p,p**4) for a in range(p))%p**4
        assert total%(p*p)==0
        observed=total//(p*p)*pow(k,-1,mod)%mod
        assert observed==t[k]
        power_comparisons.append([k,total,observed])
    g=generators[0];x=data['logarithms_zeta_basis'][g-2]
    ordinary={k:sum(pow(i,k,mod)*x[i] for i in range(1,p-1))
                 *pow((p-1)*(pow(g,k,mod)-1),-1,mod)%mod for k in shallow}
    assert all(ordinary[k]!=t[k] for k in shallow)
    cases.append(dict(p=p,generators=generators,scalars_mod_p2=t,
                      shallow_indices=shallow,deep_indices=[],
                      whole_log_reconstructions=reconstructions,
                      ordinary_weight_incorrect_values=ordinary,
                      finite_power_sum_comparisons=power_comparisons,
                      observation_scope='This program checks examples only; the later general proof is in BERNOULLI_DEPTH_BRIDGE.md'))

names=['ONE_LOG_CHARACTER_DEPTH.md','one_log_character_depth_checks.py',
       'generic_unit_log_37.json','generic_unit_log_103.json','generic_unit_log_157.json',
       'MIXED_DEPTH_RESIDUE_CRITERION.md','AUXILIARY_CHARACTER_COVERAGE.md']
report=dict(scope='Exact character projections and reconstructions for three examples; no all-prime vanishing theorem',
            cases=cases,sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'one_log_character_depth_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(cases=len(cases),whole_log_reconstructions=sum(c['whole_log_reconstructions'] for c in cases),
                     scalar_characters=sum(len(c['scalars_mod_p2']) for c in cases),
                     finite_high_index_comparisons=sum(len(c['finite_power_sum_comparisons']) for c in cases),
                     general_Bkp_identity_proved_by_this_script=False)))

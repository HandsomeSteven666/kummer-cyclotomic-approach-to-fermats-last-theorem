"""Scalar graph certificates and an injective synthetic joint-cup configuration."""
from pathlib import Path
from math import gcd
import hashlib
import json
import sympy as sp
from joint_cup_fourier_checks import cup_matrix,rank_rows

ROOT=Path(__file__).resolve().parent
graphs=[]
distance_checks=0
for p in (5,7,11,13,37,157):
    h=(p-1)//2
    def rep(x):
        x%=p
        return min(x,p-x)
    H=set(range(1,h+1))
    for ell in range(2,p-1,2):
        good={t for t in range(2,h+1) if (pow(t-1,ell,p)-pow(t+1,ell,p))%p}
        assert len(good)==(p-1-gcd(ell,p-1))//2
        assert all(rep(pow(t,-1,p)) in good for t in good)
        S=good|{1}
        assert 2*len(S)>h
        two_step={rep(a*pow(b,-1,p)) for a in S for b in S}
        for r in H:
            assert r in two_step
            distance_checks+=1
        graphs.append(dict(p=p,unit_weight=ell,good_ratio_classes=sorted(good),
                           diameter_at_most_two=True))

def peel(J,D,alpha,p):
    remaining=list(D)
    steps=[]
    while remaining:
        found=None
        for i,kp in enumerate(J):
            nbr=[k for k in remaining if alpha[i][J.index(k)]%p and (2-k-kp)%(p-1)]
            if len(nbr)==1:
                found=(kp,nbr[0])
                break
        if found is None:break
        steps.append(dict(test_character=found[0],forced_constant_character=found[1]))
        remaining.remove(found[1])
    return steps,remaining

p=37
matching=[[0,1,0,0],[-1,0,0,0],[0,0,0,1],[0,0,-1,0]]
steps,remaining=peel([2,4,6,8],[2,4,6,8],matching,p)
assert not remaining and len(steps)==4
success=dict(J=[2,4,6,8],D=[2,4,6,8],alpha=matching,steps=steps,remaining=remaining)
triangle=[[0,1,1],[-1,0,1],[-1,-1,0]]
steps,remaining=peel([2,4,6],[2,4,6],triangle,p)
assert steps==[] and remaining==[2,4,6]
steps_small,remaining_small=peel([2,4,6],[2],triangle,p)
assert not remaining_small

J=[26,10,24]
alpha=[[0,1,0],[-1,0,1],[0,-1,0]]
D=J[:]
h=18
configuration={a:[2*pow(a,4,p)%p,0,a*a%p] for a in range(1,h+1)}
assert len({tuple(v) for v in configuration.values()})==h
direct=[]
pair_checks=0
for a in range(1,h+1):
    for b in range(a+1,h+1):
        M=cup_matrix(p,J,alpha,a,b)
        diff=[(x-y)%p for x,y in zip(configuration[a],configuration[b])]
        assert all(sum(v*x for v,x in zip(row,diff))%p==0 for row in M)
        pair_checks+=1
        for r in M:
            row=[0]*51
            for j,value in enumerate(r):
                if a!=1:row[(a-2)*3+j]=value
                row[(b-2)*3+j]=-value%p
            direct.append(row)
joint_rank,_=rank_rows(direct,p)
assert joint_rank==50
blocks=[]
for m in range(0,36,2):
    rows=[]
    for t in range(2,h+1):
        for row in cup_matrix(p,J,alpha,1,t):
            rows.append([v*(1-pow(t,(k-m)%36,p))%p for k,v in zip(J,row)])
    rk,_=rank_rows(rows,p)
    expected=3-int(m in J)
    if m==22:
        assert rk==2 and all(sum(a*b for a,b in zip(row,[2,0,1]))%p==0 for row in rows)
    else:assert rk==expected
    blocks.append(dict(character=m,rank=rk,expected=expected))
assert sum(b['rank'] for b in blocks)==joint_rank
steps_boundary,remaining_boundary=peel(J,D,alpha,p)
assert [s['forced_constant_character'] for s in steps_boundary]==[10]
assert remaining_boundary==[26,24]

a,b,t=sp.symbols('a b t')
F2=(b-a)**2-(b+a)**2
F4=(b-a)**4-(b+a)**4
assert sp.expand(-F2*2*(a**4-b**4)+F4*(a**2-b**2))==0
assert sp.expand(((t-1)**4-(t+1)**4)*(1-t**2)-2*((t-1)**2-(t+1)**2)*(1-t**4))==0
coefficient_rescalings=0
for A in range(1,p):
    for B in range(1,p):
        x=-2*B*pow(A,-1,p)%p
        aa,bb=2,3
        f2=(pow(bb-aa,2,p)-pow(bb+aa,2,p))%p
        f4=(pow(bb-aa,4,p)-pow(bb+aa,4,p))%p
        assert (A*f2*x*(pow(aa,4,p)-pow(bb,4,p))+B*f4*(aa*aa-bb*bb))%p==0
        coefficient_rescalings+=1

names=['CUP_GRAPH_ELIMINATION_AND_INJECTIVE_BOUNDARY.md','cup_graph_boundary_checks.py',
       'JOINT_CUP_CONFIGURATION_AND_FOURIER_BLOCKS.md','joint_cup_fourier_checks.py',
       'CUP_CHARACTER_MATRIX_AND_TWO_DIRECTION_CRITERION.md']
report=dict(scope='Uniform scalar connectivity and conditional elimination; synthetic connected injective boundary',
            scalar_graphs=graphs,two_step_vertex_checks=distance_checks,
            elimination_success_model=success,triangle_elimination_stalls=True,
            proper_deep_elimination=steps_small,
            injective_boundary=dict(p=p,synthetic_J=J,synthetic_alpha=alpha,
                configuration=configuration,all_pair_checks=pair_checks,anchored_unknowns=51,
                joint_rank=joint_rank,blocks=blocks,extra_mode=22,extra_mode_vector=[2,0,1],
                elimination_steps=steps_boundary,remaining_characters=remaining_boundary,
                is_actual_cyclotomic_data=False),
            exact_integer_polynomial_identities=2,
            nonzero_path_coefficient_rescalings_at_one_test_pair=coefficient_rescalings,
            actual_cup_nonvanishing_proved=False,all_exponents_proved=False,
            sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'cup_graph_boundary_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(scalar_graphs=len(graphs),two_step_checks=distance_checks,
                      injective_configuration_size=h,pair_checks=pair_checks,
                      joint_rank=joint_rank,anchored_columns=51,extra_mode=22,
                      actual_Fermat_example=False)))

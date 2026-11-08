"""Exact symmetric cup factors and a uniform scalar path-mode exclusion."""
from pathlib import Path
from itertools import combinations
import hashlib
import json
import sympy as sp
from joint_cup_fourier_checks import rank_rows,determinant

ROOT=Path(__file__).resolve().parent
a,b=sp.symbols('a b')
symmetric=[]
for ell in range(2,13,2):
    S=1-a**ell-b**ell+((b-a)**ell+(b+a)**ell)/2
    expected=1+sum(sp.binomial(ell,j)*a**j*b**(ell-j) for j in range(2,ell,2))
    assert sp.expand(S-expected)==0
    symmetric.append(dict(weight=ell,polynomial=str(sp.expand(S))))
s,t,u=sp.symbols('s t u')
aug=sp.Matrix([[-2*(x+y),1,-6*x*y] for x,y in ((s,t),(s,u),(t,u))])
det=sp.factor(aug.det())
assert sp.expand(det-12*(s-t)*(s-u)*(t-u))==0

profiles=[]
triple_checks=0
for p,A,B in ((7,1,1),(11,2,3),(13,5,7),(37,-1,1)):
    Q=sorted({a*a%p for a in range(1,p)})
    h=len(Q)
    source=Q[0]
    pos={s:i for i,s in enumerate(Q[1:])}
    odd=[]
    slope=[]
    scale=-2*B*pow(A,-1,p)%p
    for value in Q[1:]:
        slope.extend([scale*(value*value-source*source)%p,(value-source)%p])
    for s,t in combinations(Q,2):
        row=[0]*(2*(h-1))
        for value,sign in ((s,1),(t,-1)):
            if value!=source:
                row[2*pos[value]]=sign*A%p
                row[2*pos[value]+1]=sign*2*B*(s+t)%p
        assert sum(x*y for x,y in zip(row,slope))%p==0
        odd.append(row)
    odd_rank,_=rank_rows(odd,p)
    assert odd_rank==2*(h-1)-1
    for s,t,u in combinations(Q,3):
        rows=[[-2*(x+y)%p,1,-6*x*y%p] for x,y in ((s,t),(s,u),(t,u))]
        coeff=[r[:2] for r in rows]
        assert rank_rows(coeff,p)[0]==2 and rank_rows(rows,p)[0]==3
        d=determinant(rows,p)
        assert d==12*(s-t)*(s-u)*(t-u)%p and d
        triple_checks+=1
    profiles.append(dict(p=p,A=A%p,B=B%p,squares=Q,
                         anchored_two_function_unknowns=2*(h-1),odd_relation_rank=odd_rank,
                         unique_nonconstant_mode=slope,
                         symmetric_three_point_system_inconsistent=True,
                         is_actual_irregular_field_data=False))

old=json.loads((ROOT/'cup_graph_boundary_checks.json').read_text(encoding='utf-8'))
assert old['injective_boundary']['synthetic_J']==[26,10,24]
rows=[[-2*(x+y)%37,1,-6*x*y%37] for x,y in ((1,4),(1,9),(4,9))]
assert determinant(rows,37)==3
assert rank_rows([r[:2] for r in rows],37)[0]==2
assert rank_rows(rows,37)[0]==3

names=['SYMMETRIC_CUP_RELATIONS_REMOVE_PATH_MODE.md','symmetric_cup_path_checks.py',
       'GLOBAL_CUP_CONSTRAINT_FROM_FERMAT_STATE.md',
       'CUP_GRAPH_ELIMINATION_AND_INJECTIVE_BOUNDARY.md','cup_graph_boundary_checks.json',
       'JOINT_CUP_CONFIGURATION_AND_FOURIER_BLOCKS.md','SECOND_CASE_PAIR_COLLISION.md']
report=dict(scope='Full-state symmetric necessary relations; uniform conditional three-character path theorem',
            exact_symmetric_polynomials=symmetric,exact_augmented_determinant=str(det),
            scalar_profiles=profiles,three_point_inconsistency_checks=triple_checks,
            p37_old_model_exclusion=dict(augmented_rows=rows,coefficient_rank=2,
                                         augmented_rank=3,augmented_determinant_mod37=3),
            actual_path_cup_hypotheses_verified_for_any_new_prime=False,
            actual_cup_nonvanishing_proved=False,all_exponents_proved=False,
            sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'symmetric_cup_path_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(symmetric_polynomials=len(symmetric),scalar_profiles=len(profiles),
                      triple_checks=triple_checks,p37_augmented_determinant=3,
                      new_actual_prime_case=False,all_exponents_proved=False)))

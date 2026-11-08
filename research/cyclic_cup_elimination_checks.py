"""Cyclic elimination, synthetic rank gains, and an explicitly unproved determinant lead."""
from pathlib import Path
from math import comb,factorial
import hashlib
import json
import sympy as sp
from joint_cup_fourier_checks import rank_rows

ROOT=Path(__file__).resolve().parent
fa=sp.Matrix(sp.symbols('a0:3'))
fb=sp.Matrix(sp.symbols('b0:3'))
fc=sp.Matrix(sp.symbols('c0:3'))
w=sp.Matrix(sp.symbols('w0:3'))
z0,z1,z2=sp.symbols('z0:3')
Q=sp.Matrix([[0,z0,z1],[-z0,0,z2],[-z1,-z2,0]])
pair=lambda x,y:(x.T*Q*y)[0]
assert sp.expand(pair(fa-fb,w)+pair(fb-fc,w)+pair(fc-fa,w))==0
assert sp.expand(pair(fa-fb,fb)+pair(fb-fc,fc)+pair(fc-fa,fa)-pair(fa-fc,fb-fc))==0

profiles=[]
for name,p,J,D,alpha in [
    ('path_extra_mode_removed',37,[26,10,24],[26,10,24],[[0,1,0],[-1,0,1],[0,-1,0]]),
    ('four_direction_star',37,[26,10,24,22],[26,10,24,22],[[0,1,0,0],[-1,0,1,1],[0,-1,0,0],[0,-1,0,0]]),
    ('four_direction_star_rescaled',37,[26,10,24,22],[26,10,24,22],[[0,3,0,0],[-3,0,5,7],[0,-5,0,0],[0,-7,0,0]]),
    ('isolated_source_control',37,[2,4,6],[2,4,6],[[0,1,0],[-1,0,0],[0,0,0]]),
    ('zero_pairing_control',11,[2],[2],[[0]]),
]:
    h=(p-1)//2
    n=len(D)
    cols=[J.index(k) for k in D]
    width=(h-1)*n
    basis_scales=[None]*len(J)
    for root in range(len(J)):
        if basis_scales[root] is not None:continue
        basis_scales[root]=1
        stack=[(root,None)]
        while stack:
            i,parent=stack.pop()
            for j in range(len(J)):
                if not alpha[i][j]%p or j==parent:continue
                assert basis_scales[j] is None, 'normalization model must be a forest'
                desired=1 if i<j else -1
                basis_scales[j]=desired*pow(basis_scales[i]*alpha[i][j]%p,-1,p)%p
                stack.append((j,i))
    normalized=[[basis_scales[i]*x*basis_scales[j]%p for j,x in enumerate(row)] for i,row in enumerate(alpha)]
    assert all(normalized[i][j]==((1 if i<j else p-1) if alpha[i][j]%p else 0)
               for i in range(len(J)) for j in range(len(J)))
    def edge(a,b,i,kind):
        row=[0]*width
        for j,k in enumerate(D):
            ell=(2-J[i]-k)%(p-1)
            if not ell:continue
            if kind=='odd':
                factor=(pow((b-a)%p,ell,p)-pow((b+a)%p,ell,p))%p
            else:
                factor=(pow((b-a)%p,ell,p)-pow(a,ell,p)-pow(b,ell,p)+1)%p
            value=alpha[i][cols[j]]*factor%p
            if a!=1:row[(a-2)*n+j]=value
            if b!=1:row[(b-2)*n+j]=-value%p
        return row
    odd=[]
    triangle=[]
    for a in range(1,h+1):
        for b in range(a+1,h+1):
            for i in range(len(J)):
                odd.append(edge(a,b,i,'odd'))
                if a!=1:
                    triangle.append([sum(v)%p for v in zip(edge(a,b,i,'full'),edge(b,1,i,'full'),edge(1,a,i,'full'))])
    old_rank,_=rank_rows(odd,p)
    new_rank,selected=rank_rows(odd+triangle,p)
    assert all(not(alpha[i][j] and alpha[j][k] and alpha[k][i])
               for i in range(len(J)) for j in range(i+1,len(J)) for k in range(j+1,len(J)))
    if name=='path_extra_mode_removed':assert (old_rank,new_rank,width)==(50,51,51)
    if name in ('four_direction_star','four_direction_star_rescaled'):assert (old_rank,new_rank,width)==(65,68,68)
    if name=='isolated_source_control':assert (old_rank,new_rank,width)==(34,34,51)
    if name=='zero_pairing_control':assert (old_rank,new_rank)==(0,0)
    chosen=[(odd+triangle)[i] for i in selected]
    minor_det=None
    if new_rank==width:
        minor_det=int(sp.Matrix(chosen).det(method='domain-ge'))%p
        assert minor_det
    profiles.append(dict(name=name,p=p,synthetic_J=J,synthetic_D=D,synthetic_cup_coefficients=alpha,
                         anchored_columns=width,odd_rank=old_rank,augmented_rank=new_rank,
                         odd_row_count=len(odd),triangle_row_count=len(triangle),
                         selected_original_row_indices=selected,
                         forest_basis_scales=basis_scales,normalized_forest_matrix=normalized,
                         full_rank_minor=chosen if new_rank==width else None,
                         full_rank_minor_determinant_mod_p=minor_det,
                         is_actual_cyclotomic_data=False))

s,t,u=sp.symbols('s t u')
e=lambda s,t:(s-t)*(1-2*(s+t)+6*s*t)
residual=sp.factor(e(s,t)+e(t,u)+e(u,s))
assert sp.expand(residual-6*(s-t)*(s-u)*(t-u))==0
assert int(residual.subs({s:1,t:4,u:9}))%37==20

exploration=[]
for n in range(2,22):
    N=2*n
    def coeff(i,l):
        v=0
        if i>=N-l and 0<=i-(N-l)<=l:
            v+=(-1)**(i-(N-l))*comb(l,i-(N-l))
        if 0<=i<=l:v-=(-1)**i*comb(l,i)
        if i==N-l:v-=1
        if i==l:v+=1
        return v
    M=sp.Matrix([[coeff(i,l) for l in range(2,N,2)] for i in range(1,n)])
    determinant=int(M.det(method='domain-ge'))
    candidate=factorial(n)*2**(n//3)
    assert abs(determinant)==candidate
    exploration.append(dict(n=n,size=n-1,exact_determinant=determinant,
                            candidate_absolute_value=candidate,finite_match=True))

names=['CYCLIC_CUP_ELIMINATION_AND_ISOTROPIC_DEEP_SPACE.md','cyclic_cup_elimination_checks.py',
       'GLOBAL_CUP_CONSTRAINT_FROM_FERMAT_STATE.md','JOINT_CUP_CONFIGURATION_AND_FOURIER_BLOCKS.md',
       'SYMMETRIC_CUP_RELATIONS_REMOVE_PATH_MODE.md','SECOND_CASE_PAIR_COLLISION.md']
report=dict(scope='Written cyclic necessary relation and conditional isotropic-space linear descent; synthetic rank certificates',
            formal_shared_unit_cancellation_verified=True,formal_quadratic_rhs_verified=True,
            profiles=profiles,exact_path_cyclic_residual=str(residual),path_residual_mod37=20,
            determinant_exploration=exploration,determinant_formula_proved=False,
            actual_global_cup_values_computed=False,universal_rank_proved=False,all_exponents_proved=False,
            sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'cyclic_cup_elimination_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(rank_changes={x['name']:[x['odd_rank'],x['augmented_rank']] for x in profiles},
                      path_residual_mod37=20,finite_determinants=len(exploration),
                      determinant_formula_proved=False,actual_cups_computed=False)))

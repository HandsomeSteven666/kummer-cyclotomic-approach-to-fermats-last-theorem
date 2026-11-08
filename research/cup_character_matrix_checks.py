"""Exact ratio counts and character-shaped matrices; no actual global cup computed."""
from pathlib import Path
from math import gcd
import hashlib
import json

ROOT=Path(__file__).resolve().parent

def rank(A,p):
    if not A or not A[0]:return 0
    A=[[x%p for x in row] for row in A]
    k=0
    for j in range(len(A[0])):
        t=next((t for t in range(k,len(A)) if A[t][j]),None)
        if t is None:continue
        A[k],A[t]=A[t],A[k]
        z=pow(A[k][j],-1,p)
        A[k]=[x*z%p for x in A[k]]
        for t in range(k+1,len(A)):
            z=A[t][j]
            A[t]=[(x-z*y)%p for x,y in zip(A[t],A[k])]
        k+=1
    return k

def matrix(p,J,alpha,a,b):
    out=[[0]*len(J) for _ in J]
    for i,k in enumerate(J):
        for j,kp in enumerate(J):
            ell=(2-k-kp)%(p-1)
            if ell:
                out[i][j]=alpha[i][j]*(pow((b-a)%p,ell,p)-pow((b+a)%p,ell,p))%p
    return out

ratios=[]
two_by_two_checks=0
for p in (5,7,11,13,37,157):
    for ell in range(2,p-1,2):
        bad=[]
        good=[]
        d=gcd(ell,p-1)
        images=set()
        for t in range(2,p-1):
            r=(t-1)*pow(t+1,-1,p)%p
            images.add(r)
            value=(pow(t-1,ell,p)-pow(t+1,ell,p))%p
            assert (value==0)==(pow(r,ell,p)==1)
            (good if value else bad).append(t)
            T=[[0,value],[-value%p,0]]
            assert rank(T,p)==(2 if value else 0)
            assert rank([[0],[value]],p)==int(value!=0)
            two_by_two_checks+=1
        assert images==set(range(2,p-1))
        assert len(bad)==d-2 and len(good)==p-1-d and good
        assert all(((p-t) in good) for t in good)
        ratios.append(dict(p=p,unit_weight=ell,gcd=d,bad_ratio_count=len(bad),
                           good_ratio_count=len(good),example_good_ratio=good[0]))

# Synthetic character labels; these are NOT the irregular indices of 37.
p=37
J=[2,4,6,8]
desired=[[0,1,1,0],[-1,0,0,1],[-1,0,0,1],[0,-1,-1,0]]
alpha=[[0]*4 for _ in range(4)]
for i in range(4):
    for j in range(i+1,4):
        ell=(2-J[i]-J[j])%(p-1)
        factor=(1-pow(3,ell,p))%p
        assert factor
        alpha[i][j]=desired[i][j]*pow(factor,-1,p)%p
        alpha[j][i]=-alpha[i][j]%p
assert matrix(p,J,alpha,1,2)==[[x%p for x in row] for row in desired]
base=matrix(p,J,alpha,1,2)
assert rank(base,p)==2
assert rank([[row[i] for i in (0,1)] for row in base],p)==2
pf=(base[0][1]*base[2][3]-base[0][2]*base[1][3]+base[0][3]*base[1][2])%p
assert pf==0

scaling_checks=0
for t in range(2,p-1):
    M=matrix(p,J,alpha,1,t)
    for a in (2,3,5,7):
        N=matrix(p,J,alpha,a,a*t%p)
        for i,k in enumerate(J):
            for j,kp in enumerate(J):
                expected=a*a*pow(a,-k,p)*M[i][j]*pow(a,-kp,p)%p
                assert N[i][j]==expected
        assert rank(M,p)==rank(N,p)
        assert rank([[row[i] for i in (0,1)] for row in M],p)==rank([[row[i] for i in (0,1)] for row in N],p)
        scaling_checks+=1

triangle=[[0,1,1],[-1,0,1],[-1,-1,0]]
assert rank(triangle,p)==2
for mask in range(1,8):
    cols=[i for i in range(3) if mask>>i&1]
    neighbors={j for j in range(3) if any(triangle[j][i] for i in cols)}
    assert len(neighbors)>=len(cols)

# The complementary-character obstruction uses synthetic labels, not an actual J_p.
complementary_checks=0
for t in range(2,p-1):
    assert matrix(p,[4,34],[[0,1],[-1,0]],1,t)==[[0,0],[0,0]]
    complementary_checks+=1

data=json.loads((ROOT/'fermat157_reconstruction_checks.json').read_text(encoding='utf-8'))
assert data['irregular_indices']==[62,110]
ell=(2-sum(data['irregular_indices']))%156
assert ell==142 and gcd(ell,156)==2
assert (1-pow(3,ell,157))%157==49

names=['CUP_CHARACTER_MATRIX_AND_TWO_DIRECTION_CRITERION.md','cup_character_matrix_checks.py',
       'GLOBAL_CUP_CONSTRAINT_FROM_FERMAT_STATE.md','AUXILIARY_CHARACTER_COVERAGE.md',
       'FERMAT157_RECONSTRUCTION.md','fermat157_reconstruction_checks.json']
report=dict(scope='General written character criterion; exact counts and synthetic matrices only',
            ratio_profiles=ratios,ratio_profiles_checked=len(ratios),two_by_two_rank_checks=two_by_two_checks,
            scaling_checks=scaling_checks,synthetic_four_direction_matrix=base,
            synthetic_complementary_character_checks=complementary_checks,
            synthetic_full_rank=2,synthetic_selected_deep_column_rank=2,
            synthetic_perfect_matching_but_pfaffian=pf,synthetic_triangle_Hall_passes_but_rank=2,
            p157=dict(unit_weight=ell,gcd=2,good_ordered_ratio_count=154,t2_factor=49,
                      actual_cup_coefficient_computed=False),
            actual_global_cup_nonvanishing_proved=False,
            two_direction_theorem_requires_actual_nonzero_coefficient=True,
            all_exponents_proved=False,
            sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'cup_character_matrix_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(ratio_profiles=len(ratios),two_direction_checks=two_by_two_checks,
                      scaling_checks=scaling_checks,p157_factor=49,
                      actual_global_cup_nonvanishing_proved=False)))

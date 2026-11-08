"""Shared configuration equations and independent Fourier blocks; synthetic cups only."""
from pathlib import Path
import hashlib
import json

ROOT=Path(__file__).resolve().parent

def rank_rows(rows,p):
    if not rows:return 0,[]
    A=[[x%p for x in r] for r in rows]
    labels=list(range(len(A)))
    selected=[]
    k=0
    for j in range(len(A[0])):
        t=next((t for t in range(k,len(A)) if A[t][j]),None)
        if t is None:continue
        A[k],A[t]=A[t],A[k]
        labels[k],labels[t]=labels[t],labels[k]
        selected.append(labels[k])
        z=pow(A[k][j],-1,p)
        A[k]=[v*z%p for v in A[k]]
        for t in range(k+1,len(A)):
            z=A[t][j]
            if z:A[t]=[(a-z*b)%p for a,b in zip(A[t],A[k])]
        k+=1
    return k,selected

def determinant(rows,p):
    if not rows:return 1
    A=[[x%p for x in r] for r in rows]
    out=1
    for j in range(len(A)):
        t=next((t for t in range(j,len(A)) if A[t][j]),None)
        if t is None:return 0
        if t!=j:A[j],A[t]=A[t],A[j];out=-out%p
        val=A[j][j]
        out=out*val%p
        inv=pow(val,-1,p)
        for t in range(j+1,len(A)):
            z=A[t][j]*inv%p
            A[t]=[(a-z*b)%p for a,b in zip(A[t],A[j])]
    return out

def cup_matrix(p,J,alpha,a,b):
    out=[]
    for i,k in enumerate(J):
        row=[]
        for j,kp in enumerate(J):
            ell=(2-k-kp)%(p-1)
            row.append(alpha[i][j]*(pow((b-a)%p,ell,p)-pow((b+a)%p,ell,p))%p if ell else 0)
        out.append(row)
    return out

profiles=[]
transport_checks=0
for name,p,J,D,alpha in [
    ('odd_source_all_pairs',37,[2,4,6],[2,4,6],[[0,1,1],[-1,0,1],[-1,-1,0]]),
    ('isolated_direction_control',37,[2,4,6],[2,4,6],[[0,1,0],[-1,0,0],[0,0,0]]),
    ('proper_deep_subspace',37,[2,4,6],[2],[[0,1,1],[-1,0,1],[-1,-1,0]]),
    ('single_direction_invisible',11,[2],[2],[[0]]),
]:
    h=(p-1)//2
    d=len(D)
    cols=[J.index(k) for k in D]
    direct=[]
    max_single_rank=0
    for a in range(1,h+1):
        for b in range(a+1,h+1):
            M=cup_matrix(p,J,alpha,a,b)
            restricted=[[row[j] for j in cols] for row in M]
            max_single_rank=max(max_single_rank,rank_rows(restricted,p)[0])
            for r in restricted:
                row=[0]*((h-1)*d)
                for j,value in enumerate(r):
                    if a!=1:row[(a-2)*d+j]=value
                    row[(b-2)*d+j]=-value%p
                direct.append(row)
    direct_rank,_=rank_rows(direct,p)
    blocks=[]
    block_rows=[]
    for m in range(0,p-1,2):
        rows=[]
        for a,b in ((1,2),(2,3),(h-1,h)):
            t=b*pow(a,-1,p)%p
            Mab=cup_matrix(p,J,alpha,a,b)
            M1t=cup_matrix(p,J,alpha,1,t)
            for i,kp in enumerate(J):
                for j,k in zip(cols,D):
                    exp=(k-m)%(p-1)
                    left=Mab[i][j]*(pow(a,exp,p)-pow(b,exp,p))%p
                    right=pow(a,(2-kp-m)%(p-1),p)*M1t[i][j]*(1-pow(t,exp,p))%p
                    assert left==right
                    transport_checks+=1
        for t in range(2,h+1):
            M=cup_matrix(p,J,alpha,1,t)
            for row in M:
                rows.append([row[j]*(1-pow(t,(k-m)%(p-1),p))%p for j,k in zip(cols,D)])
        rk,selected=rank_rows(rows,p)
        active=[i for i,k in enumerate(D) if k!=m]
        expected=d-int(m in D)
        if m in D:
            assert all(row[D.index(m)]==0 for row in rows)
        certificate=None
        if rk==expected:
            minor=[[rows[i][j] for j in active] for i in selected]
            assert len(minor)==len(active) and determinant(minor,p)
            certificate=dict(row_indices=selected,column_indices=active,minor=minor,
                             determinant_mod_p=determinant(minor,p))
        block_rows.append((m,rows,rk))
        blocks.append(dict(character=m,rank=rk,expected_rank=expected,
                           constant_column=(D.index(m) if m in D else None),certificate=certificate))
    block_sum=sum(b['rank'] for b in blocks)
    assert block_sum==direct_rank
    constant_only=direct_rank==(h-1)*d
    assert constant_only==all(b['rank']==b['expected_rank'] for b in blocks)
    forced_ratios=[]
    fixed_ratio_direct_checks=0
    for t0 in range(2,h+1):
        block_forces=True
        for m,rows,rk in block_rows:
            Q=[[int(i==j)*(1-pow(t0,(k-m)%(p-1),p))%p for j,k in enumerate(D)] for i in range(d)]
            if rank_rows(rows+Q,p)[0]!=rk:
                block_forces=False
                break
        if block_forces:forced_ratios.append(t0)
        if t0 in (2,3,h):
            Q=[]
            for j in range(d):
                row=[0]*((h-1)*d)
                row[(t0-2)*d+j]=1
                Q.append(row)
            assert (rank_rows(direct+Q,p)[0]==direct_rank)==block_forces
            fixed_ratio_direct_checks+=1
    assert (len(forced_ratios)==h-1)==constant_only
    if name=='odd_source_all_pairs':
        assert max_single_rank==2 and direct_rank==51 and constant_only
    elif name=='isolated_direction_control':
        assert direct_rank==34 and not constant_only
    elif name=='proper_deep_subspace':
        assert direct_rank==17 and constant_only
    elif name=='single_direction_invisible':
        assert direct_rank==0 and not constant_only
    profiles.append(dict(name=name,p=p,synthetic_character_labels=J,synthetic_deep_labels=D,
                         synthetic_alpha=alpha,max_single_pair_rank=max_single_rank,
                         anchored_unknowns=(h-1)*d,direct_joint_rank=direct_rank,
                         block_rank_sum=block_sum,constant_configurations_only=constant_only,
                         fixed_ratios_forced_by_blocks=forced_ratios,
                         fixed_ratio_direct_checks=fixed_ratio_direct_checks,
                         blocks=blocks,is_actual_cyclotomic_cup=False))

names=['JOINT_CUP_CONFIGURATION_AND_FOURIER_BLOCKS.md','joint_cup_fourier_checks.py',
       'CUP_CHARACTER_MATRIX_AND_TWO_DIRECTION_CRITERION.md',
       'GLOBAL_CUP_CONSTRAINT_FROM_FERMAT_STATE.md','SECOND_CASE_PAIR_COLLISION.md']
report=dict(scope='Written conditional joint criterion and exact synthetic Fourier decomposition checks',
            mode_transport_entry_checks=transport_checks,
            profiles=profiles,actual_global_cup_values_computed=False,
            universal_block_rank_proved=False,all_exponents_proved=False,
            sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'joint_cup_fourier_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(models=len(profiles),block_count=sum(len(x['blocks']) for x in profiles),
                      ranks={x['name']:x['direct_joint_rank'] for x in profiles},
                      actual_cup_values_computed=False,universal_rank_proved=False)))

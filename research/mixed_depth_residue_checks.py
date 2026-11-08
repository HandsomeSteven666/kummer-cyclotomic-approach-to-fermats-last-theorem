from pathlib import Path
from itertools import product
import json,hashlib
from verify_generic_unit_logs import verify
from unit_log_saturation import scaled_left_inverse

ROOT=Path(__file__).resolve().parent

def rref(A,p):
    A=[[int(x)%p for x in row] for row in A]; piv=[];k=0
    for j in range(len(A[0])):
        i=next((i for i in range(k,len(A)) if A[i][j]),None)
        if i is None:continue
        A[k],A[i]=A[i],A[k];t=pow(A[k][j],-1,p)
        A[k]=[x*t%p for x in A[k]]
        for i in range(len(A)):
            if i!=k:
                t=A[i][j];A[i]=[(x-t*y)%p for x,y in zip(A[i],A[k])]
        piv.append(j);k+=1
    return A,piv

def null(A,p):
    R,piv=rref(A,p);out=[];n=len(A[0])
    for j in range(n):
        if j in piv:continue
        v=[0]*n;v[j]=1
        for i,c in enumerate(piv):v[c]=-R[i][j]%p
        out.append(v)
    return out

def analysis(M,p,S):
    h,r=len(M),len(M[0]);N=null(M,p);d=len(N)
    T=null([list(row) for row in zip(*M)],p)
    C=[]
    for row in M:
        v=[sum(a*b for a,b in zip(row,n)) for n in N]
        assert all(x%p==0 for x in v)
        C.append([x//p%p for x in v])
    D=[[sum(t[i]*C[i][j] for i in range(h))%p for j in range(d)] for t in T]
    SN=[[sum(a*b for a,b in zip(s,n))%p for n in N] for s in S]
    rd=len(rref(D,p)[1]) if d else 0
    mixed=len(rref(D+SN,p)[1]) if d else 0
    return dict(p=p,d=d,kernel_basis=N,left_kernel=T,Delta=D,
                restricted_symbols=SN,delta_rank=rd,deep_dimension=d-rd,
                mixed_rank=mixed,condition=mixed==d)

real=[]
for p,expected in [(37,1),(103,1),(157,2)]:
    data=json.loads((ROOT/f'generic_unit_log_{p}.json').read_text())
    result=analysis(data['full_log_matrix'],p,[])
    assert result['d']==expected and result['delta_rank']==expected
    assert result['condition'] and result['deep_dimension']==0
    W=data['saturation']['scaled_left_inverse'];M=data['full_log_matrix']
    r=len(M[0]);h=len(M)
    assert all(sum(W[i][k]*M[k][j] for k in range(h))%(p*p)==p*int(i==j)
               for i in range(r) for j in range(r))
    result['mixed_scaled_inverse_verified']=True
    real.append(result)

synthetic=[]
p=5;M=[[5,0],[0,25]]
for S,condition in [([[0,1]],True),([[1,0]],False)]:
    result=analysis(M,p,S)
    assert result['condition']==condition and result['deep_dimension']==1
    augmented=M+[[p*x for x in row] for row in S]
    certificate=scaled_left_inverse(augmented,p)
    assert certificate['success']==condition
    if condition:
        WZ=certificate['scaled_left_inverse']
        assert all(sum(WZ[i][k]*augmented[k][j] for k in range(len(augmented)))%(p*p)==p*int(i==j)
                   for i in range(2) for j in range(2))
        result['mixed_W']=[row[:2] for row in WZ]
        result['mixed_Z']=[row[2:] for row in WZ]
    # Independent exhaustive lifting, not another implementation of Delta.
    lifts=set()
    for f in product(range(p*p),repeat=2):
        if all(sum(a*b for a,b in zip(row,f))%(p*p)==0 for row in M):
            lifts.add(tuple(x%p for x in f))
    assert lifts=={(0,y) for y in range(p)}
    remaining={f for f in lifts if all(sum(a*b for a,b in zip(row,f))%p==0 for row in S)}
    assert (remaining=={(0,0)})==condition
    result['all_liftable_classes']=sorted(lifts)
    result['unseen_deep_classes']=sorted(remaining)
    result['scope']='Synthetic linear algebra only; not an actual cyclotomic unit matrix'
    synthetic.append(result)

independent103=verify(103)
names=['MIXED_DEPTH_RESIDUE_CRITERION.md','mixed_depth_residue_checks.py',
       'generic_unit_log_37.json','generic_unit_log_103.json','generic_unit_log_157.json',
       'generic_unit_log_certificate.py','verify_generic_unit_logs.py',
       'unit_log_saturation.py','UNIT_LOG_SATURATION_CRITERION.md',
       'AUXILIARY_CHARACTER_COVERAGE.md','auxiliary_character_checks.json',
       'SECOND_CASE_CIRCULAR_RESIDUE_CRITERION.md']
report=dict(scope='Mixed depth/residue rank checks and independent log verification; no all-prime theorem',
            real_matrix_cases=real,synthetic_cases=synthetic,independent103=independent103,
            sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'mixed_depth_residue_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(real_deep_dimensions={x['p']:x['deep_dimension'] for x in real},
                      synthetic_nonzero_deep_success=synthetic[0]['condition'],
                      independent103_logs=independent103['independent_lambda_logarithms'],
                      all_p_mixed_condition=False)))

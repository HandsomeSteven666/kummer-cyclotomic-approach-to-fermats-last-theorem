from pathlib import Path
from math import isqrt
import hashlib
import json
from exact_cyclotomic_checks import determinant

ROOT=Path(__file__).resolve().parent

def rank(A,p):
    A=[[x%p for x in row] for row in A]
    k=0
    for j in range(len(A[0])):
        pivot=next((i for i in range(k,len(A)) if A[i][j]),None)
        if pivot is None: continue
        A[k],A[pivot]=A[pivot],A[k]
        inv=pow(A[k][j],-1,p)
        A[k]=[x*inv%p for x in A[k]]
        for i in range(len(A)):
            if i!=k:
                c=A[i][j]
                A[i]=[(a-c*b)%p for a,b in zip(A[i],A[k])]
        k+=1
    return k

def prime(n):
    return n>1 and all(n%d for d in range(2,isqrt(n)+1))

# Exact Jacobi coefficient identities in Z[T]/Phi_p(T), not floating-point sums.
identities=[]
for p,q,g in [(7,71,7),(7,113,3),(37,1481,3)]:
    assert prime(q)
    logs={pow(g,k,q):k%p for k in range(q-1)}
    assert len(logs)==q-1
    H={x for x in logs if logs[x]==0}
    m=len(H & {(1-x)%q for x in H})
    assert m==0
    coeff=[0]*p
    for x in range(2,q):
        u,v=logs[x],logs[(1-x)%q]
        for a in range(1,p):
            for b in range(1,p):
                if (a+b)%p:
                    coeff[(a*u+b*v)%p]+=1
    target=p*p*m-q+3*p-1
    reduced=[coeff[0]-target]+coeff[1:]
    assert len(set(reduced))==1
    A=(p-1)*(p-2); B=(A+1)**2
    assert q<B and (q-3*p+1<=0 or (q-3*p+1)**2<=A*A*q)
    assert (q-1)//p%3
    # One independent exact Jacobi norm: J(chi,chi)*conjugate(J)=q.
    J=[0]*p
    for x in range(2,q):
        J[(logs[x]+logs[(1-x)%q])%p]+=1
    norm=[sum(J[i]*J[(i-k)%p] for i in range(p)) for k in range(p)]
    norm[0]-=q
    assert len(set(norm))==1
    identities.append(dict(p=p,q=q,m=m,B=B,Jacobi_sum_constant=target,
                           sum_coefficients=coeff,Jacobi_norm_coefficients=norm))

p=37; r=17; q=1481; z=1217; e=40
data=json.loads((ROOT/'generic_unit_log_37.json').read_text(encoding='utf-8'))
M=[[x%p for x in row] for row in data['full_log_matrix']]
f=[34,1,26,10,16,10,9,7,12,9,34,26,12,33,33,7,1]
assert len(M)==18 and all(len(row)==r for row in M)
assert all(sum(a*b for a,b in zip(row,f))%p==0 for row in M)
assert rank(M,p)==16
dlog={pow(z,k,q):k for k in range(p)}
assert len(dlog)==p
S=[]
for a in range(2,19):
    eta=pow(z,((1-a)*pow(2,-1,p))%p,q)*(1-pow(z,a,q))*pow(1-z,-1,q)%q
    S.append(dlog[pow(eta,e,q)])
pairing=sum(a*b for a,b in zip(S,f))%p
assert pairing and rank(M+[S],p)==17
selected=[]; rows=[]
for i,row in enumerate(M+[S]):
    if rank(rows+[row],p)>len(rows):
        rows.append(row); selected.append(i)
assert len(rows)==17
det=determinant(rows)
assert det%p
assert pow(z,36*pairing%p,q)==1011
names=['FINITE_AUXILIARY_SPAN_CRITERION.md','finite_auxiliary_span_checks.py',
       'generic_unit_log_37.json','SECOND_CASE_CIRCULAR_RESIDUE_CRITERION.md',
       'LOCAL_POWER_FILTRATION.md','UNIT_LOG_SATURATION_CRITERION.md']
report=dict(scope='Exact finite identities and rank certificate; not a proof of the rank condition for all primes',
            jacobi_examples=identities,
            p37=dict(log_rank=16,combined_rank=17,kernel_vector=f,
                     auxiliary_row=S,pairing=pairing,selected_row_indices=selected,
                     minor=rows,minor_determinant=det,minor_determinant_mod_p=det%p),
            source=dict(url='https://kconrad.math.uconn.edu/blurbs/gradnumthy/Gauss-Jacobi-sums.pdf',
                        accessed='2026-11-05',read_scope='Definition 2.1 and Theorems 2.2, 2.4 in opening pages; no publication date inferred'),
            sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'finite_auxiliary_span_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(jacobi_examples=len(identities),p37_pairing=pairing,
                     combined_rank=17,minor_mod_p=det%p,all_p_rank_theorem=False)))

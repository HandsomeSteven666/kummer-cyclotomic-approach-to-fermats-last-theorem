"""Exact algebra and divisor certificates; formal cup relations are not actual cups."""
from pathlib import Path
import hashlib
import json
import sympy as sp
from stabilizer_subfield_checks import Cyclotomic

ROOT=Path(__file__).resolve().parent
identities=[]
for p in (5,7,11,13,37):
    C=Cyclotomic(p)
    z=C.reduce([0,1])
    lam=C.sub(C.one,z)
    kappa=C.mul(lam,C.sigma(lam,p-1))
    h=(p-1)//2
    pairs=[(j,k) for j in range(1,p) for k in range(j+1,p)] if p<=13 else [(1,2),(1,5),(2,6)]
    for j,k in pairs:
        lj=C.sub(C.one,C.power(z,j))
        lk=C.sub(C.one,C.power(z,k))
        numerator=C.scale(C.eta((k-j)%p),(-1)**(h+1))
        denominator=C.mul(C.eta(j),C.eta(k))
        left=C.mul(C.mul(numerator,C.power(kappa,h)),C.mul(lj,lk))
        right=C.mul(C.mul(denominator,C.power(lam,p)),C.sub(C.power(z,k),C.power(z,j)))
        assert left==right
        assert C.sigma(numerator,p-1)==numerator
        assert C.sigma(denominator,p-1)==denominator
        if (j+k)%p:
            nk=(-k)%p
            n2=C.scale(C.eta((nk-j)%p),(-1)**(h+1))
            d2=C.mul(C.eta(j),C.eta(nk))
            assert C.mul(C.mul(numerator,d2),C.eta((k+j)%p))==C.mul(C.mul(n2,denominator),C.eta((k-j)%p))
        for a,b in ((1,2),(-3,1)):
            xj=C.add(C.scale(C.one,a),C.scale(C.power(z,j),b))
            xk=C.add(C.scale(C.one,a),C.scale(C.power(z,k),b))
            # beta_k-beta_j after clearing the two lambda denominators.
            diff=C.sub(C.mul(xk,lj),C.mul(xj,lk))
            assert diff==C.scale(C.sub(C.power(z,k),C.power(z,j)),a+b)
        identities.append(dict(p=p,j=j,k=k,real_circular_factor=True,linear_difference=True))

T,U,X,Y=sp.symbols('T U X Y')
norms=[]
for p in (3,5,7):
    result=sp.resultant(T**p-U,Y-T*X,T)
    assert sp.expand(result-(Y**p-U*X**p))==0
    norms.append(dict(p=p,exact_norm_identity=str(result)))

divisors=[]
for p in (3,5,7,11,37):
    for w in range(1,5):
        for i0 in range(p):
            n=[p*w*int(i==i0)-w for i in range(p)]
            m=[0]
            for i in range(1,p):
                m.append(m[-1]+n[i])
            assert all(m[i]-m[(i-1)%p]==n[i] for i in range(p))
            assert sum(m)%p==0
            divisors.append(dict(p=p,w=w,positive_branch=i0,norm_c_exponent=sum(m)))

def nullspace(rows,p,size):
    A=[[x%p for x in row] for row in rows]
    pivots=[]
    k=0
    for j in range(size):
        t=next((t for t in range(k,len(A)) if A[t][j]),None)
        if t is None:
            continue
        A[k],A[t]=A[t],A[k]
        z=pow(A[k][j],-1,p)
        A[k]=[v*z%p for v in A[k]]
        for t in range(len(A)):
            if t!=k and A[t][j]:
                z=A[t][j]
                A[t]=[(x-z*y)%p for x,y in zip(A[t],A[k])]
        pivots.append(j)
        k+=1
    free=[j for j in range(size) if j not in pivots]
    basis=[]
    for f in free:
        v=[0]*size
        v[f]=1
        for k,j in enumerate(pivots):
            v[j]=-A[k][f]%p
        assert all(sum(x*y for x,y in zip(row,v))%p==0 for row in rows)
        basis.append(v)
    return basis,pivots

formal=[]
p=157
idx=list(range(1,p-1,2))
pos={i:j for j,i in enumerate(idx)}
for r,target in ((62,47),(110,95)):
    rows=[[(1+pow(a,p-i,p)-pow(2,p-i,p))*(1-pow(2,p-r+i,p))*(1-pow(a-1,p-r+i,p))%p
           for i in idx] for a in range(4,p,2)]
    for i in idx:
        row=[0]*len(idx)
        row[pos[i]]+=1
        row[pos[(r-i)%(p-1)]]+=1
        rows.append(row)
    basis,pivots=nullspace(rows,p,len(idx))
    assert len(basis)==1 and len(pivots)==77
    assert basis[0][pos[target]]!=0
    assert basis[0][pos[p-r]]==0
    formal.append(dict(p=p,irregular_weight=r,odd_indices=idx,rank=len(pivots),
                       nullspace_basis=basis,pivot_columns=pivots,
                       target_index=target,target_value=basis[0][pos[target]],
                       own_unramified_value=basis[0][pos[p-r]],
                       actual_pairing_scalar_determined=False,
                       relation_matrix_sha256=hashlib.sha256(json.dumps(rows).encode()).hexdigest()))

names=['GLOBAL_CUP_CONSTRAINT_FROM_FERMAT_STATE.md','global_cup_state_checks.py',
       'HISTORICAL_DESCENT_CONDITIONAL.md','SUPPORT_CLASS_INVARIANT.md',
       'SECOND_CASE_PAIR_COLLISION.md','stabilizer_subfield_checks.py']
report=dict(scope='Written global necessary cup constraint relative to explicit ideal formula; not universal injectivity',
            cyclotomic_identities=identities,norm_identities=norms,divisor_patterns=divisors,
            formal_p157_pairings=formal,p157_eta3_character_142_factor=(pow(3,142,157)-1)%157,
            actual_global_cup_values_computed=False,p157_base_index_proved_by_this_script=False,
            cup_detection_for_all_primes_proved=False,
            sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'global_cup_state_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(cyclotomic_pairs=len(identities),norm_identities=len(norms),
                      divisor_patterns=len(divisors),formal_p157_nullities=[len(x['nullspace_basis']) for x in formal],
                      target_values=[x['target_value'] for x in formal],actual_cup_values_computed=False)))

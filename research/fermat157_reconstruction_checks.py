"""Independent finite certificates closing the missing p=157 second-case inputs."""
from pathlib import Path
from fractions import Fraction
from math import comb,isqrt
import hashlib
import json

ROOT=Path(__file__).resolve().parent
p=157
h=78
indices=list(range(2,h+1))
weights=list(range(2,p-1,2))

def prime(n):
    return n>1 and all(n%d for d in range(2,isqrt(n)+1))

def factors(n):
    return [d for d in range(2,n+1) if n%d==0 and prime(d)]

def reduce_rows(rows):
    A=[[x%p for x in row] for row in rows]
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
        A[k]=[x*z%p for x in A[k]]
        for t in range(k+1,len(A)):
            z=A[t][j]
            A[t]=[(x-z*y)%p for x,y in zip(A[t],A[k])]
        k+=1
    return k,selected

def determinant_mod(rows):
    A=[[x%p for x in row] for row in rows]
    out=1
    for j in range(len(A)):
        t=next((t for t in range(j,len(A)) if A[t][j]),None)
        if t is None:return 0
        if t!=j:
            A[j],A[t]=A[t],A[j]
            out=-out%p
        value=A[j][j]
        out=out*value%p
        inv=pow(value,-1,p)
        for t in range(j+1,len(A)):
            z=A[t][j]*inv%p
            A[t]=[(x-z*y)%p for x,y in zip(A[t],A[j])]
    return out

primes=[]
for q,g,z in ((1571,2,1024),(4397,2,3003)):
    assert prime(q)
    pf=factors(q-1)
    assert all(pow(g,(q-1)//r,q)!=1 for r in pf)
    e=(q-1)//p
    assert pow(g,e,q)==z and pow(z,p,q)==1 and z!=1
    dlog={pow(z,j,q):j for j in range(p)}
    assert len(dlog)==p
    H=sorted({pow(g,p*j,q) for j in range(e)})
    assert len(H)==e and not(set(H)&{(1-a)%q for a in H})
    rows=[]
    for b in range(1,h+1):
        t=pow(z,b,q)
        row=[]
        for a in indices:
            eta=pow(t,((1-a)*pow(2,-1,p))%p,q)*(1-pow(t,a,q))*pow(1-t,-1,q)%q
            row.append(dlog[pow(eta,e,q)])
        rows.append(row)
    D={k:sum(pow(a,-k,p)*d for a,d in zip(indices,rows[0]))%p for k in weights}
    for b,row in enumerate(rows,1):
        for k in weights:
            assert sum(pow(a,-k,p)*d for a,d in zip(indices,row))%p==pow(b,k,p)*D[k]%p
    rank,_=reduce_rows(rows)
    missing=[k for k in weights if D[k]==0]
    assert rank==len(weights)-len(missing)
    primes.append(dict(q=q,e=e,g=g,z=z,prime_trial_division_limit=isqrt(q),
                       generator_order_prime_divisors=pf,H=H,NC=True,
                       symbol_rows=rows,D_by_weight=D,missing_weights=missing,rank=rank))

assert primes[0]['missing_weights']==[94]
assert primes[1]['missing_weights']==[30,36,64]
assert primes[1]['D_by_weight'][94]==2
combined=primes[0]['symbol_rows']+[primes[1]['symbol_rows'][0]]
combined_rank,selected=reduce_rows(combined)
assert combined_rank==77
minor=[combined[i] for i in selected]
minor_det=determinant_mod(minor)
assert minor_det

Bn=[Fraction(1)]
for n in range(1,p-2):
    Bn.append(-sum(Fraction(comb(n+1,j))*Bn[j] for j in range(n))/Fraction(n+1))
irregular=[n for n in weights if Bn[n].numerator%p==0]
assert irregular==[62,110]
assert all(Bn[n].denominator%p for n in weights)
V=[[pow(a,-k,p) for a in indices] for k in weights]
assert reduce_rows(V)[0]==77
aux=[[sum(row[j]*pow(indices[j],-k,p) for j in range(77))%p for k in irregular]
     for row in primes[0]['symbol_rows'][:2]]
assert aux==[[4,99],[14,56]] and determinant_mod(aux)==94
eigenvalues={m:sum(pow(a,-m,p) for a in range(h+1,p))%p for m in range(1,p-1,2)}
zeros=[m for m,value in eigenvalues.items() if value==0]
assert zeros==[47,53,95,105]
n=max(r for r in range(p) if r*(r+1)<=p-1)
assert n==12 and len(zeros)<n

names=['FERMAT157_RECONSTRUCTION.md','fermat157_reconstruction_checks.py',
       'FIRST_CASE_ORBIT_RANK.md','FINITE_AUXILIARY_SPAN_CRITERION.md',
       'AUXILIARY_CHARACTER_COVERAGE.md','SECOND_CASE_CIRCULAR_RESIDUE_CRITERION.md',
       'SECOND_CASE_PAIR_COLLISION.md','REAL_REFLECTION_PRINCIPALIZATION.md']
report=dict(scope='p=157 only, both cases relative to explicit independent cyclotomic foundations',
            p=p,source_unit_indices=indices,primes=primes,
            combined_unit_rank=combined_rank,selected_row_indices=selected,
            unit_independence_minor=minor,minor_determinant_mod_p=minor_det,
            irregular_indices=irregular,
            Bernoulli_values={k:dict(numerator=Bn[k].numerator,denominator=Bn[k].denominator) for k in weights},
            auxiliary_W1_matrix=aux,auxiliary_W1_determinant=94,
            first_case_odd_eigenvalues=eigenvalues,first_case_zero_weights=zeros,
            first_case_orbit_rank_lower_bound=n,
            base_P_plus_proved_relative_to_unit_index_formula=True,
            second_case_inputs_verified=True,both_cases_closed_relative_foundations=True,
            actual_class_number_value_computed=False,global_cup_nonvanishing_used=False,
            all_exponents_proved=False,
            sha256={s:hashlib.sha256((ROOT/s).read_bytes()).hexdigest() for s in names})
(ROOT/'fermat157_reconstruction_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(unit_rank=combined_rank,unit_minor_determinant=minor_det,
                      J157=irregular,auxiliary_minor=aux,auxiliary_determinant=94,
                      first_case_bounds=[n,len(zeros)],p157_both_cases_relative_foundations=True,
                      all_exponents_proved=False)))

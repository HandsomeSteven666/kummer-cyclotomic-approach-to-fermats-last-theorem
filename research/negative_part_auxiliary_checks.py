"""Finite projector-certificate verification; synthetic depths are not field data."""
from fractions import Fraction
from itertools import product
from math import comb, factorial
from pathlib import Path
import hashlib
import json
from unit_log_saturation import left_inverse_mod_prime, scaled_left_inverse

ROOT=Path(__file__).resolve().parent


def mm(A,B,p):
    return [[sum(x*y for x,y in zip(row,col))%p for col in zip(*B)] for row in A]


def rref(A,p):
    A=[[x%p for x in row] for row in A]
    piv=[]
    k=0
    for j in range(len(A[0])):
        i=next((i for i in range(k,len(A)) if A[i][j]),None)
        if i is None:
            continue
        A[k],A[i]=A[i],A[k]
        inv=pow(A[k][j],-1,p)
        A[k]=[x*inv%p for x in A[k]]
        for i in range(len(A)):
            if i!=k:
                v=A[i][j]
                A[i]=[(x-v*y)%p for x,y in zip(A[i],A[k])]
        piv.append(j)
        k+=1
    return A,piv


def null(A,p):
    R,piv=rref(A,p)
    out=[]
    for j in range(len(A[0])):
        if j in piv:
            continue
        v=[0]*len(A[0])
        v[j]=1
        for i,c in enumerate(piv):
            v[c]=-R[i][j]%p
        out.append(v)
    return out


p=5
Pplus=[[1,0],[0,0]]
synthetic=[]
lift_count=0
for M,S,expected in [([[25,0],[0,25]],[[0,1]],True),
                     ([[25,0],[0,25]],[[1,1]],True),
                     ([[25,0],[0,25]],[[1,0]],False),
                     ([[25,0],[0,25]],[],False),
                     ([[25,0],[0,5]],[],True)]:
    basis=null(M+Pplus,p)
    d=len(basis)
    T=null([list(row) for row in zip(*M)],p)
    projected=[[sum(a*b for a,b in zip(row,v)) for v in basis] for row in M]
    assert all(x%p==0 for row in projected for x in row)
    divided=[[x//p%p for x in row] for row in projected]
    Delta=mm(T,divided,p)
    SK=[[sum(a*b for a,b in zip(row,v))%p for v in basis] for row in S]
    condition=len(rref(Delta+SK,p)[1])==d
    assert condition==expected
    N=M+[[p*x for x in row] for row in S]+[[p*x for x in row] for row in Pplus]
    cert=scaled_left_inverse(N,p)
    assert cert['success']==expected
    if expected:
        inverse=cert['scaled_left_inverse']
        assert mm(inverse,N,p*p)==[[p,0],[0,p]]
    remaining=set()
    whole_remaining=set()
    for f in product(range(p*p),repeat=2):
        lift_count+=1
        if not all(sum(a*b for a,b in zip(row,f))%(p*p)==0 for row in M):
            continue
        if not all(sum(a*b for a,b in zip(row,f))%p==0 for row in S):
            continue
        whole_remaining.add(tuple(x%p for x in f))
        if all(sum(a*b for a,b in zip(row,f))%p==0 for row in Pplus):
            remaining.add(tuple(x%p for x in f))
    assert (remaining=={(0,0)})==expected
    synthetic.append(dict(M=M,S=S,Pplus=Pplus,negative_kernel_basis=basis,
                          Delta_minus=Delta,restricted_symbols=SK,condition=condition,
                          remaining_negative_classes=sorted(remaining),
                          remaining_whole_V_classes=sorted(whole_remaining),
                          scaled_certificate=cert if expected else None,
                          scope='Synthetic log lattice and arbitrary symbol rows, not actual field or auxiliary primes'))
assert synthetic[0]['condition'] and len(synthetic[0]['remaining_whole_V_classes'])>1
assert synthetic[1]['condition'] and (1,4) in synthetic[1]['remaining_whole_V_classes']

# Genuine mod-37 circular-unit log, built only from low Bernoulli numbers.
p=37
h=(p-1)//2
r=h-1
B=[Fraction(1)]
for n in range(1,p):
    B.append(-sum(Fraction(comb(n+1,j))*B[j] for j in range(n))/Fraction(n+1))
indices=list(range(2,p-1,2))
M0=[]
for n in indices:
    q=-B[n]/(n*factorial(n))
    assert q.denominator%p
    coeff=q.numerator*pow(q.denominator,-1,p)%p
    M0.append([coeff*(pow(a,n,p)-1)%p for a in range(2,h+1)])
J=[[0]*r for _ in range(r)]
for col,b in enumerate(range(2,h+1)):
    label=6*b%p
    label=min(label,p-label)
    if label!=1:
        J[label-2][col]+=1
    J[6-2][col]-=1
J=[[x%p for x in row] for row in J]
I=[[int(i==j) for j in range(r)] for i in range(r)]
assert mm(J,J,p)==I
assert mm(M0,J,p)==[[pow(6,n,p)*x%p for x in row] for n,row in zip(indices,M0)]
Pplus=[[(I[i][j]+J[i][j])*pow(2,-1,p)%p for j in range(r)] for i in range(r)]
assert mm(Pplus,Pplus,p)==Pplus
assert len(rref(M0,p)[1])==16
assert null(M0+Pplus,p)==[]
inverse=left_inverse_mod_prime(M0+Pplus,p)
assert inverse is not None and mm(inverse,M0+Pplus,p)==I
W0=[row[:r] for row in inverse]
Y=[row[r:] for row in inverse]
identity=[[ (a+b)%p for a,b in zip(x,y)] for x,y in zip(mm(W0,M0,p),mm(Y,Pplus,p))]
assert identity==I
actual37=dict(p=p,indices=indices,involution_exponent=6,log_mod_p=M0,
              source_action=J,positive_projector=Pplus,W0=W0,Y=Y,
              identity='W0 M0 + Y Pplus = I mod 37',
              log_rank=16,stacked_rank=17,negative_shallow_kernel_dimension=0,
              reads_precision2_log_data=False)

names=['NEGATIVE_PART_AUXILIARY_CRITERION.md','negative_part_auxiliary_checks.py',
       'SIGN_SWAP_INVOLUTION_DESCENT.md','MIXED_DEPTH_RESIDUE_CRITERION.md',
       'SECOND_CASE_CIRCULAR_RESIDUE_CRITERION.md','AUXILIARY_CHARACTER_COVERAGE.md',
       'GLOBAL37_INPUTS.md','unit_log_saturation.py']
report=dict(scope='General theorem has explicit assumptions; finite synthetic lifting and genuine mod-p unit certificate only',
            synthetic_cases=synthetic,enumerated_lifts=lift_count,actual_mod_p_37=actual37,
            universal_negative_detection_proved=False,
            sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'negative_part_auxiliary_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(synthetic_cases=len(synthetic),enumerated_lifts=lift_count,
                      actual37_log_rank=16,actual37_stacked_rank=17,
                      precision2_log_data_read=False,universal_negative_detection_proved=False)))

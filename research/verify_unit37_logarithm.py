"""Independent lambda-basis recomputation of all 17 local unit logarithms."""
from pathlib import Path
from math import comb
from fractions import Fraction
import json,hashlib

root=Path(__file__).resolve().parent
c=json.loads((root/'unit37_logarithm_certificate.json').read_text(encoding='utf-8'))
p=37;mod=p**3;target=p*p;n=36
phi=[(-1)**k*comb(p,k+1) for k in range(p)]
one=[1]+[0]*35


def reduce(poly):
    r=[x%mod for x in poly]+[0]*max(0,n-len(poly))
    for k in range(len(r)-1,n-1,-1):
        value=r[k]
        for j in range(n+1):r[k-n+j]=(r[k-n+j]-value*phi[j])%mod
    return r[:n]


def mul(a,b):
    out=[0]*71
    for i,x in enumerate(a):
        for j,y in enumerate(b):out[i+j]+=x*y
    return reduce(out)


def power(a,e):
    if e==0:return one[:]
    if e%2:return mul(power(a,e-1),a)
    half=power(a,e//2)
    return mul(half,half)


def transform(z,m):
    return [sum(z[i]*comb(i,k)*(-1)**k for i in range(k,36))%m for k in range(36)]


for col,a in enumerate(range(2,19)):
    e=((1-a)*19)%p
    eta=reduce([sum((-1)**k*comb(e+j,k) for j in range(a)) for k in range(e+a)])
    theta=power(eta,36)
    assert theta==transform(c['eta_powers_36_mod_p_cubed'][col],mod)
    x=theta[:];x[0]=(x[0]-1)%mod
    terms=[]
    for k in list(range(1,36))+[37]:
        # Recompute every power independently, rather than reuse a running power.
        xp=power(x,k)
        if k==37:
            assert all(v%target==0 for v in xp)
            term=[v//37 for v in xp]
        else:term=[v*pow(k,-1,target)%target for v in xp]
        terms.append([v if k%2 else -v for v in term])
    log=[sum(term[k] for term in terms)%target for k in range(36)]
    assert log==transform(c['logarithms_zeta_basis_mod_p_squared'][col],target)

# An independent rational inverse produces a small modular multiplication witness.
A=c['minor_matrix'];length=len(A)
aug=[[Fraction(x) for x in row]+[Fraction(int(i==j)) for j in range(length)] for i,row in enumerate(A)]
for k in range(length):
    pivot=next(i for i in range(k,length) if aug[i][k])
    aug[k],aug[pivot]=aug[pivot],aug[k]
    a=aug[k][k];aug[k]=[v/a for v in aug[k]]
    for i in range(length):
        if i!=k:
            a=aug[i][k]
            aug[i]=[v-a*w for v,w in zip(aug[i],aug[k])]
inverse=[[p*x for x in row[length:]] for row in aug]
W=[]
for row in inverse:
    assert all(v.denominator%p for v in row)
    W.append([v.numerator*pow(v.denominator,-1,target)%target for v in row])
for i in range(length):
    for j in range(length):
        assert sum(W[i][k]*A[k][j] for k in range(length))%target==p*int(i==j)

result={'checked_at':'2026-11-05','independently_recomputed_logarithms':17,
        'working_modulus':mod,'logarithm_modulus':target,
        'lambda_ring_and_zeta_ring_agree':True,
        'matrix':A,'scaled_left_inverse':W,'scaled_inverse_product':'W*A = 37*I modulo 1369',
        'scope':'Exact finite checks; logarithm convergence, tail bound, unit-index and descent are paper proofs.',
        'sha256':{f:hashlib.sha256((root/f).read_bytes()).hexdigest() for f in ['unit37_logarithm_certificate.py','unit37_logarithm_certificate.json','verify_unit37_logarithm.py']}}
(root/'unit37_logarithm_verification.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
print('All 17 logarithms independently reproduced; W*M=37*I modulo 1369 verified.')

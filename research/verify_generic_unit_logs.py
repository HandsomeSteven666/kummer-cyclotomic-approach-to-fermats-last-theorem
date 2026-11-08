"""Independent lambda-ring check of the generic depth-two logarithm data.

Uses Phi_p(1-T)=T^(p-1)+p*H(T): three substitution rounds suffice mod p^3.
"""
from pathlib import Path
from math import comb
import json,hashlib
import numpy as np
from exact_cyclotomic_checks import bernoulli,determinant,rref_mod

root=Path(__file__).resolve().parent


def verify(p):
    c=json.loads((root/f'generic_unit_log_{p}.json').read_text(encoding='utf-8'))
    n=p-1;h=n//2;mod=p**3;target=p*p
    assert 2*n*(mod-1)**2<2**63
    phi=np.array([(-1)**k*comb(p,k+1)%mod for k in range(n)],dtype=np.int64)
    assert np.all(phi%p==0)
    replacement=(-phi)%mod
    one=np.zeros(n,dtype=np.int64);one[0]=1

    def reduce(raw):
        raw=np.array(raw,dtype=np.int64)%mod
        if len(raw)<n:raw=np.pad(raw,(0,n-len(raw)))
        for _ in range(3):
            if len(raw)<=n:return raw
            high=raw[n:]
            correction=np.convolve(replacement,high)%mod
            out=np.zeros(max(n,len(correction)),dtype=np.int64)
            out[:n]=raw[:n]
            out[:len(correction)]=(out[:len(correction)]+correction)%mod
            raw=out
        assert np.all(raw[n:]%mod==0)
        return raw[:n]

    def mul(a,b):return reduce(np.convolve(a,b))

    def power(a,e):
        if not e:return one.copy()
        if e%2:return mul(power(a,e-1),a)
        half=power(a,e//2)
        return mul(half,half)

    def transform(z,m):
        return [sum(int(z[i])*comb(i,k)*(-1)**k for i in range(k,n))%m for k in range(n)]

    for col,a in enumerate(range(2,h+1)):
        phase=((1-a)*pow(2,-1,p))%p
        eta=reduce([sum((-1)**k*comb(phase+j,k) for j in range(a))%mod
                    for k in range(phase+a)])
        theta=power(eta,p-1)
        assert theta.tolist()==transform(c['theta_mod_p_cubed'][col],mod)
        x=theta.copy();x[0]=(x[0]-1)%mod
        xp=one.copy();log=np.zeros(n,dtype=np.int64)
        for k in range(1,p+1):
            xp=mul(xp,x)
            if k==p-1:
                assert np.all(xp%target==0);continue
            if k==p:
                assert np.all(xp%target==0)
                term=xp//p
            else:term=(xp%target)*pow(k,-1,target)%target
            log=(log+(1 if k%2 else -1)*term)%target
        assert log.tolist()==transform(c['logarithms_zeta_basis'][col],target)
    W=c['saturation']['scaled_left_inverse'];M=c['full_log_matrix'];r=h-1
    _,pivots=rref_mod(M,p)
    assert len(pivots)==c['saturation']['rank_mod_p']
    for i in range(r):
        for j in range(r):
            # Plain integer arithmetic independently checks the NumPy matrix product.
            assert sum(W[i][k]*M[k][j] for k in range(h))%target==p*int(i==j)
    b=bernoulli(p-3)
    irregular=[k for k in range(2,p-2,2) if b[k].numerator%p==0]
    minor=M[1:]
    det=determinant(minor)
    assert det
    v=0
    while det%p==0:det//=p;v+=1
    return {'p':p,'independent_lambda_logarithms':h-1,'plain_integer_scaled_inverse_verified':True,
            'irregular_indices_from_exact_rational_recurrence':irregular,
            'integer_lift_square_minor_det_valuation':v,
            'smith_exponents_zero':c['saturation']['smith_exponents_zero'],
            'smith_exponents_one':c['saturation']['smith_exponents_one']}


if __name__=='__main__':
    old=json.loads((root/'unit37_logarithm_certificate.json').read_text(encoding='utf-8'))
    new=json.loads((root/'generic_unit_log_37.json').read_text(encoding='utf-8'))
    assert new['theta_mod_p_cubed']==old['eta_powers_36_mod_p_cubed']
    assert new['logarithms_zeta_basis']==old['logarithms_zeta_basis_mod_p_squared']
    assert new['logarithms_kappa_basis']==old['logarithms_kappa_basis_mod_p_squared']
    results=[verify(p) for p in [37,157]]
    files=['generic_unit_log_certificate.py','unit_log_saturation.py','verify_generic_unit_logs.py',
           'generic_unit_log_37.json','generic_unit_log_157.json']
    report={'scope':'Two explicit prime examples for the uniform saturation criterion; not an all-prime theorem or a complete FLT certificate for 157.',
            'cases':results,'sha256':{f:hashlib.sha256((root/f).read_bytes()).hexdigest() for f in files}}
    (root/'generic_unit_log_verification.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(results))

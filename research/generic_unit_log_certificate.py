"""Uniform exact depth-two cyclotomic unit logarithms for a specified prime.

Finite examples diagnose the general saturation criterion; no prime sweep is used.
"""
from pathlib import Path
from math import comb,isqrt
import argparse,json
import numpy as np
from unit_log_saturation import scaled_left_inverse


def inverse_mod(matrix,p,modulus):
    n=len(matrix)
    a=[row[:]+[int(i==j) for j in range(n)] for i,row in enumerate(matrix)]
    for k in range(n):
        pivot=next(i for i in range(k,n) if a[i][k]%p)
        a[k],a[pivot]=a[pivot],a[k]
        inv=pow(a[k][k],-1,modulus)
        a[k]=[x*inv%modulus for x in a[k]]
        for i in range(n):
            if i!=k:
                factor=a[i][k]
                a[i]=[(x-factor*y)%modulus for x,y in zip(a[i],a[k])]
    return [row[n:] for row in a]


def make(p):
    assert p>=5 and all(p%d for d in range(2,isqrt(p)+1))
    n=p-1;h=n//2;mod=p**3;target=p*p
    bound=2*n*(mod-1)**2
    assert bound<2**63,'Convolution int64 bound exceeded; use big-integer implementation.'
    one=np.zeros(n,dtype=np.int64);one[0]=1

    def mul(a,b):
        raw=np.convolve(a,b)
        cycle=np.zeros(p,dtype=np.int64)
        cycle[:p]=raw[:p]
        cycle[:len(raw)-p]+=raw[p:]
        cycle%=mod
        return (cycle[:n]-cycle[n])%mod

    def power(a,e):
        out=one.copy()
        while e:
            if e&1:out=mul(out,a)
            a=mul(a,a);e//=2
        return out

    def transform(a,m=target):
        return [sum(int(a[i])*comb(i,k)*(-1)**k for i in range(k,n))%m for k in range(n)]

    theta=[];logs_zeta=[]
    for a in range(2,h+1):
        phase=((1-a)*pow(2,-1,p))%p
        eta=np.zeros(n,dtype=np.int64)
        for j in range(a):
            idx=(phase+j)%p
            if idx==n:eta=(eta-1)%mod
            else:eta[idx]=(eta[idx]+1)%mod
        th=power(eta,p-1);theta.append(th.tolist())
        x=th.copy();x[0]=(x[0]-1)%mod
        xl=transform(x,mod)
        assert xl[0]%p==xl[1]%p==0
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
        logs_zeta.append(log.tolist())
    kappa=np.array([3,0]+[1]*(n-2),dtype=np.int64)
    basis_zeta=[one.copy()]
    for _ in range(1,h):basis_zeta.append(mul(basis_zeta[-1],kappa))
    basis=[transform(v) for v in basis_zeta]
    even=[[basis[j][2*i] for j in range(h)] for i in range(h)]
    inverse=inverse_mod(even,p,target)
    coeffs=[]
    for log in logs_zeta:
        lamb=transform(log)
        values=[lamb[2*i] for i in range(h)]
        coeff=[sum(x*y for x,y in zip(row,values))%target for row in inverse]
        assert [sum(coeff[j]*basis[j][i] for j in range(h))%target for i in range(n)]==lamb
        coeffs.append(coeff)
    matrix=[[coeffs[j][i] for j in range(h-1)] for i in range(h)]
    saturation=scaled_left_inverse(matrix,p)
    return {'p':p,'real_degree':h,'unit_rank':h-1,'working_modulus':mod,
            'logarithm_modulus':target,'integer_convolution_bound':bound,
            'theta_mod_p_cubed':theta,'logarithms_zeta_basis':logs_zeta,
            'logarithms_kappa_basis':coeffs,'full_log_matrix':matrix,
            'saturation':saturation,'scope':'Finite unit-log data and saturation witness for one prime; unit-index and class-number hypotheses require separate evidence.'}


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--p',type=int,required=True)
    args=parser.parse_args();out=make(args.p)
    root=Path(__file__).resolve().parent
    (root/f'generic_unit_log_{args.p}.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'p':args.p,'unit_rank':out['unit_rank'],
                      'saturation':{k:v for k,v in out['saturation'].items()
                                    if k not in ['scaled_left_inverse','second_level_block']}}))

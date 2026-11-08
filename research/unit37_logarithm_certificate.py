"""Exact local logarithm certificate for the deep real-unit premise at p=37.

Work modulo 37^3 for the exceptional denominator-37 logarithm term;
all reported logarithms are modulo 37^2. No floating point arithmetic.
"""
from pathlib import Path
from math import comb
import json
from exact_cyclotomic_checks import determinant, determinant_by_fractions

p=37;n=36;mod=p**3;target=p*p
one=[1]+[0]*35


def mul(a,b):
    out=[0]*71
    for i,x in enumerate(a):
        for j,y in enumerate(b):out[i+j]+=x*y
    for k in range(70,35,-1):
        value=out[k]%mod
        for j in range(k-36,k+1):out[j]-=value
    return [x%mod for x in out[:36]]


def power(a,e):
    out=one[:]
    while e:
        if e&1:out=mul(out,a)
        a=mul(a,a);e//=2
    return out


def transform(a,m=target):
    return [sum(a[i]*comb(i,k)*(-1)**k for i in range(k,36))%m
            for k in range(36)]


def inverse(matrix,m):
    n=len(matrix)
    a=[row[:]+[int(i==j) for j in range(n)] for i,row in enumerate(matrix)]
    for col in range(n):
        k=next(k for k in range(col,n) if a[k][col]%p)
        a[col],a[k]=a[k],a[col]
        inv=pow(a[col][col],-1,m)
        a[col]=[x*inv%m for x in a[col]]
        for k in range(n):
            if k!=col:
                factor=a[k][col]
                a[k]=[(x-factor*y)%m for x,y in zip(a[k],a[col])]
    return [row[n:] for row in a]


eta=[];theta=[];log_zeta=[];exceptional=[]
for a in range(2,19):
    e=((1-a)*19)%p
    z=[0]*36
    for j in range(a):
        idx=(e+j)%37
        if idx==36:z=[(x-1)%mod for x in z]
        else:z[idx]=(z[idx]+1)%mod
    eta.append(z)
    th=power(z,36);theta.append(th)
    x=th[:];x[0]=(x[0]-1)%mod
    xl=transform(x,mod)
    assert xl[0]%37==xl[1]%37==0
    xp=one[:];lg=[0]*36
    for k in range(1,38):
        xp=mul(xp,x)
        if k==36:
            assert all(v%target==0 for v in xp)
            continue
        if k==37:
            assert all(v%target==0 for v in xp)
            term=[v//37 for v in xp]
            exceptional.append(term)
        else:
            inv=pow(k,-1,target)
            term=[v*inv%target for v in xp]
        sign=1 if k%2 else -1
        lg=[(u+sign*v)%target for u,v in zip(lg,term)]
    log_zeta.append(lg)

# kappa=2-zeta-zeta^-1 = 3+zeta^2+...+zeta^35.
kappa=[3,0]+[1]*34
basis_zeta=[one]
for i in range(1,18):basis_zeta.append(mul(basis_zeta[-1],kappa))
basis=[transform(b) for b in basis_zeta]
even_rows=[[basis[j][2*i] for j in range(18)] for i in range(18)]
inv=inverse(even_rows,target)
logs=[]
for z in log_zeta:
    lamb=transform(z)
    even=[lamb[2*i] for i in range(18)]
    coeff=[sum(x*y for x,y in zip(row,even))%target for row in inv]
    reconstructed=[sum(coeff[j]*basis[j][i] for j in range(18))%target for i in range(36)]
    assert reconstructed==lamb
    logs.append(coeff)
matrix=[[logs[j][i] for j in range(17)] for i in range(1,18)]
det=determinant(matrix)
assert determinant_by_fractions(matrix)==det
residue=det%target
assert residue%37==0 and residue!=0
result={'scope':'Finite p-adic logarithm data. Analytic truncation and unit-index deductions are proved in the accompanying document.',
        'p':37,'working_modulus':mod,'logarithm_modulus':target,
        'eta_powers_36_mod_p_cubed':theta,
        'exceptional_x_power_37_div_37_mod_p_squared':exceptional,
        'logarithms_zeta_basis_mod_p_squared':log_zeta,
        'logarithms_kappa_basis_mod_p_squared':logs,
        'kappa_basis_lambda_coefficients':basis,
        'even_coefficient_basis_matrix':even_rows,
        'even_coefficient_basis_inverse':inv,
        'minor_rows_kappa_powers':list(range(1,18)),
        'minor_matrix':matrix,'integer_determinant':det,
        'determinant_mod_p_squared':residue,
        'determinant_div_p_mod_p':residue//p,
        'deduced_determinant_p_adic_valuation':1}
root=Path(__file__).resolve().parent
(root/'unit37_logarithm_certificate.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
print(f'17x17 log minor determinant modulo 37^2: {residue} = 37*{residue//37}; valuation exactly 1.')

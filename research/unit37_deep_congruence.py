"""Independently compute u modulo 37^2 in zeta and lambda bases."""
from pathlib import Path
from math import comb
import json

root=Path(__file__).resolve().parent
cert=json.loads((root/'unit37_counterexample.json').read_text(encoding='utf-8'))
p=37; modulus=p*p; n=36
one=[1]+[0]*35
phi_zeta=[1]*37
phi_lambda=[(-1)**k*comb(37,k+1) for k in range(37)]
assert phi_lambda[-1]==1


def reduce(poly,phi):
    r=[x%modulus for x in poly]+[0]*max(0,36-len(poly))
    for k in range(len(r)-1,35,-1):
        value=r[k]
        for j in range(37):r[k-36+j]=(r[k-36+j]-value*phi[j])%modulus
    return r[:36]


def mul(a,b,phi):
    r=[0]*71
    for i,x in enumerate(a):
        for j,y in enumerate(b):r[i+j]+=x*y
    return reduce(r,phi)


def power(a,e,phi):
    r=one[:]
    while e:
        if e&1:r=mul(r,a,phi)
        a=mul(a,a,phi);e//=2
    return r


def transform(zeta):
    return [sum(zeta[i]*comb(i,k)*(-1)**k for i in range(k,36))%modulus
            for k in range(36)]


u0z=one[:];u0l=one[:]
for a,e,v in zip(cert['a_values'],cert['eta_phases'],cert['exponents_u0']):
    z=[0]*36
    for j in range(a):
        idx=(e+j)%37
        if idx==36:z=[(x-1)%modulus for x in z]
        else:z[idx]=(z[idx]+1)%modulus
    # Independent construction: integer (1-T)^(e+j), reduced by Phi_37(1-T).
    ell=reduce([sum((-1)**k*comb(e+j,k) for j in range(a))
                for k in range(e+a)],phi_lambda)
    assert ell==transform(z)
    u0z=mul(u0z,power(z,v,phi_zeta),phi_zeta)
    u0l=mul(u0l,power(ell,v,phi_lambda),phi_lambda)
assert u0l==transform(u0z)
uz=power(u0z,36,phi_zeta)
ul=power(u0l,36,phi_lambda)
assert ul==transform(uz)
diff=ul[:];diff[0]=(diff[0]-1)%modulus
assert all(x%p==0 for x in diff)
quotient=[x//p for x in diff]
d=next(i for i,x in enumerate(quotient) if x)
assert d==2 and quotient[d]==25
result={'modulus':modulus,'cyclotomic_basis_u':uz,'lambda_basis_u':ul,
        'lambda_basis_u_minus_one_div_37_mod_37':quotient,
        'first_nonzero_degree':d,'deduced_lambda_valuation_u_minus_one':36+d,
        'independent_zeta_and_lambda_ring_computations_agree':True,
        'scope':'Exact quotient ring modulo 37^2; not Lean checked. Valuation inference uses (37)=(lambda)^36.'}
(root/'unit37_deep_congruence.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
print('Both quotient-ring computations agree: v_lambda(u-1)=38, leading quotient coefficient=25.')

"""Exact truncated-log and class-recurrence checks; no Fermat solution search."""
from pathlib import Path
from math import factorial
import json,hashlib
import sympy as s
from first_case_log_checks import log_one

root=Path(__file__).resolve().parent


def eta_log(p,a):
    phase=((1-a)*pow(2,-1,p))%p
    eta=[sum(pow(phase+j,k,p) for j in range(a))*pow(factorial(k),-1,p)%p
         for k in range(5)]
    normalized=[v*pow(a,-1,p)%p for v in eta]
    return [(p-1)*v%p for v in log_one(normalized,p)]


cases=[]
for p in [7,13,37,157]:
    h=(p-1)//2
    weights=[-4-2*int(a==2)+int(a==3) for a in range(2,h+1)]
    logs=[eta_log(p,a) for a in range(2,h+1)]
    actual=[sum(e*row[k] for e,row in zip(weights,logs))%p for k in range(5)]
    expected=[0,0,0,0,pow(60,-1,p)]
    assert actual==expected
    for k in [2,4]:assert sum(pow(a,k,p) for a in range(1,h+1))%p==0
    cross=None
    if p in [37,157]:
        cert=json.loads((root/f'generic_unit_log_{p}.json').read_text(encoding='utf-8'))
        poly=[sum(e*row[i] for e,row in zip(weights,cert['logarithms_zeta_basis']))%p
              for i in range(p-1)]
        cross=[sum(poly[i]*pow(i,k,p) for i in range(p-1))*pow(factorial(k),-1,p)%p
               for k in range(5)]
        assert cross==actual
    cases.append({'p':p,'Omega_exponents_eta_2_through_eta_h':weights,
                  'log_Omega_S_coefficients_through_4':actual,
                  'coefficient_S4_inverse_60':expected[-1],
                  'complete_local_log_crosscheck':cross})

d,e,y,q,a,u,h,p,t=s.symbols('d e y q a u h p t')
identities={
    'affine_class_transition':a+2*e-2*(d+e-y)-(2*y+a-2*d),
    'class_balance_mod_p':y-d-e-(p-1)*(d+e-y)-p*(y-d-e),
    'geometric_class_iteration':2*(u-1)+1-(2*u-1),
    'initial_high_factor_exponent':p*(h*t)-h-h*(p*t-1)
}
checks={k:str(s.expand(v)) for k,v in identities.items()}
assert all(v=='0' for v in checks.values())
Z=s.symbols('Z');phi=s.cyclotomic_poly(5,Z)
eta2=Z**2+Z**3;eta3=Z**4*(1+Z+Z**2)
assert s.rem(eta2+eta3,phi,Z)==0
report={'scope':'Finite checks of uniform paper identities, not complete FLT or an assertion of original historical states.',
        'cases':cases,'symbolic_identities':checks,
        'p5_exception':'eta_3=-eta_2, so Omega=eta_2^(-5)',
        'sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
(root/'unit_class_dynamics_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print('Four prime quartic-log checks, two complete-log crosschecks, four class identities and p=5 exception verified.')

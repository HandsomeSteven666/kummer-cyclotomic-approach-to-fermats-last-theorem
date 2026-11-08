"""Exact symbolic checks of the algebra in the conditional historical descent.

Not a verification of class field theory, unit hypotheses, or complete FLT.
"""
from pathlib import Path
import hashlib,json
import sympy as s

A,B,z,t,r,rbar,T,h,m,d,p=s.symbols('A B z t r rbar T h m d p')
beta=lambda a:(A+a*B)/(1-a)
q=(r-z*rbar)/(1-z)
qbar=(rbar-r/z)/(1-1/z)
Q0=A*A+2*A*B+B*B
Q1=A*A+T*A*B+B*B
Q2=A*A+(T*T-2)*A*B+B*B
identities={
    'normalized_factor_difference':beta(t)-beta(1/t)-(A+B)*(1+t)/(1-t),
    'pair_linear_elimination':(A+t*B)+t*(A+B/t)-(1+t)*(A+B),
    'post_pair_quotient_is_real':q-qbar,
    'post_pair_quotient_minus_root':q-r-z*(r-rbar)/(1-z),
    'two_linear_factors_close':beta(z)-beta(z*z)-z*(A+B)/(1-z*z),
    'three_quadratic_elimination':(T+1)*Q0-(T+2)*Q1+Q2,
    'trace_difference_unit':(T-(T*T-2))-(2-T)*(T+1),
    'trace_two_unit':(2-(T*T-2))-(2-T)*(T+2),
    'first_trace_unit':(z+1/z+1)-(1+z+z*z)/z,
    'second_trace_unit':(z+1/z+2)-(1+z)**2/z,
    'high_even_exponent':(2*((2*h+1)*m-h))-((2*m-1)*(2*h+1)+1),
    'pair_difference_exponent':(2*((2*h+1)*m-h)-1)-(2*m-1)*(2*h+1),
    'high_factor_after_preparation':((2*m-1)*p-(p-1))-((2*m-2)*p+1),
    'lifting_depth_difference':(p*d-d-(p-1))-(p-1)*(d-1),
    'two_lifts_depth':2+2*(p-1)-2*p,
    'square_high_factor_exponent':2*((2*h+1)*m-h)-((2*m-1)*(2*h+1)+1)
}
results={name:str(s.cancel(expression)) for name,expression in identities.items()}
assert all(value=='0' for value in results.values())
root=Path(__file__).resolve().parent
files=['REAL_REFLECTION_PRINCIPALIZATION.md','HISTORICAL_DESCENT_CONDITIONAL.md','historical_descent_checks.py']
report={'scope':'Exact rational-function and exponent identities only; not a full number-field or FLT formalization.',
        'sympy_version':s.__version__,'identities':results,
        'sha256':{f:hashlib.sha256((root/f).read_bytes()).hexdigest() for f in files}}
(root/'historical_descent_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(f'{len(results)} exact symbolic identities verified.')

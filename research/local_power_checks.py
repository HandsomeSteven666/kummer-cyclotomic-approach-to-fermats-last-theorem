"""Exact checks of local power levels, real traces, and second-case local models.

Local models are p-adic solutions represented at finite precision, not integer
counterexamples. No full FLT theorem is imported.
"""
from pathlib import Path
from math import comb
import json,hashlib
import sympy as s
from first_case_log_checks import inverse,log_one,mul as series_mul

root=Path(__file__).resolve().parent


def trace_case(p):
    T,X=s.symbols('T X');h=(p-1)//2
    prev=s.Integer(2);current=T;psi=1+T
    for _ in range(2,h+1):
        prev,current=current,s.expand(T*current-prev)
        psi+=current
    kappa=s.Poly(s.expand((-1)**h*psi.subs(T,2-X)),X)
    coefficients=[int(x) for x in kappa.all_coeffs()]
    assert coefficients[0]==1 and (-1)**h*coefficients[-1]==p
    traces=[h]
    for k in range(1,h):
        value=-sum(coefficients[j]*traces[k-j] for j in range(1,k))-k*coefficients[k]
        assert value==p*comb(2*k,k)//2
        traces.append(value)
    return {'p':p,'traces_kappa_powers_0_through_h_minus_1':traces,
            'formula_verified_by_newton_sums':True}


def vp(value,p):
    if value==0:return None
    count=0
    while value%p==0:value//=p;count+=1
    return count


def local_family(p,r):
    target=p*r+10;y=-1;z=p**r
    for m in range(p*r,target):
        f=1+y**p-z**p
        assert f%p**m==0
        t=-(f//p**m)*pow(pow(y,p-1,p),-1,p)%p
        y+=t*p**(m-1)
    assert (1+y**p-z**p)%p**target==0
    assert vp(y+1,p)==p*r-1
    normalized=(y+1)//p**(p*r-1)
    F=(1+y**p)//(1+y)
    assert F%p==0
    tests={name:pow(value,p-1,p*p)==1 for name,value in
           {'x':1,'y':y,'x_minus_z':1-z,'y_minus_z':y-z,
            'normalized_sum':normalized,'F_div_p':F//p}.items()}
    assert all(tests.values())==(r>=2)
    assert tests['x_minus_z']==tests['y_minus_z']==(r>=2)
    assert tests['normalized_sum'] and tests['F_div_p']
    return {'p':p,'r':r,'modulus_power':target,'y_integer_representative':y,
            'v_p_y_plus_one':p*r-1,'equation_mod_p_to_target':True,
            'local_pth_power_unit_tests':tests,
            'scope':'Finite precision of the proven Q_p family; y is not asserted to solve the integer equation.'}


def lambda_transform(poly,p,modulus):
    n=p-1
    return [sum(poly[i]*comb(i,k)*(-1)**k for i in range(k,n))%modulus for k in range(n)]


def lambda_valuation(poly,p,precision):
    vals=[(p-1)*vp(v,p)+i for i,v in enumerate(poly) if v]
    value=min(vals)
    assert value<(p-1)*precision
    return value


def unit37_example():
    p=37;mod=p**3;n=36
    base=json.loads((root/'unit37_deep_congruence.json').read_text(encoding='utf-8'))
    definition=json.loads((root/'unit37_counterexample.json').read_text(encoding='utf-8'))
    logs=json.loads((root/'generic_unit_log_37.json').read_text(encoding='utf-8'))
    u=base['cyclotomic_basis_u'];one=[1]+[0]*35
    def mul(a,b):
        values=[0]*71
        for i,x in enumerate(a):
            for j,y in enumerate(b):values[i+j]+=x*y
        for k in range(70,35,-1):
            t=values[k]%mod
            for j in range(k-36,k+1):values[j]-=t
        return [v%mod for v in values[:36]]
    def power(a,e):
        out=one[:]
        while e:
            if e&1:out=mul(out,a)
            a=mul(a,a);e//=2
        return out
    v=power(u,p)
    # Raising to p makes any p^2 ambiguity in the base vanish modulo p^3.
    alternate=[(u[i]+p*p*(i+1))%mod for i in range(n)]
    assert power(alternate,p)==v
    diff=v[:];diff[0]=(diff[0]-1)%mod
    val_v=lambda_valuation(lambda_transform(diff,p,mod),p,3)
    exponents=[36*e for e in definition['exponents_u0']]
    log_u=[sum(e*row[i] for e,row in zip(exponents,logs['logarithms_zeta_basis']))%(p*p)
           for i in range(n)]
    val_log_u=lambda_valuation(lambda_transform(log_u,p,p*p),p,2)
    log_v=[p*x for x in log_u]
    val_log_v=lambda_valuation(lambda_transform(log_v,p,mod),p,3)
    assert val_log_u==38 and val_v==val_log_v==74
    return {'p':p,'unit_u_definition':'Previously certified u=u0^36, not a global 37th power',
            'v_definition':'v=u^37','v_zeta_basis_mod_37_cubed':v,
            'v_lambda_v_minus_one':val_v,'v_lambda_log_u':val_log_u,
            'v_lambda_log_v':val_log_v,'local_power_depth_u':1,'local_power_depth_v':2,
            'global_37th_root_of_v_is_u_and_is_not_a_global_37th_power':True,
            'independent_base_lift_check':True}


traces=[trace_case(p) for p in [5,7,11,37,157]]
models=[local_family(p,r) for p,r in [(5,1),(5,2),(7,2),(7,3),(11,2)]]
example=unit37_example()
eta2=[]
for p in [37,157]:
    logs=json.loads((root/f'generic_unit_log_{p}.json').read_text(encoding='utf-8'))
    value=lambda_valuation(lambda_transform(logs['logarithms_zeta_basis'][0],p,p*p),p,2)
    assert value==2
    eta2.append({'p':p,'v_lambda_log_eta2':value,
                 'deduced_v_lambda_log_eta2_to_p_power':p-1+2,
                 'deduced_v_lambda_log_eta2_to_p_squared_power':2*(p-1)+2})
norm_bounds=[]
for p,m in [(5,2),(7,2),(5,4),(7,6),(37,36)]:
    D=(2*m-2)*p;L0=D+p-1
    a=(L0+p-2)//(p-1)-2
    assert a>=2
    nu=1+p**a
    # mu_1=1, mu_2=nu, epsilon ratio=1: a sharp local approximation example.
    error=(pow(nu,p*p,p**(a+3))-1)%p**(a+3)
    assert vp(error,p)==a+2 and (a+2)*(p-1)>=L0
    norm_fermat=(pow(nu,((p-1)//2)*(p-1),p**(a+1))-1)%p**(a+1)
    assert vp(norm_fermat,p)==a
    norm_bounds.append({'p':p,'m':m,'norm_bound_exponent':a,
                        'lambda_error_depth':(a+2)*(p-1),
                        'scope':'Sharpness for the norm-and-approximation assumptions only, not a historical state.'})
norm_one_examples=[]
for p in [5,7,13,37,157]:
    phase=-pow(2,-1,p)%p
    eta=[2,(2*phase+1)%p,((phase*phase+(phase+1)**2)*pow(2,-1,p))%p]
    conjugate=[value*pow(2,i,p)%p for i,value in enumerate(eta)]
    ratio=series_mul(eta,inverse(conjugate,p),p)
    logarithm=[(p-1)*v%p for v in log_one(ratio,p)]
    assert logarithm==[0,0,3*pow(8,-1,p)%p]
    norm_one_examples.append({'p':p,'log_S2_eta2_over_sigma2_eta2':logarithm[2],
                               'absolute_norm_by_galois_permutation':1,
                               'local_pth_power':False})
report={'scope':'Exact finite arithmetic supporting the paper filtration and local model proofs; not integer Fermat counterexamples or full Lean verification.',
        'trace_checks':traces,'local_models':models,'unit37_root_depth_example':example,
        'eta2_power_towers':eta2,'prepared_norm_bound_examples':norm_bounds,
        'norm_one_nonlocal_power_examples':norm_one_examples,
        'sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
(root/'local_power_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print('Five trace cases, five local models, two eta2 logarithms and the 37 global-unit root-depth example verified.')

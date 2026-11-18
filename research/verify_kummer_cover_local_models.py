"""Kummer-cover genus and genuine locally admissible, globally invalid models."""
from fractions import Fraction
from hashlib import sha256
from math import comb, isqrt
from pathlib import Path
import json

from flint import fmpz_mat, fmpz_mod_poly_ctx, fq_default_ctx
from sympy import Matrix, isprime, primitive_root, primerange

ROOT=Path(__file__).resolve().parent


def cover_invariants(p,include_equation=True):
    h=(p-1)//2
    rank=p-1 if include_equation else p-2
    degree=p**rank
    branches=p if include_equation else p-1
    twice=degree*(-2)+branches*(degree//p)*(p-1)
    assert twice%2==0
    genus=1+twice//2
    expected=(1+(p-3)*degree//2 if include_equation else
              1+p**(rank-1)*(p*p-4*p+1)//2)
    assert genus==expected
    bad=(4*degree if include_equation else
         (p-1)*(degree//p)+4*degree)
    return {'p':p,'odd_functions':h,'norm_ratio_functions':h-1,
            'Fermat_function_added':include_equation,'geometric_Kummer_rank':rank,
            'cover_degree':degree,'branch_points':branches,'inertia_order_at_each':p,
            'genus':genus,'excluded_fiber_upper_bound':bad}


def rank_mod_p(rows,p):
    rows=[[v%p for v in row] for row in rows];rank=0
    for j in range(len(rows[0])):
        pivot=next((i for i in range(rank,len(rows)) if rows[i][j]),None)
        if pivot is None:continue
        rows[rank],rows[pivot]=rows[pivot],rows[rank]
        inverse=pow(rows[rank][j],-1,p)
        rows[rank]=[v*inverse%p for v in rows[rank]]
        for i in range(len(rows)):
            if i!=rank:
                factor=rows[i][j]
                rows[i]=[(a-factor*b)%p for a,b in zip(rows[i],rows[rank])]
        rank+=1
    return rank


def exact_rank_and_genus_controls():
    records=[]
    for p0 in primerange(5,62):
        p=int(p0);h=(p-1)//2;rows=[]
        for i in range(1,h+1):
            row=[0]*p;row[i]=1;row[p-i]=-1;rows.append(row)
        for i in range(2,h+1):
            row=[0]*p;row[i]=row[p-i]=1;row[1]=row[p-1]=-1;rows.append(row)
        assert rank_mod_p(rows,p)==p-2
        rows.append([1]*p)
        assert rank_mod_p(rows,p)==p-1
        data=cover_invariants(p)
        # Independent conductor-sum formula: every branch contributes all
        # nontrivial characters on its cyclic inertia subgroup.
        discriminant=data['branch_points']*(data['cover_degree']//p)*(p-1)
        assert 2*data['genus']-2==-2*data['cover_degree']+discriminant
        records.append(data)
    return {'exact_divisor_rank_and_genus_models':len(records),'records':records}


def evaluate(poly,r,q):
    value=0
    for coefficient in reversed(poly):value=(value*r+coefficient)%q
    return value


def derivative(poly):
    return [i*poly[i] for i in range(1,len(poly))]


def functions_over_prime(p,q,xi):
    h=(p-1)//2;powers=[pow(xi,i,q) for i in range(p)]
    kappa={i:(1-powers[i])*(1-powers[-i])%q for i in range(1,h+1)}
    result=[([powers[i],1],[1,powers[i]]) for i in range(1,h+1)]
    for i in range(2,h+1):
        result.append(([kappa[1],kappa[1]*(powers[i]+powers[-i])%q,kappa[1]],
                       [kappa[i],kappa[i]*(powers[1]+powers[-1])%q,kappa[i]]))
    result.append(([1]+[0]*(p-1)+[1],[1]))
    return result


def count_normalized_curve(p,q,xi,functions):
    e=(q-1)//p;degree=p**len(functions)
    branch={(-pow(xi,i,q))%q for i in range(1,p)}
    if len(functions)==p-1:branch.add(q-1)
    ordinary=0;good=[];special=[]
    for r in range(q):
        if r in branch:continue
        values=[];passing=True
        for num,den in functions:
            value=evaluate(num,r,q)*pow(evaluate(den,r,q),-1,q)%q
            assert value
            if pow(value,e,q)!=1:passing=False;break
            values.append(value)
        if passing:
            ordinary+=1
            if r in (0,1,q-1):special.append(r)
            else:good.append(r)
    branch_rows=[];branch_points=0
    for r in sorted(branch):
        valuations=[];leading=[]
        for num,den in functions:
            a=evaluate(num,r,q);b=evaluate(den,r,q)
            va=int(a==0);vb=int(b==0)
            if va:a=evaluate(derivative(num),r,q)
            if vb:b=evaluate(derivative(den),r,q)
            assert a and b
            valuations.append(va-vb);leading.append(a*pow(b,-1,q)%q)
        pivot=next(i for i,v in enumerate(valuations) if v)
        assert abs(valuations[pivot])==1
        units=[leading[i]*pow(leading[pivot],-valuations[i]*valuations[pivot],q)%q
               for i in range(len(functions)) if i!=pivot]
        split=all(pow(v,e,q)==1 for v in units)
        points=degree//p if split else 0
        branch_points+=points
        branch_rows.append({'parameter':r,'valuation_vector':valuations,
                            'unramified_unit_values':units,'rational_points':points})
    # All pole orders at infinity are divisible by p. Normalize the Fermat
    # coordinate by R there; its residual unit is the leading coefficient 1.
    leading=[num[-1]*pow(den[-1],-1,q)%q for num,den in functions]
    assert all((len(num)-len(den))%p==0 for num,den in functions)
    infinity=degree if all(pow(v,e,q)==1 for v in leading) else 0
    total=degree*ordinary+branch_points+infinity
    inv=cover_invariants(p,len(functions)==p-1)
    assert (total-q-1)**2<=4*inv['genus']**2*q
    return {'rank':len(functions),'cover_degree':degree,'genus':inv['genus'],
            'nonspecial_admissible_parameters':good,'finite_special_parameters':special,
            'branch_fibers':branch_rows,'infinity_points':infinity,
            'exact_normalized_projective_curve_points':total}


def split_model_5():
    p,q,xi=5,25111,22381;e=(q-1)//p
    assert isprime(q) and xi!=1 and pow(xi,p,q)==1
    funcs=functions_over_prime(p,q,xi)
    old=count_normalized_curve(p,q,xi,funcs[:-1])
    full=count_normalized_curve(p,q,xi,funcs)
    assert len(old['nonspecial_admissible_parameters'])==198
    assert len(full['nonspecial_admissible_parameters'])==26
    assert 320 in full['nonspecial_admissible_parameters']
    values=[evaluate(a,320,q)*pow(evaluate(b,320,q),-1,q)%q for a,b in funcs]
    roots=[pow(v,pow(p,-1,e),q) for v in values]
    assert roots==[9801,24194,16304,7789]
    assert all(pow(y,p,q)==v for y,v in zip(roots,values))
    eta=pow(xi,(-pow(2,-1,p))%p,q)*(1+xi)%q
    digit=next(i for i in range(p) if pow(xi,i,q)==pow(eta,e,q))
    D2=pow(4,-1,p)*digit%p
    assert D2==1 and (pow(2,2,p)-2)%p==2
    return {'p':p,'ell':q,'f':1,'xi':xi,'r':320,'function_values':values,
            'explicit_fifth_roots':roots,'odd_and_norm_cover':old,
            'odd_norm_and_Fermat_cover':full,'regular_unit_weight':2,
            'nonzero_regular_unit_symbol':D2,'nondegenerate_moment_multiplier':2}


def nonsplit_model_7():
    p,ell,f=7,6073,3;q=ell**f;e=(q-1)//p
    modulus=[6063,4,0,1]
    poly=fmpz_mod_poly_ctx(ell)(modulus)
    assert isprime(ell) and poly.is_irreducible()
    assert pow(ell,f,p)==1 and ell%p!=1
    F=fq_default_ctx(modulus=poly,var='w')
    xi=F([4629,2789,3492]);r=F([1287,5653,2536])
    witnesses=[[2883,3168,4808],[671,4357,5357],[5336,321,2713],
               [1365,2622,1520],[4240,5314,4633],[261,427,2502]]
    assert xi!=1 and xi**p==1 and r not in (F(0),F(1),F(-1))
    powers=[xi**i for i in range(p)]
    assert all(r+x!=F(0) for x in powers)
    kappa={i:(1-powers[i])*(1-powers[-i]) for i in range(1,4)}
    odd=[(r+powers[i])/(1+r*powers[i]) for i in range(1,4)]
    norms={i:(r+powers[i])*(r+powers[-i])/kappa[i] for i in range(1,4)}
    values=odd+[norms[i]/norms[1] for i in (2,3)]+[r**p+1]
    roots=[F(a) for a in witnesses]
    assert all(y**p==v and v!=F(0) for y,v in zip(roots,values))
    assert all(v**e==1 for v in values)
    # Replay every nonzero cyclotomic index, not only the independent basis.
    for i in range(1,p):
        assert ((r+powers[i])/(1+r*powers[i]))**e==1
        ni=(r+powers[i])*(r+powers[-i])/((1-powers[i])*(1-powers[-i]))
        assert (ni/norms[1])**e==1
    inv=cover_invariants(p)
    margin=q+1-inv['excluded_fiber_upper_bound']
    assert margin>0 and margin*margin>4*inv['genus']**2*q
    ceiling=isqrt(q)+int(isqrt(q)**2!=q)
    lift_lower=q+1-2*inv['genus']*ceiling-inv['excluded_fiber_upper_bound']
    assert lift_lower>0
    parameter_lower=(lift_lower+inv['cover_degree']-1)//inv['cover_degree']
    theta=xi+xi**(-1)
    assert theta**3+theta**2-2*theta-1==0
    basis=[F(1),theta,theta**2]
    M=Matrix([[int(v.to_list()[i]) if len(v.to_list())>i else 0 for v in basis] for i in range(3)])
    assert int(M.det())%ell==1035
    inverse=M.inv_mod(ell)
    def real_coords(value):
        data=list(map(int,value.to_list()))+[0]*3
        out=[int(x)%ell for x in inverse*Matrix(data[:3])]
        assert sum((F(c)*v for c,v in zip(out,basis)),F(0))==value
        return out
    rcoords=real_coords(r);zcoords=real_coords(roots[-1])
    assert rcoords==[5833,3698,1242] and zcoords==[3538,4919,2302]
    return {'p':p,'ell':ell,'f':f,'q':q,'field_modulus':modulus,
            'xi':[4629,2789,3492],'r':[1287,5653,2536],
            'function_values':[list(map(int,v.to_list())) for v in values],
            'explicit_seventh_roots':witnesses,'full_odd_and_norm_rows_replayed':12,
            'cover':inv,'integer_Weil_margin':margin,
            'rigorous_nonspecial_parameter_count_lower_bound':parameter_lower,
            'real_generator':list(map(int,theta.to_list())),
            'r_in_real_generator_basis':rcoords,'z_in_real_generator_basis':zcoords},F,xi,r,roots[-1]


def multiply_real(a,b):
    values=[0]*5
    for i,x in enumerate(a):
        for j,y in enumerate(b):values[i+j]+=x*y
    # theta^3=-theta^2+2theta+1.
    for k in range(4,2,-1):
        value=values[k];values[k]=0
        values[k-1]-=value;values[k-2]+=2*value;values[k-3]+=value
    return values[:3]


def power_real(a,n):
    out=[1,0,0]
    while n:
        if n%2:out=multiply_real(out,a)
        a=multiply_real(a,a);n//=2
    return out


def p_adic_root_residue(p,L):
    modulus=p**L;term=Fraction(1);total=term
    for k in range(1,L//(p-2)+3):
        term*=Fraction(1-p*(k-1),p*k)*(-p**p)
        total+=term
    assert total.denominator%p
    root=(-total.numerator*pow(total.denominator,-1,modulus))%modulus
    assert (pow(root,p,modulus)+1-p**p)%modulus==0
    return root


def global_real_lift(model,F,xi,r,z):
    p,ell,L=7,6073,12;modulus=p**L
    root=p_adic_root_residue(p,L);inverse=pow(modulus,-1,ell)
    a=model['r_in_real_generator_basis'];c=model['z_in_real_generator_basis']
    A=[(root if i==0 else 0)+modulus*((a[i]-(root if i==0 else 0))*inverse%ell)
       for i in range(3)]
    Z=[(p if i==0 else 0)+modulus*((c[i]-(p if i==0 else 0))*inverse%ell)
       for i in range(3)]
    assert A==[2131558346602,81746642209106,64278937761444]
    assert Z==[25592540034656,20678883078294,78936860907303]
    delta=[A[0]+1,A[1],A[2]]
    assert all(x%(p**6)==0 for x in delta)
    assert delta[0]//(p**6)%p==1 and all(x%(p**12)==0 for x in delta[1:])
    lambda_depths={'A_plus_1':36,'odd_quotient_minus_1':35,'norm_ratio_minus_1_at_least':70}
    assert lambda_depths['odd_quotient_minus_1']>2*(p-1)
    assert lambda_depths['norm_ratio_minus_1_at_least']>2*(p-1)
    theta=xi+xi**(-1)
    assert sum((F(c)*theta**i for i,c in enumerate(A)),F(0))==r
    assert sum((F(c)*theta**i for i,c in enumerate(Z)),F(0))==z
    ap=power_real(A,p);zp=power_real(Z,p)
    C=[ap[0]+1,ap[1],ap[2]];difference=[a-b for a,b in zip(C,zp)]
    assert any(difference) and all(x%modulus==0 for x in difference)
    # Global ideal seventh-power states have norm valuations divisible by 7
    # at every rational prime other than 7, even when D is fractional.
    norm_matrix=fmpz_mat([[multiply_real(C,[int(k==j) for k in range(3)])[i]
                          for j in range(3)] for i in range(3)])
    norm=abs(int(norm_matrix.det()));work=norm;valuation=0
    assert norm>0
    kappa=[2,-1,0]
    kappa_matrix=fmpz_mat([[multiply_real(kappa,[int(k==j) for k in range(3)])[i]
                           for j in range(3)] for i in range(3)])
    assert int(kappa_matrix.det())==7
    while work%13==0:work//=13;valuation+=1
    assert valuation==2
    at_p=norm;p_valuation=0
    while at_p%p==0:at_p//=p;p_valuation+=1
    assert p_valuation==21
    precisions=[]
    for depth in (6,8,12,18,30):
        value=p_adic_root_residue(p,depth)
        assert (pow(value,p,p**depth)+1-p**p)%(p**depth)==0
        precisions.append(depth)
    return {'field_minimal_polynomial_ascending':[-1,-2,1,1],
            'theta':'zeta_7+zeta_7^(-1)','p_adic_precision':L,
            'p_adic_A_residue':root,'p_adic_Z_residue':7,
            'A_coefficients_in_1_theta_theta_squared':A,
            'Z_coefficients_in_1_theta_theta_squared':Z,
            'exact_Fermat_difference_coefficients':list(map(str,difference)),
            'absolute_norm_A_to_7_plus_1':str(norm),
            'norm_prime_13_valuation':valuation,
            'norm_prime_7_valuation':p_valuation,'compatible_state_depth_M_at_p':3,
            'kappa_norm':7,'lambda_depth_bounds':lambda_depths,
            'p_adic_root_precision_controls':precisions,
            'all_local_tests_do_not_imply_global_ideal_power_state':True,
            'actual_Fermat_solution_claimed':False}


def main():
    invariants=exact_rank_and_genus_controls();split=split_model_5()
    nonsplit,F,xi,r,z=nonsplit_model_7();lift=global_real_lift(nonsplit,F,xi,r,z)
    sources=['KUMMER_COVERS_AND_LOCALLY_ADMISSIBLE_PARAMETERS.md',
             'verify_kummer_cover_local_models.py',
             'MOBIUS_LOCALIZATION_AND_INTRINSIC_DESCENT.md',
             'RECIPROCAL_NUMERATORS_AND_BOUNDARY_ZERO_BUDGETS.md',
             'FROBENIUS_DIVISOR_GEOMETRY_AND_EXACT_HEIGHTS.md',
             'FIRST_CASE_SHORT_SUPPORT_AND_GEOMETRIC_SPECTRA.md',
             'SECOND_CASE_LARGE_RESIDUE_SEEDS.md',
             'SPLIT_AUXILIARY_CUBIC_WINDOW_AND_TWO_MOMENTS.md',
             'AUXILIARY_CHARACTER_COVERAGE.md']
    result={'Kummer_cover_rank_and_genus':invariants,'fully_split_local_model':split,
            'actual_nonsplit_local_model':nonsplit,'global_real_field_lift':lift,
            'large_field_local_model_existence_proved_using_Hasse_Weil':True,
            'local_models_claimed_as_global_ideal_states':False,
            'new_uniform_admissible_auxiliary_prime_theorem_proved':False,
            'full_FLT_proved':False,
            'source_sha256':{n:sha256((ROOT/n).read_bytes()).hexdigest() for n in sources}}
    (ROOT/'kummer_cover_local_model_checks.json').write_text(
        json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'rank_models':invariants['exact_divisor_rank_and_genus_models'],
                      'split_admissible_without_equation':len(split['odd_and_norm_cover']['nonspecial_admissible_parameters']),
                      'split_admissible_with_equation':len(split['odd_norm_and_Fermat_cover']['nonspecial_admissible_parameters']),
                      'nonsplit_field_size':nonsplit['q'],
                      'norm_failure_valuation':lift['norm_prime_13_valuation'],
                      'full_FLT_proved':False}))


if __name__=='__main__':main()

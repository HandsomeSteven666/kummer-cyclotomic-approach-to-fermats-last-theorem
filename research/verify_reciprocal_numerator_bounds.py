"""Exact nonzero-zero counts for reciprocal Frobenius rational functions."""
from hashlib import sha256
from pathlib import Path
import json

from flint import fq_default_ctx, fq_default_poly_ctx
from sympy import divisors, factorint, totient

from verify_frobenius_divisor_geometry import primitive_terms, divisor_vector, exact_divisor
from verify_frobenius_exponent_lattice import centered, budget_obstructions
from verify_odd_residue_support_descent import ResidueModel

ROOT=Path(__file__).resolve().parent


def reduced_pair(F,r,p,ell,f,n,a):
    P=fq_default_poly_ctx(F);T=P.gen();num=P.one();den=P.one()
    for j,m,c in primitive_terms(p,ell,f,n,a):
        parameter=r**(ell**j);K=abs(m);power=c*(1 if m>0 else -1)
        A=T**K+parameter;B=parameter*T**K+1
        if power<0:A,B=B,A
        num*=A**abs(power);den*=B**abs(power)
    common=num.gcd(den)
    return P,num//common,den//common


def boundary_formula(ell,M,terms,D):
    S=sum(c*(1 if m>0 else -1)*pow(ell,j,M) for j,m,c in terms)%M
    parity=sum(c*(1 if m>0 else -1) for j,m,c in terms)%2
    if ell==2:
        one=S==0
    elif M%2==0:
        one=(S+(M//2)*parity)%M==0
    else:
        one=parity==0 and S==0
    L=None
    for j,m,c in terms:
        power=1;unit=c
        while unit%ell==0:
            unit//=ell;power*=ell
        value=power*abs(m)
        L=value if L is None else min(L,value)
    assert L is not None
    t=L if one else 0
    return {'V_zero_equals_one':one,'boundary_order':t,
            'minimum_effective_exponent':L,
            'nonzero_finite_zero_budget':D-2*t}


def direct_check(F,r,p,ell,f,n,a,M,expected=None):
    P,num,den=reduced_pair(F,r,p,ell,f,n,a)
    D=int(max(num.degree(),den.degree()))
    assert num.degree()==den.degree()==D
    numerator=num-den
    assert numerator.degree()>=0 and num(F(1))==den(F(1))!=F(0)
    order=0
    while numerator[order]==F(0):order+=1
    at_infinity=D-int(numerator.degree())
    assert order==at_infinity
    star_num=P([num[D-i] for i in range(D+1)])
    star_den=P([den[D-i] for i in range(D+1)])
    assert star_num*num==star_den*den
    terms=primitive_terms(p,ell,f,n,a)
    predicted=boundary_formula(ell,M,terms,D)
    assert predicted['V_zero_equals_one']==(num[0]==den[0])
    assert predicted['boundary_order']==order
    E=int(numerator.degree())-order
    assert E==predicted['nonzero_finite_zero_budget']>=1
    if expected is not None:assert E==expected
    return {'height':D,'numerator_degree':int(numerator.degree()),
            'zero_order':order,'infinity_order':at_infinity,
            'nonzero_zero_budget':E}


def complete_boundary_search_67():
    p,ell,f=67,29,3;N=ell**f-1;e=N//p
    old=json.loads((ROOT/'frobenius_divisor_geometry_checks.json').read_text(encoding='utf-8'))
    field=old['exact_parameter_order_classes_67']
    model=ResidueModel(p,ell,f,require_entry_top=False);F=model.F
    assert list(map(int,F.modulus()))==field['field_modulus']
    generator=F(field['full_multiplicative_generator'])
    assert all(generator**(N//int(d))!=1 for d in factorint(N))
    rows=[];all_candidates=all_ball=all_poly=all_boundary=0
    for M0 in divisors(N):
        M=int(M0)
        if M<=2:continue
        r=-generator**(N//M)
        seed=exact_divisor(p,ell,f,2,[-4,1,3],M)[0]
        assert boundary_formula(ell,M,primitive_terms(p,ell,f,2,[-4,1,3]),seed)['boundary_order']==0
        best=seed;candidates=ball=polynomials=boundary=0;digest=sha256();attaining=[]
        for n in range(1,(p+1)//2):
            ms=[centered(n*pow(ell,j,p),p) for j in range(f)]
            js=sorted((j for j in range(f) if ms[j]%ell),key=lambda j:abs(ms[j]),reverse=True)
            B=max(abs(ms[j]) for j in js);height_limit=seed+2*B
            vectors=[divisor_vector(ell,M,j,ms[j]) for j in js]
            points=sorted(set().union(*(v.keys() for v in vectors)))
            matrix=[[v.get(point,0) for point in points] for v in vectors]
            counts=[int(totient(M*abs(ms[j]))//totient(M)) for j in js]
            def visit(index,allow,coefficients,offset):
                nonlocal best,candidates,ball,polynomials,boundary
                j=js[index];bound=allow//counts[index]
                if index==len(js)-1:
                    residue=(-offset*pow(pow(ell,j,e),-1,e))%e
                    choices=(residue+e*t for t in range((-bound-residue+e-1)//e,
                                                       (bound-residue)//e+1))
                else:choices=range(-bound,bound+1)
                for c in choices:
                    value=offset+c*ell**j
                    if index+1<len(js):
                        visit(index+1,allow+abs(c)*abs(ms[j]),coefficients+[c],value)
                    elif value%e==0 and value//e%p:
                        cs=coefficients+[c];candidates+=1
                        # The common characteristic power may always be
                        # removed while retaining a nontrivial character.
                        if all(x%ell==0 for x in cs):continue
                        D=sum(max(0,sum(x*row[t] for x,row in zip(cs,matrix)))
                              for t in range(len(points)))
                        digest.update(json.dumps([n,js,cs,D],separators=(',',':')).encode())
                        if D>height_limit:continue
                        ball+=1;a=[0]*f
                        for jj,cc in zip(js,cs):a[jj]=cc
                        terms=primitive_terms(p,ell,f,n,a)
                        info=boundary_formula(ell,M,terms,D)
                        assert info['minimum_effective_exponent']<=B
                        E=info['nonzero_finite_zero_budget']
                        assert E>=1
                        direct_check(F,r,p,ell,f,n,a,M,expected=E)
                        polynomials+=1;boundary+=int(info['boundary_order']>0)
                        best=min(best,E)
                        if E==seed:attaining.append({'n':n,'digits':a,'height':D,
                                                    'boundary_order':info['boundary_order'],
                                                    'nonzero_zero_budget':E})
            visit(0,height_limit,[],0)
        assert best==seed==(30 if M==67 else 38)
        rows.append({'order_of_minus_r':M,'minimum_nonzero_zero_budget':best,
                     'unbounded_integer_exponent_model_with_centered_lifts':True,
                     'recursive_candidates':candidates,'bounded_height_candidates':ball,
                     'positive_boundary_cases':boundary,'direct_polynomial_checks':polynomials,
                     'search_digest':digest.hexdigest(),'attaining_vectors':attaining})
        all_candidates+=candidates;all_ball+=ball;all_poly+=polynomials;all_boundary+=boundary
    # An actual strict boundary saving, though it does not improve the optimum.
    r=-generator**(N//4)
    strict=direct_check(F,r,p,ell,f,9,[-4,1,3],4)
    assert strict=={'height':47,'numerator_degree':45,'zero_order':2,
                    'infinity_order':2,'nonzero_zero_budget':43}
    return {'order_classes':rows,'all_recursive_candidates':all_candidates,
            'bounded_height_candidates':all_ball,'direct_polynomial_checks':all_poly,
            'positive_boundary_cases':all_boundary,'strict_boundary_saving_control':strict,
            'boundary_reduction_changes_previous_optimum':False}


def characteristic_two_controls():
    model=ResidueModel(31,2,5,require_entry_top=False);F=model.F
    r=F.gen()
    assert r!=F(0) and r!=F(1) and (-r)**31==1
    checks=0
    for n in (1,2,3,7,15):
        for a in ([1,0,0,0,0],[1,-1,0,0,0],[2,0,0,0,0],
                  [0,0,0,0,3],[3,-2,1,0,0]):
            value=sum(c*2**j for j,c in enumerate(a))
            if value%31==0:continue
            direct_check(F,r,31,2,5,n,a,31)
            checks+=1
    return {'p':31,'ell':2,'f':5,'exact_reciprocal_and_boundary_checks':checks,
            'characteristic_two_signs_treated_as_equal':True}


def strict_root_count_improvement():
    p,ell,f=31,5,3;F=fq_default_ctx(ell,f,'w');r=F(2)
    assert (ell**f-1)//p==4 and pow(ell,f,p)==1
    result=direct_check(F,r,p,ell,f,8,[4,0,0],4,expected=16)
    assert result['height']==32 and result['numerator_degree']==24
    assert result['zero_order']==result['infinity_order']==8
    P,num,den=reduced_pair(F,r,p,ell,f,8,[4,0,0]);T=P.gen()
    assert num-den==T**24-T**8
    xi=F.gen()**4
    assert xi!=1 and xi**p==1
    roots=[xi**i for i in range(p)]
    assert sum((num-den)(x)==F(0) for x in roots)==1
    return {'p':p,'ell':ell,'f':f,'parameter_in_prime_field':2,
            'n':8,'digits':[4,0,0],'character_multiplier':1,
            'height':32,'nonzero_zero_budget':16,'root_threshold':29,
            'exact_numerator':'T^24-T^8','mu_p_zeros':1,
            'new_exponent_coverage_claimed':False}


def high_order_numerator_controls():
    old={(row['p'],row['ell'],row['f']):row for row in budget_obstructions()}
    result=[]
    for p,ell,f in ((11743,11,309),(357787,23,16263),(3664249,2,152677)):
        row=old[(p,ell,f)]
        bound=max(row['uniform_cost_bound'],row.get('specific_cost_bound',0),
                  row.get('orbit_refined_cost_bound',0))
        reduced=bound-(p-1)
        assert reduced>p-2
        N=ell**f-1;B=(p-1)//2
        assert N>B*(ell**((f-1)//2)+1)
        result.append({'p':p,'ell':ell,'f':f,'primitive_minus_r_parameter_class':True,
                       'height_lower_bound':bound,
                       'nonzero_finite_zero_budget_lower_bound':reduced,
                       'root_count_threshold':p-2,
                       'all_characteristic_primitive_integer_exponents_covered':True,
                       'common_characteristic_powers_only_increase_zero_budget':True})
    assert [r['nonzero_finite_zero_budget_lower_bound'] for r in result]==[36833,4934845,20421022]
    return result


def main():
    actual=complete_boundary_search_67();binary=characteristic_two_controls()
    high=high_order_numerator_controls();strict=strict_root_count_improvement()
    sources=['RECIPROCAL_NUMERATORS_AND_BOUNDARY_ZERO_BUDGETS.md',
             'verify_reciprocal_numerator_bounds.py',
             'FROBENIUS_DIVISOR_GEOMETRY_AND_EXACT_HEIGHTS.md',
             'frobenius_divisor_geometry_checks.json','verify_frobenius_divisor_geometry.py',
             'FROBENIUS_EXPONENT_LATTICE_AND_CARRY_BOUNDS.md',
             'verify_frobenius_exponent_lattice.py','frobenius_exponent_lattice_checks.json',
             'UNRESTRICTED_FROBENIUS_COMPRESSION_AND_CHARACTERISTIC_BARRIER.md',
             'verify_odd_residue_support_descent.py']
    report={'exact_nonzero_zero_search_67':actual,'characteristic_two':binary,
            'strict_root_count_improvement':strict,
            'high_order_nonzero_zero_bounds':high,
            'zero_and_infinity_orders_proved_equal_and_computed':True,
            'all_integer_exponent_search_finite_after_common_characteristic_power_removed':True,
            'noncentered_lifts_or_multiple_parameters_claimed_covered':False,
            'high_lower_zero_budget_claimed_to_count_actual_mu_p_roots':False,
            'new_uniform_admissible_auxiliary_prime_theorem_proved':False,
            'full_FLT_proved':False,
            'source_sha256':{n:sha256((ROOT/n).read_bytes()).hexdigest() for n in sources}}
    (ROOT/'reciprocal_numerator_bounds_checks.json').write_text(
        json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'order_classes':len(actual['order_classes']),
                      'recursive_candidates':actual['all_recursive_candidates'],
                      'direct_polynomial_checks':actual['direct_polynomial_checks'],
                      'positive_boundary_cases':actual['positive_boundary_cases'],
                      'binary_checks':binary['exact_reciprocal_and_boundary_checks'],
                      'full_FLT_proved':False}))


if __name__=='__main__':main()

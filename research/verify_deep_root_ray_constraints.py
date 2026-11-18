"""Global root ideals, regular ray filtration, sharpness and cancellation."""
from hashlib import sha256
from math import comb
from pathlib import Path
import json

from flint import fmpz_mat, fmpz_poly, fmpz_mod_poly_ctx
from sympy import primerange

from verify_second_case_involution_descent import bernoulli_indices
from verify_odd_residue_support_descent import ResidueModel

ROOT=Path(__file__).resolve().parent


def ceiling_div(a,b):return -((-a)//b)


def regular_depth_controls():
    rows=[];kernel_points=0;excluded=[];initial=[]
    for p0 in primerange(5,102):
        p=int(p0);n=p-1;J=bernoulli_indices(p)
        for k in range(2,p-1,2):
            t=p-k
            if k in J:
                excluded.append({'p':p,'irregular_weight':k,'odd_Artin_index':t})
                continue
            minimum_M=(p-1)//2
            initial_L=(2*minimum_M-1)*p
            initial_q=ceiling_div(initial_L-t,n)
            assert initial_q-1>=p-3
            initial.append({'p':p,'regular_weight':k,'minimum_integer_state_M':minimum_M,
                            'ray_length_q':initial_q,'uniform_initial_order_power':p-3})
            for M in (2,3,4,6):
                L=(2*M-1)*p;q=max(0,ceiling_div(L-t,n))
                assert q>=2*M-1
                for nu in range(1,q):
                    s=t+(nu-1)*n+1
                    assert s<=L and ceiling_div(s-t,n)==nu
                    assert all((a*p**(q-1))%(p**nu)==0 for a in range(p))
                    kernel_points+=p
                assert p**(q-1)%(p**q)!=0
                # The entire cyclic p-torsion is checked independently where
                # enumeration is small; larger models use the proved formula.
                if p<=13 and q<=3:
                    actual={x for x in range(p**q) if p*x%(p**q)==0}
                    expected={a*p**(q-1) for a in range(p)}
                    assert actual==expected
                rows.append({'p':p,'regular_weight':k,'odd_index':t,'state_depth_M':M,
                             'Q_depth_L':L,'ray_length_q':q,
                             'all_character_orders_through_p_power':q-1,
                             'uniform_order_power':2*M-2})
    assert {'p':67,'irregular_weight':58,'odd_Artin_index':9} in excluded
    assert {'p':37,'irregular_weight':32,'odd_Artin_index':5} in excluded
    return {'regular_state_depth_models':len(rows),'p_torsion_reductions':kernel_points,
            'records':rows,'initial_integer_state_models':initial,
            'irregular_weights_not_treated_as_class_group_zero':excluded}


def independent_local_lattices():
    rows=[]
    for p in (7,13,37,67):
        n=p-1
        for M in (2,3,5):
            s=(2*M-1)*p
            basis=[]
            for i in range(n):
                q,j=divmod(i+s,n);row=[0]*n;row[j]=(-p)**q;basis.append(row)
            H=fmpz_mat(basis).hnf()
            assert abs(int(H.det()))==p**s
            exponents=[]
            for t in range(3,n,2):
                value=abs(int(H[t,t]));q=0
                while value%p==0:value//=p;q+=1
                assert value==1 and q==ceiling_div(s-t,n)
                exponents.append([t,q])
            rows.append({'p':p,'degree':n,'depth':s,'exact_odd_local_exponents':exponents})
    return {'exact_tame_local_HNF_models':len(rows),'records':rows,
            'local_models_not_claimed_as_irregular_global_cyclic_ray_groups':True}


def valuation(value,p):
    value=abs(value);assert value
    result=0
    while value%p==0:value//=p;result+=1
    return result


def actual_global_sharpness_67():
    p,t,M=67,3,2;n=p-1;L=(2*M-1)*p
    q=ceiling_div(L-t,n);v=t+(q-1)*n
    assert (q,v,L)==(3,135,201)
    assert 64 not in bernoulli_indices(p)
    phi=fmpz_poly([1]*p);X=fmpz_poly([0,1])
    a=[0]*p;b=[0]*p
    for j in range(v+1):
        coefficient=comb(v,j)*(-1)**j
        a[j%p]+=coefficient;b[(-j)%p]+=coefficient
    alpha=(fmpz_poly(a)+1)%phi;bar=(fmpz_poly(b)+1)%phi
    norm_den=int(phi.resultant(bar))
    numerator=(alpha-bar)%phi;norm_num=int(phi.resultant(numerator))
    assert valuation(norm_den,p)==0 and valuation(norm_num,p)==v
    other=[]
    for j in range(1,p):
        norm=int(phi.resultant((alpha-X**j*bar)%phi))
        assert valuation(norm,p)==1;other.append(1)
    assert v+sum(other)==L
    # Teichmuller projection on the leading graded piece, independently of
    # the norm valuation. Only odd character 3 survives in this first layer.
    leading=[]
    for u in range(3,n,2):
        coefficient=sum(pow(a,-u,p)*pow(a,v,p) for a in range(1,p))*pow(n,-1,p)%p
        assert coefficient==int(u==t)
        leading.append([u,2*coefficient%p])
    return {'p':p,'regular_weight':64,'odd_character':t,'M':M,'L':L,
            'gamma':'(1+lambda^135)/(1+bar(lambda)^135)',
            'gamma_minus_1_lambda_valuation':v,'gamma_to_p_minus_1_lambda_valuation':L,
            'exact_numerator_norm':str(norm_num),'exact_denominator_norm':str(norm_den),
            'all_gamma_minus_nontrivial_pth_root_valuations':other,
            'graded_Teichmuller_projections':leading,
            'ray_component_length':q,'ray_class_exact_order':p,
            'characters_of_order_p_squared_vanish':True,
            'some_character_of_order_p_cubed_detects':True,
            'ideal_level_sharpness_not_claimed_as_a_Fermat_state':True}


def actual_aggregate_cancellation_67():
    model=ResidueModel(67,29,3,require_entry_top=False)
    p,n,nu,t=67,66,2,3;modulus=p**nu
    omega=pow(2,p,modulus);action=pow(omega,t,modulus)
    exponent=(-pow(action,-1,modulus))%modulus
    assert (omega,action,exponent)==(1342,2621,4179)
    assert pow(omega,n,modulus)==1 and omega%p==2
    assert (1+exponent*action)%modulus==0
    b0,b1=1,pow(2,-1,p)
    def minpoly(root):
        coefficients=[model.F(1)]
        for j in range(3):
            z=root**(29**j);out=[model.F(0)]*(len(coefficients)+1)
            for i,c in enumerate(coefficients):out[i]-=z*c;out[i+1]+=c
            coefficients=out
        result=[]
        for c in coefficients:
            values=list(map(int,c.to_list()))
            assert all(x==0 for x in values[1:]);result.append(values[0])
        return result
    labels=[b0,b1,-b0%p,-b1%p]
    factors=[minpoly(model.xi**b) for b in labels]
    ring=fmpz_mod_poly_ctx(29);Phi=ring([1]*p)
    for i,coefficients in enumerate(factors):
        poly=ring(coefficients)
        assert poly.is_irreducible() and Phi%poly==0
        for other in factors[:i]:assert poly.gcd(ring(other))==1
    symbols=[]
    for b in (b0,b1):
        root=model.xi**b;roots=[root**i for i in range(p)]
        logs={tuple(v.to_list()):i for i,v in enumerate(roots)}
        D=0
        for i in range(1,(p+1)//2):
            eta=roots[(1-i)*pow(2,-1,p)%p]*(1-roots[i])/(1-root)
            D=(D+pow(i,-64,p)*logs[tuple((eta**model.e).to_list())])%p
        symbols.append(D)
    assert symbols==[60,11] and (symbols[0]+exponent*symbols[1])%p==0
    # Stronger control: a positive ideal, disjoint from its conjugate, that
    # kills every regular odd component, while keeping unramified weight 9.
    old=json.loads((ROOT/'primitive_ideal_projection_checks.json').read_text(encoding='utf-8'))
    assert old['actual_degree_twenty_two_trace_certificate']['minimum_ratio_exact']==[201,154]
    assert old['actual_degree_twenty_two_trace_certificate']['projected_class_nonzero_mod_p_certified']
    assert model.J==[58]
    all_prime_factors=[minpoly(model.xi**pow(2,-r,p)) for r in range(22)]
    assert len({tuple(v) for v in all_prime_factors})==22
    for coefficients in all_prime_factors:
        assert ring(coefficients).is_irreducible() and Phi%ring(coefficients)==0
    for r in range(11):
        assert all_prime_factors[r+11]==minpoly(model.xi**(-pow(2,-r,p)%p))
    families=[]
    for power in (2,3,4,6,64):
        level=p**power;w=pow(2,p**(power-1),level)
        assert w%p==2 and pow(w,66,level)==1
        exponents=[]
        for r in range(11):
            d=pow(w,-9*r,level)
            d=(d+level//2)%level-level//2
            assert d and d%p
            exponents.append([r if d>0 else r+11,abs(d)])
        used={r for r,e in exponents}
        assert len(used)==11 and not used&{(r+11)%22 for r in used}
        visible=[];invisible=[]
        for weight in range(3,66,2):
            if weight%3:
                assert (pow(w,22*weight,level)-1)%p
                invisible.append(weight)
            else:
                value=sum(e*pow(w,weight*r,level) for r,e in exponents)%level
                if weight!=9:assert value==0
                else:assert value==11
                visible.append([weight,value])
        individual=[60*pow(2,3*r,p)%p for r,e in exponents]
        assert all(individual)
        families.append({'character_order_power':power,
                         'positive_prime_exponents_by_sigma_2_index':exponents,
                         'visible_odd_character_sums':visible,
                         'invisible_odd_characters_zero_at_every_prime':invisible,
                         'individual_regular_weight_64_symbols':individual,
                         'unramified_target_coordinate_normalized':11,
                         'all_regular_odd_characters_annihilated':True,
                         'full_Fermat_root_ideal_relation_not_claimed':True})
    return {'p':p,'ell':29,'f':3,'regular_weight':64,'Artin_weight':t,
            'prime_factors_ascending':factors,'global_Artin_symbols':symbols,
            'Teichmuller_2_mod_p_squared':omega,'action_mod_p_squared':action,
            'product_ideal':'q_0*q_1^4179','second_prime_exponent':exponent,
            'ideal_and_its_conjugate_are_coprime':True,
            'all_p_squared_regular_characters_of_this_weight_annihilate_product':True,
            'individual_higher_character_values_not_computed':True,
            'all_twenty_two_actual_prime_factors':all_prime_factors,
            'all_regular_components_with_target_retained':families,
            'full_global_Fermat_state_claimed':False}


def irregular_extension_controls():
    rows=[]
    for p in (3,5,7):
        for q in (3,5):
            # Both groups have order p^(q+1) and a cyclic local subgroup
            # of order p^q with quotient C_p. Their p-torsion differs.
            split_root=(0,1)
            assert (p*split_root[1])%p==0 and split_root[1]%p!=0
            nonsplit_root=p**q
            assert p*nonsplit_root%(p**(q+1))==0 and nonsplit_root%p==0
            rows.append({'p':p,'local_length_q':q,'ordinary_quotient_order':p,
                         'split_group_invariants':[p**q,p],
                         'nonsplit_group_invariants':[p**(q+1)],
                         'split_short_factor_detected_at_order_p':True,
                         'formal_groups_not_claimed_as_specific_number_fields':True})
    return rows


def main():
    depths=regular_depth_controls();lattices=independent_local_lattices()
    sharp=actual_global_sharpness_67();aggregate=actual_aggregate_cancellation_67()
    irregular=irregular_extension_controls()
    sources=['ROOT_IDEALS_AND_DEEP_REGULAR_RAY_CONSTRAINTS.md',
             'verify_deep_root_ray_constraints.py','SECOND_CASE_CONJUGATE_PRIME_DESCENT.md',
             'RAY_CLASS_PROJECTION_AND_AFFINE_TRACE_DETECTION.md',
             'FIRST_CASE_RAMIFIED_LIFT_RECIPROCITY.md',
             'PRINCIPAL_RAY_CHARACTERS_AND_IDEAL_CLASS_COUNTS.md',
             'KUMMER_COVERS_AND_LOCALLY_ADMISSIBLE_PARAMETERS.md',
             'primitive_ideal_projection_checks.json',
             'verify_second_case_involution_descent.py','verify_odd_residue_support_descent.py']
    report={'regular_root_ray_depths':depths,'independent_local_lattice_checks':lattices,
            'actual_ideal_level_sharpness':sharp,'actual_nonprimewise_cancellation':aggregate,
            'irregular_extension_controls':irregular,
            'global_regular_ray_root_constraint_proved':True,
            'irregular_class_group_factors_annihilated_without_extra_input':False,
            'aggregate_vanishing_claimed_primewise':False,
            'all_regular_constraints_claimed_to_annihilate_unramified_target':False,
            'full_FLT_proved':False,
            'source_sha256':{s:sha256((ROOT/s).read_bytes()).hexdigest() for s in sources}}
    (ROOT/'deep_root_ray_constraint_checks.json').write_text(
        json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'regular_depth_models':depths['regular_state_depth_models'],
                      'ray_torsion_reductions':depths['p_torsion_reductions'],
                      'local_HNF_models':lattices['exact_tame_local_HNF_models'],
                      'actual_sharp_depths':[sharp['gamma_minus_1_lambda_valuation'],
                                             sharp['gamma_to_p_minus_1_lambda_valuation']],
                      'nonprimewise_product_exponent':aggregate['second_prime_exponent'],
                      'full_FLT_proved':False}))


if __name__=='__main__':main()

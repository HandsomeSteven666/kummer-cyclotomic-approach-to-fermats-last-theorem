"""Joint nonzero Frobenius detection using two genuine Artin characters.

Finite group models do not assert existence of all corresponding number fields.
"""
from hashlib import sha256
from math import gcd
from pathlib import Path
import json

from flint import fmpz_poly
from sympy import divisors, primitive_root

ROOT = Path(__file__).resolve().parent


def induced_trace(p,a,lam,mu,u,v,x,y):
    coeff = [0]*p
    lt=lu=1
    for _ in range(a):
        coeff[(u*lt*x+v*lu*y) % p] += 1
        lt=lt*lam % p
        lu=lu*mu % p
    assert lt == lu == 1
    return coeff


def character_values(p,a,lam,mu,x,y):
    plus=induced_trace(p,a,lam,mu,1,1,x,y)
    plus[0] += a
    target=induced_trace(p,a,lam,mu,1,0,x,y)
    unit=induced_trace(p,a,lam,mu,0,1,x,y)
    minus=[u+v for u,v in zip(target,unit)]
    diff=[u-v for u,v in zip(plus,minus)]
    return plus,minus,diff


def joint_support_models():
    models=points=candidates=power_models=0
    digest=sha256()
    records=[]
    for p in (5,7,11,13,19,31):
        g=int(primitive_root(p))
        Phi=fmpz_poly([1]*p)
        for a in (2,4,6,10):
            if (p-1) % a:
                continue
            root=pow(g,(p-1)//a,p)
            exponents=[t for t in range(1,a) if gcd(t,a)==1]
            for rt in exponents:
                for ru in exponents:
                    lam,mu=pow(root,rt,p),pow(root,ru,p)
                    totals_plus=[0]*p
                    totals_minus=[0]*p
                    for x in range(p):
                        for y in range(p):
                            plus,minus,diff=character_values(p,a,lam,mu,x,y)
                            residue=fmpz_poly(diff) % Phi
                            assert bool(residue) == bool(x and y)
                            assert sum(diff)==0
                            if x and y:
                                assert diff[0] >= a
                            for i in range(p):
                                totals_plus[i]+=plus[i]
                                totals_minus[i]+=minus[i]
                            digest.update(json.dumps([p,a,rt,ru,x,y,diff],
                                                     separators=(',',':')).encode())
                            points+=1
                    assert fmpz_poly(totals_plus) % Phi == p*p*a
                    assert not fmpz_poly(totals_minus) % Phi
                    # For a nontranslation, all powers lying in N have zero
                    # target translation. Check the geometric sums exactly.
                    for h in range(1,a):
                        A,B=pow(lam,h,p),pow(mu,h,p)
                        assert A != 1 and B != 1
                        st=su=0
                        pt=pu=1
                        for k in range(1,a+1):
                            st=(st+pt)%p;su=(su+pu)%p
                            pt=pt*A%p;pu=pu*B%p
                            if h*k % a == 0:
                                assert st == su == 0
                            power_models+=1
                    # Exhaust the nonlinear irreducibles. Every reduced pair
                    # of degree <2a would be Reg_H minus one of these traces.
                    remaining={(u,v) for u in range(p) for v in range(p) if u or v}
                    orbit_count=0
                    while remaining:
                        u,v=min(remaining)
                        orbit={(u*pow(lam,h,p)%p,v*pow(mu,h,p)%p) for h in range(a)}
                        assert len(orbit)==a
                        remaining.difference_update(orbit)
                        fails_axis=False
                        for x,y in ((1,0),(0,1)):
                            value=[-z for z in induced_trace(p,a,lam,mu,u,v,x,y)]
                            value[0]+=a
                            fails_axis |= bool(fmpz_poly(value)%Phi)
                        assert fails_axis
                        candidates+=1;orbit_count+=1
                    assert a+orbit_count*a*a == p*p*a
                    records.append({"p":p,"a":a,"target_weight":rt,
                                    "unit_weight":ru,"nonlinear_orbits":orbit_count,
                                    "genuine_pair_dimensions":[2*a,2*a]})
                    models+=1
    return {"complete_semidirect_models":models,"translation_points":points,
            "nontranslation_power_checks":power_models,
            "all_smaller_degree_reduced_pairs_excluded":candidates,
            "complete_trace_digest":digest.hexdigest(),"records":records,
            "models_not_claimed_as_actual_global_extensions":True}


def actual_ray_coordinates_67():
    old=json.loads((ROOT/'ray_class_affine_detection_checks.json').read_text(encoding='utf-8'))
    actual=old['actual_primitive_ray_group_67']
    assert actual['descended_unit_symbol_over_E']==20
    assert actual['target_coordinate_normalized_by_previously_certified_ideal']==1
    p,a,g=67,22,2
    lam,mu=pow(g,9,p),pow(g,3,p)
    assert lam==43 and mu==8
    assert all(pow(z,k,p)!=1 for z in (lam,mu) for k in divisors(a) if k<a)
    plus,minus,diff=character_values(p,a,lam,mu,1,20)
    residue=fmpz_poly(diff)%fmpz_poly([1]*p)
    assert residue
    assert diff[0]>=a and sum(diff)==0
    return {"p":p,"a":a,"target_action_generator":lam,
            "unit_action_generator":mu,"Frobenius_coordinates_over_E":[1,20],
            "genuine_pair_degree":44,"difference_coefficients":diff,
            "nonzero_reduced_cyclotomic_trace":list(map(int,residue)),
            "unit_conductor_exponent_over_E":2,
            "both_absolute_conductor_exponents":44,
            "ramified_p_Euler_factor_both":"(1-p^(-s))^(-1)",
            "new_fixed_exponent_coverage_claimed":False}


def conductor_and_threshold_controls():
    rows=[]
    for a in (4,6,8,10,12,14,16,18,22):
        for m in range(1,a):
            if gcd(m,a)!=1:
                continue
            degree=2*a
            reg=a-1;unram=a-1;ram=a+m
            qplus=reg+ram;qminus=unram+ram
            assert qplus==qminus==2*a+m-1
            # Conductor-half exponent is a+(m-1)/2, even before a residue loss.
            assert qplus>=8 and qplus>6
            rows.append({"a":a,"local_unit_index_m":m,"degree":degree,
                         "conductor_exponent":qplus,
                         "half_conductor_exponent_numerator":qplus,
                         "half_conductor_exponent_denominator":2,
                         "inside_cubic_window_from_convexity_claimed":False})
    return {"exact_conductor_models":len(rows),"records":rows,
            "two_dimensional_action_target_excluded_by_prior_class_number_theorem":True,
            "residue_lower_bound_deleted_from_prime_bound":False,
            "CLOZ_single_rational_class_theorem_directly_applied_to_union":False}


def main():
    groups=joint_support_models()
    actual=actual_ray_coordinates_67()
    conductors=conductor_and_threshold_controls()
    sources=[
        'JOINT_ARTIN_CHARACTERS_AND_CONDUCTOR_COST.md',
        'verify_joint_artin_characters.py',
        'RAY_CLASS_PROJECTION_AND_AFFINE_TRACE_DETECTION.md',
        'ray_class_affine_detection_checks.json',
        'PRIMITIVE_IDEAL_PROJECTION_AND_SATURATED_DETECTION.md',
        'TARGET_ADAPTED_REGULAR_UNITS_AND_TAME_DESCENT.md',
        'SECOND_CASE_LOW_DEGREE_ARTIN_PAIR.md',
        'SECOND_CASE_ACTION_KERNEL_DETECTION.md',
        'SECOND_CASE_EXACT_ORDER_DETECTION.md',
    ]
    report={"exact_character_support":groups,
            "actual_ray_translation_67":actual,
            "conductor_cost_and_scope":conductors,
            "proved_in_companion_manuscript":{
                "two_genuine_characters_detect_exact_joint_nonzero_event":True,
                "bad_Frobenius_has_identical_all_power_traces":True,
                "residue_dependent_single_prime_bound_without_GRH":True,
                "sharp_degree_and_conductor_in_specified_faithful_pair_class":True},
            "uniform_mixed_residue_lower_bound_proved":False,
            "new_uniform_admissible_auxiliary_prime_theorem_proved":False,
            "full_FLT_proved":False,
            "source_sha256":{n:sha256((ROOT/n).read_bytes()).hexdigest() for n in sources}}
    (ROOT/'joint_artin_character_checks.json').write_text(
        json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({"group_models":groups['complete_semidirect_models'],
                      "translation_points":groups['translation_points'],
                      "smaller_degree_pairs":groups['all_smaller_degree_reduced_pairs_excluded'],
                      "actual_pair_degree":actual['genuine_pair_degree'],
                      "actual_conductor_exponent":actual['both_absolute_conductor_exponents'],
                      "full_FLT_proved":False}))


if __name__=='__main__':
    main()

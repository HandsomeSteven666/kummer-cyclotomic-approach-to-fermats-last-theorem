"""Primitive ray groups, affine trace detection, and joint-prime limitations."""
from hashlib import sha256
from itertools import product
from math import comb, gcd
from pathlib import Path
import json

from flint import fmpz_mat, fmpz_mod_poly_ctx
from sympy import primerange

from verify_primitive_ideal_projection import primitive_projector, convolution
from verify_primitive_character_blocks import period_data
from verify_odd_residue_support_descent import ResidueModel

ROOT = Path(__file__).resolve().parent


def local_filtration_models():
    rows = []
    for a in (4,6,8,14,22):
        p = next(p for p in primerange(3*a+1,100*a)
                 if (p-1) % a == 0 and ((p-1)//a) % 2)
        primitive = [j for j in range(1,a) if gcd(j,a) == 1]
        for s in sorted({1,2,a-1,a,a+1,a+2,2*a+1}):
            # In the tame local model pi^a=p, rows of multiplication by pi^s.
            # Its HNF reads the ideal filtration independently of the ceilings.
            basis = []
            for i in range(a):
                q, j = divmod(i+s,a)
                row = [0]*a
                row[j] = p**q
                basis.append(row)
            B = fmpz_mat(basis).hnf()
            assert abs(B.det()) == p**s
            exponents = []
            for j in primitive:
                x = abs(int(B[j,j]))
                t = 0
                while x % p == 0:
                    x //= p
                    t += 1
                assert x == 1
                assert t == max(0,(s-j+a-1)//a)
                exponents.append(t)
            rho = sum(exponents)
            shifted = sum(max(0,(s+a-j+a-1)//a) for j in primitive)
            assert shifted == rho+len(primitive)
            rows.append({"a":a,"p":p,"s":s,
                         "primitive_local_exponents":exponents,"rho":rho})
    return {"exact_tame_local_ideal_models":len(rows),"records":rows,
            "global_ray_fields_realized_by_local_models_claimed":False}


def principal_but_nontrivial_ray_class_67():
    p,a,d,g = 67,22,3,2
    H = [pow(g,a*t,p) for t in range(d)]
    assert H == [1,37,29]
    ring = fmpz_mod_poly_ctx(p)
    T = ring([0,1])
    modulus = T**(2*d)

    def period(j):
        return sum(((1-T)**(pow(g,j,p)*x % p) for x in H),ring([])) % modulus

    alpha, bar_alpha = 2+period(0), 2+period(a//2)
    one, inv, other = bar_alpha.xgcd(modulus)
    assert one == 1 and inv*bar_alpha+other*modulus == 1
    gamma = alpha*inv % modulus
    square = gamma*gamma % modulus
    assert all(int((gamma-1)[k]) == 0 for k in range(d))
    assert int((gamma-1)[d]) == 40
    assert int((square-1)[d]) == 13
    assert gamma.pow_mod(p,modulus) == 1
    den = 2+period(a//2+1)
    one, inv, _ = den.xgcd(modulus)
    assert one == 1
    transported = (2+period(1))*inv % modulus
    assert transported == gamma.pow_mod(pow(g,d,p),modulus)
    taylor_difference = [((-1)**k*sum(comb(x,k)-comb(p-x,k) for x in H)) % p
                         for k in range(2*d)]
    assert taylor_difference[:4] == [0,0,0,66]
    return {"p":p,"a":a,"kernel_order":d,"H":H,
            "alpha_definition":"2+eta_0",
            "gamma_definition":"alpha/bar(alpha)",
            "cyclotomic_parameter_modulus_power":2*d,
            "gamma_mod_lambda_sixth":list(map(int,gamma)),
            "gamma_squared_mod_lambda_sixth":list(map(int,square)),
            "eta_zero_minus_eta_eleven_taylor":taylor_difference,
            "v_lambda_gamma_minus_one":3,"v_P_gamma_minus_one":1,
            "ordinary_ideal_principal":True,
            "ray_class_mod_P_principal":True,
            "ray_class_mod_P_squared_order":67,
            "ordinary_minimum_trace":22,
            "ray_constrained_minimum_trace_strictly_above_22":True,
            "last_two_trace_claims_proved_by_phase_generator_argument":True}


def joint_prime_extraction_controls():
    rows = []
    for p in (3,5,7,11):
        atoms = [(i,0) for i in range(1,p)]+[(0,i) for i in range(1,p)]
        assert not any(x and y for x,y in atoms)
        classes = {(0,0),*atoms}
        classes.update(((x+u)%p,(y+v)%p) for (x,y),(u,v) in product(atoms,repeat=2))
        assert classes == set(product(range(p),repeat=2))
        rows.append({"p":p,"atomic_labels":len(atoms),
                     "classes_represented_by_at_most_two_atoms":len(classes),
                     "atoms_with_both_coordinates_nonzero":0})
    return {"formal_models":rows,
            "bounded_composite_representatives_do_not_force_joint_prime":True,
            "actual_prime_distributions_or_number_fields_claimed":False}


def actual_ray_group_67():
    p,a,s = 67,22,2
    block = period_data(p,a)
    assert block["aggregate_p_class_length"] == 1
    assert block["zero_embedding_indices"] == [58]
    primitive = [j for j in range(1,a) if gcd(j,a) == 1]
    local = {j:max(0,(s-j+a-1)//a) for j in primitive}
    assert sum(local.values()) == 1 and local[1] == 1
    # The unramified class has weight 1-58=9=3*3, hence local index 3.
    assert (1-58) % (p-1) == 3*3
    assert local[3] == 0
    model = ResidueModel(p,29,3)
    assert model.J == [58] and model.D[64] == 60
    assert (1-64) % 66 == 3
    unit_E = model.D[64]*pow(3,-1,p) % p
    assert unit_E == 20
    P = primitive_projector(a)
    P_squared = convolution(P,P)
    assert P_squared == [a*x for x in P]
    scalar = a*a % p
    vector = [scalar,scalar*unit_E % p]
    assert vector == [15,32]
    return {"p":p,"a":a,"s":s,
            "ordinary_primitive_length":1,"primitive_local_length":1,
            "primitive_ray_group_order":p*p,
            "primitive_ray_invariant_factors":[p,p],
            "elementary_structure_proved_from_distinct_characters":[1,3],
            "equal_order_alone_used_to_deduce_structure":False,
            "ell":29,"f_K_over_E":3,"regular_weight":64,
            "unit_symbol_over_K":60,"descended_unit_symbol_over_E":20,
            "target_coordinate_normalized_by_previously_certified_ideal":1,
            "ray_projector_scalar":scalar,
            "projected_joint_ray_coordinates":vector,
            "trace_certificate_dependency":"primitive_ideal_projection_checks.json",
            "new_exponent_range_claimed":False}


def main():
    local = local_filtration_models()
    principal = principal_but_nontrivial_ray_class_67()
    joint = joint_prime_extraction_controls()
    actual = actual_ray_group_67()
    previous = json.loads((ROOT/"primitive_ideal_projection_checks.json").read_text(
        encoding="utf-8"))
    assert previous["actual_degree_twenty_two_trace_certificate"]["minimum_ratio_exact"] == [201,154]
    assert previous["actual_degree_twenty_two_trace_certificate"]["projected_class_nonzero_mod_p_certified"]
    sources = [
        "RAY_CLASS_PROJECTION_AND_AFFINE_TRACE_DETECTION.md",
        "verify_ray_class_affine_detection.py",
        "PRIMITIVE_IDEAL_PROJECTION_AND_SATURATED_DETECTION.md",
        "verify_primitive_ideal_projection.py",
        "primitive_ideal_projection_checks.json",
        "PRIMITIVE_CHARACTER_BLOCKS_AND_CLASS_GROUP_LENGTHS.md",
        "verify_primitive_character_blocks.py",
        "SECOND_CASE_SUBFIELD_RAY_AND_IDEAL.md",
        "TARGET_ADAPTED_REGULAR_UNITS_AND_TAME_DESCENT.md",
        "verify_odd_residue_support_descent.py",
    ]
    report = {"tame_local_filtration_checks":local,
              "actual_principal_but_ray_nontrivial_control":principal,
              "joint_prime_extraction_limits":joint,
              "actual_primitive_ray_group_67":actual,
              "proved_in_companion_manuscript":{
                  "ray_primitive_p_projection_without_cyclicity":True,
                  "exact_ray_block_order_m_plus_local_length":True,
                  "affine_trace_equality_detects_ray_principality":True,
                  "complete_ray_mod_p_saturation_test":True},
              "GRH_assumed":False,"Vandiver_assumed":False,
              "bounded_joint_detection_prime_for_every_exponent_proved":False,
              "full_FLT_proved":False,
              "source_sha256":{n:sha256((ROOT/n).read_bytes()).hexdigest() for n in sources}}
    (ROOT/"ray_class_affine_detection_checks.json").write_text(
        json.dumps(report,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    print(json.dumps({"local_ideal_models":local["exact_tame_local_ideal_models"],
                      "actual_ray_group_invariants":actual["primitive_ray_invariant_factors"],
                      "principal_ray_control_order":principal["ray_class_mod_P_squared_order"],
                      "joint_coordinates":actual["projected_joint_ray_coordinates"],
                      "formal_prime_extraction_controls":len(joint["formal_models"]),
                      "full_FLT_proved":False}))


if __name__ == "__main__":
    main()

"""Exact primitive ideal projection and trace-lattice certificates."""
from hashlib import sha256
from fractions import Fraction
from itertools import product
from math import gcd
from pathlib import Path
import json

from flint import fmpz, fmpz_mat, fmpz_poly, fq_default_ctx
from sympy import divisors, mobius, factorint

from verify_primitive_character_blocks import period_data
from verify_second_case_octic_ideal import gaussian_period_table, mul, trace_gram
from verify_primitive_character_blocks import phi_polynomial
from verify_mobius_localization import localizer_witness, replay
from verify_odd_residue_support_descent import ResidueModel

ROOT = Path(__file__).resolve().parent


def primitive_projector(a):
    out = [0]*a
    for d in divisors(a):
        mu = int(mobius(d))
        for j in range(d):
            out[(a//d)*j] += (a//d)*mu
    return out


def convolution(u, v):
    a = len(u)
    out = [0]*a
    for i, x in enumerate(u):
        for j, y in enumerate(v):
            out[(i+j) % a] += x*y
    return out


def projector_and_factor_controls():
    checked, evaluations = 0, 0
    digest = sha256()
    for a in range(2, 85, 2):
        P = primitive_projector(a)
        assert convolution(P, P) == [a*x for x in P]
        assert all(P[i]+P[(i+a//2) % a] == 0 for i in range(a))
        poly = fmpz_poly(P)
        for b in divisors(a):
            expected = fmpz_poly([a if b == a else 0])
            assert poly % phi_polynomial(b) == expected
            evaluations += 1
        digest.update(json.dumps([a,P]).encode())
        checked += 1
    factor_models = []
    for p, a in ((67,22), (631,14), (379,42), (1201,16)):
        models = [period_data(p,c) for c in divisors(a) if (a//c) % 2]
        H, T = 1, None
        for row in models:
            H *= abs(row["normalized_integer_norm"])
            if row["a"] == a:
                T = row
        d = (p-1)//a
        coefficients = [2*(T["period_sums"][j]//p)-d for j in range(a//2)]
        odd_roots = fmpz_poly([1]+[0]*(a//2-1)+[1])
        direct = abs(int(odd_roots.resultant(fmpz_poly(coefficients))))
        assert direct % 2**(a//2-1) == 0
        assert direct//2**(a//2-1) == H
        D = 1
        for q in factorint(a):
            n = H
            while n % int(q) == 0:
                D *= int(q)
                n //= int(q)
        m = T["aggregate_p_class_length"]
        M = D*abs(T["normalized_integer_norm"])//p**m
        assert gcd(M,p) == 1
        factor_models.append({"p":p,"a":a,"relative_class_number":H,
                              "a_primary_cofactor_D":D,
                              "primitive_p_length":m,"projector_multiplier_M":M,
                              "primitive_factor":T["normalized_integer_norm"]})
    return {"integer_group_ring_projectors":checked,
            "exact_character_order_evaluations":evaluations,
            "projector_digest":digest.hexdigest(),
            "relative_class_factor_models":factor_models}


def partitions(n, minimum=1):
    if n == 0:
        yield ()
    for first in range(minimum,n+1):
        for tail in partitions(n-first, first):
            yield (first,)+tail


def saturation_group_controls():
    groups, elements, false_nonzero = 0, 0, 0
    for p in (3,5):
        for length in range(1,5):
            for exponents in partitions(length):
                moduli = [p**e for e in exponents]
                values = list(product(*(range(m) for m in moduli)))
                p_multiples = {tuple(p*x % m for x,m in zip(v,moduli))
                               for v in values}
                characters = list(product(range(p),repeat=len(exponents)))
                for x in values:
                    detected_by_actual_dual = any(
                        sum(c*v for c,v in zip(chi,x)) % p
                        for chi in characters)
                    assert detected_by_actual_dual == (x not in p_multiples)
                    if any(x) and not detected_by_actual_dual:
                        false_nonzero += 1
                    elements += 1
                groups += 1
    assert false_nonzero > 0
    return {"formal_finite_abelian_p_groups":groups,
            "elements_compared_with_all_p_characters":elements,
            "nonzero_elements_invisible_mod_p":false_nonzero,
            "explicit_control":{"p":5,"group":"C_25","element":5,
                                "element_nonzero":True,"in_pA":True,
                                "detected_by_order_p_characters":False},
            "formal_groups_not_number_field_realizations":True}


def inverse_mod(matrix, modulus, ell):
    n = len(matrix)
    rows = [[int(x) % modulus for x in row]+[int(i == j) for j in range(n)]
            for i, row in enumerate(matrix)]
    for j in range(n):
        pivot = next(i for i in range(j, n) if rows[i][j] % ell)
        rows[j], rows[pivot] = rows[pivot], rows[j]
        z = pow(rows[j][j], -1, modulus)
        rows[j] = [v*z % modulus for v in rows[j]]
        for i in range(n):
            if i != j:
                z = rows[i][j]
                rows[i] = [(v-z*w) % modulus for v, w in zip(rows[i], rows[j])]
    assert all(row[:n] == [int(i == j) for j in range(n)]
               for i, row in enumerate(rows))
    return [row[n:] for row in rows]


def prime_residue_rows(p, a, ell, f, g, table):
    F = fq_default_ctx(ell, f, "w")
    e = (ell**f-1)//p
    for shift in range(ell):
        xi = (F.gen()+shift)**e
        if xi != 1:
            break
    assert xi**p == 1 and xi != 1
    values = [F.zero() for _ in range(a)]
    x = 1
    for j in range(p-1):
        values[j % a] += xi**x
        x = x*g % p
    base = []
    for v in values:
        assert v**ell == v
        coeff = list(map(int, v.to_list()))
        assert all(c == 0 for c in coeff[1:])
        base.append(coeff[0] if coeff else 0)
    rows = [[base[(j-t) % a] for j in range(a)] for t in range(a)]
    assert int(fmpz_mat(rows).det()) % ell
    for i in range(a):
        for j in range(a):
            rhs = sum(table[(j-i) % a][k]*base[(i+k) % a] for k in range(a))
            assert rhs % ell == base[i]*base[j] % ell
    return rows, {"field_modulus": list(map(int, F.modulus())),
                  "xi": list(map(int, xi.to_list()))}


def lift_evaluation(rows, table, ell, precision):
    a = len(rows)
    inv = inverse_mod(rows, ell, ell)
    vector = [fmpz(inv[j][0]) for j in range(a)]
    assert all(sum(x*y for x, y in zip(vector, row)) % ell == int(i == 0)
               for i, row in enumerate(rows))
    done = 1
    while done < precision:
        done = min(2*done, precision)
        modulus = fmpz(ell)**done
        square = mul(vector, vector, table, modulus)
        cube = mul(square, vector, table, modulus)
        vector = [(3*x-2*y) % modulus for x, y in zip(square, cube)]
    modulus = fmpz(ell)**precision
    assert mul(vector, vector, table, modulus) == vector
    pivot = next(i for i, x in enumerate(vector) if x % ell)
    scale = fmpz(pow(int(vector[pivot]), -1, int(modulus)))
    ev = []
    for j in range(a):
        basis = [int(i == j) for i in range(a)]
        image = mul(vector, basis, table, modulus)
        z = image[pivot]*scale % modulus
        assert image == [z*x % modulus for x in vector]
        ev.append(z)
    assert [int(x % ell) for x in ev] == rows[0]
    return ev


def impose_all_local_conditions(ev, ell, weights, gram):
    a = len(ev)
    B = fmpz_mat([[int(i == j) for j in range(a)] for i in range(a)])
    determinant_exponent = 0
    for t, w in enumerate(weights):
        if not w:
            continue
        modulus = fmpz(ell)**w
        local = [ev[(j-t) % a] % modulus for j in range(a)]
        rows = B.tolist()
        values = [sum(x*y for x, y in zip(row, local)) % modulus for row in rows]
        pivot = next(i for i, value in enumerate(values) if value % ell)
        inv = fmpz(pow(int(values[pivot]), -1, int(modulus)))
        for i in range(a):
            if i == pivot:
                continue
            c = values[i]*inv % modulus
            rows[i] = [x-c*y for x, y in zip(rows[i], rows[pivot])]
        rows[pivot] = [modulus*x for x in rows[pivot]]
        B = fmpz_mat(rows)
        G = B*gram*B.transpose()
        _, T = G.lll(transform=True, rep="gram", gram="exact")
        assert abs(T.det()) == 1
        B = T*B
        determinant_exponent += w
    assert abs(B.det()) == fmpz(ell)**determinant_exponent
    for t, w in enumerate(weights):
        if w:
            modulus = fmpz(ell)**w
            local = [ev[(j-t) % a] % modulus for j in range(a)]
            assert all(sum(x*y for x, y in zip(row, local)) % modulus == 0
                       for row in B.tolist())
    return B


def exact_trace_control_67():
    p, a, ell, f = 67, 22, 29, 3
    block = period_data(p, a)
    quadratic = period_data(p, 2)
    assert block["normalized_integer_norm"] == p
    assert abs(quadratic["normalized_integer_norm"]) == 1
    assert block["aggregate_p_class_length"] == 1
    # h^-(E_22)=T_2*T_22=67; the projector multiplier is therefore 1.
    P = primitive_projector(a)
    assert convolution(P, P) == [a*x for x in P]
    assert all(P[t]+P[(t+a//2) % a] == 0 for t in range(a))
    table = gaussian_period_table(p, a)
    gram = trace_gram(p, (p-1)//a, a)
    residue, field_data = prime_residue_rows(p, a, ell, f,
                                            block["primitive_root"], table)
    shift = -2*min(P)
    weights = [shift+2*x for x in P]
    assert min(weights) == 0 and sum(weights) == a*shift
    ev = lift_evaluation(residue, table, ell, max(weights))
    B = impose_all_local_conditions(ev, ell, weights, gram)
    G = B*gram*B.transpose()
    target = a*fmpz(ell)**(2*shift)
    previous, lower_ratios = fmpz(1), []
    for k in range(1, a+1):
        leading = fmpz_mat([[G[i,j] for j in range(k)] for i in range(k)]).det()
        assert leading > 0
        lower_ratios.append([str(leading), str(previous*target)])
        previous = leading
    assert previous == p**(a-1)*fmpz(ell)**(2*a*shift)
    passed = all(int(num) > int(den) for num, den in lower_ratios)
    assert passed
    minimum = min(Fraction(int(u), int(v)) for u,v in lower_ratios)
    unit = fmpz_mat([[-1]*a])
    assert int((unit*gram*unit.transpose())[0,0]) == a
    print(json.dumps({"p": p, "a": a, "ell": ell, "shift": shift,
                      "all_gram_schmidt_lengths_above_threshold": passed,
                      "minimum_ratio_exact":[minimum.numerator,minimum.denominator]}))
    return {"p": p, "a": a, "ell": ell, "f": f,
            "field_data": field_data, "primitive_projector": P,
            "period_table": table, "residue_rows": residue,
            "evaluation_precision": max(weights),
            "lifted_evaluation": list(map(int, ev)),
            "rational_scale_exponent": shift, "local_ideal_exponents": weights,
            "exact_ideal_basis": [[str(x) for x in row] for row in B.tolist()],
            "gram_schmidt_ratios_to_threshold": lower_ratios,
            "minimum_ratio_exact":[minimum.numerator,minimum.denominator],
            "unit_ideal_equality_control_retained":True,
            "all_lengths_strictly_above_threshold": passed,
            "projected_class_nonzero_mod_p_certified":True,
            "cyclicity_assumed_without_order_certificate":False}


def local_force_and_descent_67():
    model = ResidueModel(67,29,3)
    witness = localizer_witness(model)
    assert witness["successive_gcd_degrees"] == [366,14,4,2]
    replay_report = replay([witness])
    assert model.J == [58] and model.D[64] == 60
    multiplier = -4*(pow(2,64,67)-2)*model.D[64] % 67
    assert multiplier == 18
    assert 58 % 3 and model.e % 67
    return {"p":67,"ell":29,"fresh_full_J":model.J,
            "e":model.e,"regular_weight":64,"D_64":model.D[64],
            "nonzero_norm_multiplier":multiplier,
            "local_witness":witness,"bezout_replay":replay_report,
            "global_detection_proved_by_ideal_trace_not_target_symbol":True,
            "first_case_support":[1,2],
            "first_case_relation":[-pow(2,9,67),1],
            "complete_fixed_exponent_proof_from_companion_lemmas":True,
            "new_exponent_coverage_claimed":False}


def main():
    projectors = projector_and_factor_controls()
    saturation = saturation_group_controls()
    lattice = exact_trace_control_67()
    local = local_force_and_descent_67()
    assert sum(c*pow(b,9,67) for b,c in
               zip(local["first_case_support"],local["first_case_relation"])) % 67 == 0
    sources = [
        "PRIMITIVE_IDEAL_PROJECTION_AND_SATURATED_DETECTION.md",
        "verify_primitive_ideal_projection.py",
        "PRIMITIVE_CHARACTER_BLOCKS_AND_CLASS_GROUP_LENGTHS.md",
        "verify_primitive_character_blocks.py",
        "primitive_character_block_checks.json",
        "SECOND_CASE_SUBFIELD_RAY_AND_IDEAL.md",
        "verify_second_case_octic_ideal.py",
        "MOBIUS_LOCALIZATION_AND_INTRINSIC_DESCENT.md",
        "verify_mobius_localization.py",
        "verify_odd_residue_support_descent.py",
        "SECOND_CASE_INVOLUTION_DESCENT.md",
        "FIRST_CASE_SHORT_SUPPORT_AND_GEOMETRIC_SPECTRA.md",
    ]
    report = {"integer_projectors_and_relative_factors":projectors,
              "p_saturation_controls":saturation,
              "actual_degree_twenty_two_trace_certificate":lattice,
              "fixed_exponent_67_descent":local,
              "proved_in_companion_manuscript":{
                  "normalized_factors_multiply_to_relative_class_number":True,
                  "exact_primitive_p_primary_ideal_projection":True,
                  "complete_mod_p_detection_by_finite_trace_tests":True,
                  "arbitrary_primitive_block_structure_allowed":True},
              "GRH_assumed":False,"Vandiver_assumed":False,
              "all_exponents_have_admissible_detection_primes_proved":False,
              "full_FLT_proved":False,
              "source_sha256":{n:sha256((ROOT/n).read_bytes()).hexdigest() for n in sources}}
    (ROOT/"primitive_ideal_projection_checks.json").write_text(
        json.dumps(report,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    print(json.dumps({"projectors":projectors["integer_group_ring_projectors"],
                      "formal_group_controls":saturation["formal_finite_abelian_p_groups"],
                      "saturation_elements":saturation["elements_compared_with_all_p_characters"],
                      "lattice_dimension":lattice["a"],
                      "minimum_exact_ratio":lattice["minimum_ratio_exact"],
                      "local_gcd_degrees":local["local_witness"]["successive_gcd_degrees"],
                      "full_FLT_proved":False}))


if __name__ == "__main__":
    main()

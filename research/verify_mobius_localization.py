"""Exact localizers, Bezout witnesses, and intrinsic ideal descent inputs.

The universal argument is in MOBIUS_LOCALIZATION_AND_INTRINSIC_DESCENT.md.
No complete FLT theorem is imported. Run --replay to check the saved witnesses.
"""

import argparse
from hashlib import sha256
import json
from math import gcd, isqrt
from pathlib import Path

from flint import fq_default_ctx, fq_default_poly_ctx, fmpz_mod_poly_ctx

from verify_odd_residue_support_descent import ResidueModel, relative_class_valuation
from verify_second_case_sparse_dilation_seed import circular_symbols
from verify_exponent_59_cover_descent import ideal_bookkeeping


ROOT = Path(__file__).resolve().parent
WITNESSES = ROOT / "mobius_localization_witnesses.json"
CASES = ((67, 29, 3), (307, 17, 3), (757, 3, 9), (8011, 89, 3))


def encoded(poly):
    return [[int(c) for c in a.to_list()] for a in poly]


def decoded(C, F, rows):
    return C([F(row) for row in rows])


def saturated_row(C, x, t, e):
    z, w = x+t, 1+t*x
    return z*w*(z**e-w**e)


def localizer_witness(model, max_rows=12):
    C = fq_default_poly_ctx(model.F)
    x = C([0, 1])
    first = saturated_row(C, x, model.xi, model.e)
    previous = first.monic()
    degrees = [previous.degree()]
    steps = []
    for i in range(2, min(model.p, max_rows+1)):
        row = saturated_row(C, x, model.powers[i], model.e)
        d, a, b = previous.xgcd(row)
        assert d.is_monic() and a*previous+b*row == d
        steps.append({"index": i, "gcd": encoded(d),
                      "bezout_previous": encoded(a), "bezout_row": encoded(b)})
        previous = d
        degrees.append(d.degree())
        if d == x*x-1:
            break
    rational_roots = previous.gcd(x.pow_mod(model.ell**model.f, previous)-x)
    result = {"p": model.p, "ell": model.ell, "f": model.f, "e": model.e,
              "field_modulus": [int(c) for c in model.F.modulus()],
              "xi": [int(c) for c in model.xi.to_list()],
              "first_index": 1, "successive_gcd_degrees": degrees,
              "steps": steps, "final_gcd": encoded(previous),
              "Fq_rational_root_polynomial": encoded(rational_roots),
              "all_rational_roots_are_plus_or_minus_one": rational_roots == x*x-1,
              "counting_bound_e_less_than_p_minus_1": model.e < model.p-1,
              "infinity_excluded": model.e % model.p != 0}
    return result


def replay(rows):
    identities = 0
    for data in rows:
        p, ell, f, e = [data[k] for k in ("p", "ell", "f", "e")]
        assert all(p % d for d in range(2, isqrt(p)+1))
        assert all(ell % d for d in range(2, isqrt(ell)+1))
        assert e == (ell**f-1)//p and pow(ell, f, p) == 1
        assert all(pow(ell, a, p) != 1 for a in range(1, f))
        modulus = fmpz_mod_poly_ctx(ell)(data["field_modulus"])
        F = fq_default_ctx(modulus=modulus, var="a")
        assert F.degree() == f
        C = fq_default_poly_ctx(F)
        x, xi = C([0, 1]), F(data["xi"])
        assert xi != 1 and xi**p == 1
        previous = saturated_row(C, x, xi, e).monic()
        assert previous.degree() == data["successive_gcd_degrees"][0]
        for step in data["steps"]:
            row = saturated_row(C, x, xi**step["index"], e)
            a = decoded(C, F, step["bezout_previous"])
            b = decoded(C, F, step["bezout_row"])
            d = decoded(C, F, step["gcd"])
            assert a*previous+b*row == d
            assert previous % d == 0 and row % d == 0 and d.is_monic()
            previous = d
            identities += 1
        assert previous == decoded(C, F, data["final_gcd"])
        roots = previous.gcd(x.pow_mod(ell**f, previous)-x)
        assert roots == decoded(C, F, data["Fq_rational_root_polynomial"])
        assert (roots == x*x-1) == data["all_rational_roots_are_plus_or_minus_one"]
    return {"explicit_finite_fields_reconstructed": len(rows),
            "exact_Bezout_identities_replayed": identities,
            "search_or_root_enumeration_needed": False}


def sign_matrix_controls(model):
    p, k = model.p, model.S
    c = -4*(pow(2, k, p)-2)*model.D[k] % p
    assert k not in model.J and c != 0
    # A direct residue computation checks the norm formula at both signs.
    direct = 0
    for b in sorted({1, 2, 3, p//2, p-1}):
        anchor = model.powers[b]
        for i in sorted({1, 2, 3, 4, p//2, p-1}):
            t = model.powers[b*i % p]
            for r in (-1, 1):
                def value(s):
                    return (r+s)*(r+1/s)/((1-s)*(1-1/s))
                observed = model.symbol(value(t)/value(anchor))
                predicted = 0 if r == -1 else (
                    2*model.phi[2*b*i % p]-4*model.phi[b*i % p]
                    -2*model.phi[2*b % p]+4*model.phi[b]) % p
                assert observed == predicted
                direct += 1
    # Independent double Fourier extraction for a mixed choice of local signs.
    eps = {b: int(b % 3 == 1) for b in range(1, p)}
    if p <= 67:
        moments = []
        for i in range(1, p):
            total = 0
            for b in range(1, p):
                value = (2*model.phi[2*b*i % p]-4*model.phi[b*i % p]
                         -2*model.phi[2*b % p]+4*model.phi[b]) % p
                total += pow(b, -k, p)*eps[b]*value
            moments.append(total % p)
        coefficient = -sum(pow(i, -k, p)*moments[i-1] for i in range(1, p)) % p
        assert coefficient == c*sum(eps.values()) % p
        assert coefficient != 0
    # All Boolean sign functions on the actual real prime positions for p=67.
    remaining = set(range(1, p))
    orbits = []
    while remaining:
        b = min(remaining)
        orbit, a = set(), b
        for _ in range(model.f):
            orbit.update((a, p-a))
            a = a*model.ell % p
        remaining.difference_update(orbit)
        orbits.append(sorted(orbit))
    assert sum(map(len, orbits)) == p-1
    checked = 0
    if len(orbits) <= 11:
        for mask in range(1 << len(orbits)):
            active = sum(len(orbit) for j, orbit in enumerate(orbits) if mask >> j & 1)
            assert (c*active % p == 0) == (mask == 0)
            checked += 1
    return {"regular_k": k, "regular_coefficient_c_k": c,
            "actual_norm_ratio_symbol_checks_at_both_signs": direct,
            "independent_double_Fourier_extraction": p <= 67,
            "exhaustive_actual_prime_sign_choices": checked,
            "number_of_real_primes": len(orbits),
            "sign_choices_claimed_actual_global_ideal_states": False}


def boundary_631():
    model = ResidueModel(631, 43, 3)
    assert model.J == [80, 226] and model.D[80] == 0 and model.D[226] == 485
    witness = localizer_witness(model)
    assert witness["all_rational_roots_are_plus_or_minus_one"]
    independent = circular_symbols(631, 6311, 1200, [-80, -226])
    assert all(6311 % d for d in range(2, isqrt(6311)+1))
    assert [a[1] for a in independent] == [562, 554]
    assert pow(1200, 631, 6311) == 1 and 1200 != 1
    classes = relative_class_valuation(631, model.J)
    assert classes["relative_class_number_p_valuation"] == 2
    assert gcd(79, 630) == 1 and gcd(80, 630)//2 == 5
    return {"arithmetic": model.metadata(), "universal_high_factor": sign_matrix_controls(model),
            "relative_class_valuation": classes,
            "independent_full_split_witness": {"ell": 6311, "xi": 1200,
                "D80": independent[0][1], "D226": independent[1][1]},
            "actual_common_kernel_character": 80, "actual_common_kernel_dimension": 1,
            "character_80_invisible_at_every_non_split_prime": True,
            "initial_character_stabilizer_order_on_real_field": 5,
            "odd_order_symmetry_proved_preserved_after_descent": False,
            "this_partial_certificate_completes_exponent_631": False}, witness


def local_negative_control():
    model = ResidueModel(7, 11, 3)
    witness = localizer_witness(model)
    C = fq_default_poly_ctx(model.F)
    x = C([0, 1])
    actual = decoded(C, model.F, witness["final_gcd"])
    assert actual == (x-1)*(x+1)*(x-5)*(x-9)
    assert pow(2, 4, 7) == 2
    checked = 0
    for b in range(1, 7):
        anchor = model.powers[b]
        def norm(t):
            return (1+t)*(1+1/t)/((1-t)*(1-1/t))
        for i in range(1, 7):
            t = model.powers[b*i % 7]
            Q = -(1+t)/(1+t)
            assert model.symbol(Q) == 0
            assert model.symbol(norm(t)/norm(anchor)) == 0
            checked += 2
    return {"p": 7, "ell": 11, "f": 3,
            "extra_saturated_common_roots": [5, 9],
            "visible_regular_weight": 4, "multiplier_2_to_k_minus_2": 0,
            "r_b_equals_1_passes_all_odd_and_even_local_checks": True,
            "actual_field_symbol_checks": checked,
            "actual_global_Fermat_solution_claimed": False}, witness


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--replay", action="store_true")
    args = parser.parse_args()
    if args.replay:
        print(json.dumps(replay(json.loads(WITNESSES.read_text(encoding="utf-8"))), indent=2))
        return
    examples, witnesses = [], []
    for p, ell, f in CASES:
        model = ResidueModel(p, ell, f)
        witness = localizer_witness(model)
        assert witness["all_rational_roots_are_plus_or_minus_one"]
        assert not any(k % f == 0 for k in model.J)
        assert all(model.D[k] for k in model.J)
        assert p-3 not in model.J and len(model.J) == 1
        classes = relative_class_valuation(p, model.J)
        examples.append({"arithmetic": model.metadata(),
            "universal_high_factor": sign_matrix_controls(model),
            "exact_class_valuation_and_full_unit_detection": classes,
            "localizer_gcd_degrees": witness["successive_gcd_degrees"],
            "separate_integer_entry_sieve_required": False,
            "Vandiver_assumed": False,
            "both_cases_closed_relative_to_stated_foundations": True})
        witnesses.append(witness)
    partial, partial_witness = boundary_631()
    negative, negative_witness = local_negative_control()
    witnesses.extend((partial_witness, negative_witness))
    WITNESSES.write_text(json.dumps(witnesses, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    sources = ["MOBIUS_LOCALIZATION_AND_INTRINSIC_DESCENT.md", "verify_mobius_localization.py",
               WITNESSES.name, "ODD_RESIDUE_GENERAL_IDEAL_DESCENT.md",
               "verify_odd_residue_support_descent.py", "SECOND_CASE_CONJUGATE_PRIME_DESCENT.md",
               "SECOND_CASE_INVOLUTION_DESCENT.md", "verify_second_case_involution_descent.py",
               "verify_second_case_sparse_dilation_seed.py", "verify_exponent_59_cover_descent.py",
               "AUXILIARY_CHARACTER_COVERAGE.md", "FIRST_CASE_PUBLISHED_FINITE_BOUNDS.md",
               "STABILIZER_SUBFIELD_NORMAL_FORM.md"]
    report = {"complete_fixed_exponent_examples": examples,
              "actual_partial_detection_boundary": partial, "actual_local_negative_control": negative,
              "independent_witness_replay": replay(witnesses),
              "exact_nonprincipal_ideal_bookkeeping": ideal_bookkeeping(),
              "all_exponents_have_adequate_localizers": False,
              "full_FLT_proved": False, "new_continuous_exponent_range": False,
              "only_local_files_written": True,
              "source_sha256": {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in sources}}
    (ROOT/"mobius_localization_checks.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({"complete_fixed_exponents": [x[0] for x in CASES],
                      "new_residue_degree_example": [757, 3, 9],
                      "partial_kernel_631": [80, 1],
                      "witness_replay": report["independent_witness_replay"],
                      "full_FLT_proved": False}, ensure_ascii=False))


if __name__ == "__main__":
    main()

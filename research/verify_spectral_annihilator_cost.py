"""Exact spectral annihilator costs and a conditional descent interface.

No Hecke GRH, all-prime spectral complexity bound, or complete FLT is proved.
"""
from hashlib import sha256
from itertools import combinations, product
from math import factorial
from pathlib import Path
import json

from flint import arb, ctx
from sympy import primerange

from verify_second_case_involution_descent import bernoulli_indices

ROOT = Path(__file__).resolve().parent


def balanced(x, p):
    return (x+p//2) % p-p//2


def root_polynomial(p, roots):
    c = [1]
    for root in roots:
        out = [0]*(len(c)+1)
        for i, x in enumerate(c):
            out[i] = (out[i]-root*x) % p
            out[i+1] = (out[i+1]+x) % p
        c = out
    return c


def exact_balanced_relation(p, roots):
    """Exact minimum C in the nonzero residue classes, for degree <= d."""
    roots = sorted(set(roots))
    d = len(roots)
    assert d >= 1
    P = root_polynomial(p, roots)
    weights = [2**i for i in range(d+1)]
    best = None
    for scalar in range(1, (p+1)//2):
        c = [balanced(scalar*x, p) for x in P]
        if c[0] < 0:
            c = [-x for x in c]
        C = sum(b*abs(x) for b, x in zip(weights, c))
        S = sum(b for b, x in zip(weights, c) if x)
        score = (C, S, tuple(c))
        if best is None or score < best:
            best = score
    C, S, vector = best
    assert any(vector) and any(x % p for x in vector)
    assert all(sum(x*pow(root, i, p) for i, x in enumerate(vector)) % p == 0
               for root in roots)
    A1 = sum(b*x for b, x in zip(weights, vector))
    assert (A1 % p == 0) == (2 in roots)
    rhs = factorial(d+1)*2**(d*(d+1)//2)*p**d
    assert min(p, C)**(d+1) <= rhs
    bound_below_p = rhs < p**(d+1)
    if bound_below_p:
        assert C < p and C**(d+1) <= rhs
    terms = [[b, x] for b, x in zip(weights, vector) if x]
    return {"p": p, "distinct_eigenvalues": roots, "d": d,
            "root_polynomial_mod_p_low_to_high": P,
            "annihilator_terms": terms,
            "minimum_C_in_this_nonzero_scalar_class_family": C,
            "actual_support_sum_S": S, "mixed_cost_H": S*C,
            "weight_one_value_mod_p": A1 % p,
            "Minkowski_bound_power_d_plus_one": rhs,
            "Minkowski_bound_is_strictly_below_p": bound_below_p,
            "smallest_total_lattice_cost_including_p_multiple_class": min(p, C),
            "all_positive_indices_below_p": weights[-1] < p,
            "global_optimality_across_other_supports_claimed": False}


def complete_small_models():
    checked, below, counter = 0, 0, None
    digest = sha256()
    for p, d in ((13, 1), (19, 1), (31, 1), (53, 1),
                 (13, 2), (19, 2), (31, 2), (53, 2), (97, 2),
                 (13, 3), (19, 3), (13, 4)):
        assert 2**d < p or (p, d) == (13, 4)
        for roots in combinations(range(1, p), d):
            row = exact_balanced_relation(p, roots)
            checked += 1
            below += row["Minkowski_bound_is_strictly_below_p"]
            if counter is None and row["minimum_C_in_this_nonzero_scalar_class_family"] > p:
                counter = row
            digest.update(json.dumps(
                [p, roots, row["minimum_C_in_this_nonzero_scalar_class_family"],
                 row["Minkowski_bound_is_strictly_below_p"]],
                separators=(",", ":")).encode())
    assert counter is not None
    return {"all_distinct_eigenvalue_models_checked": checked,
            "models_with_bound_below_p": below,
            "complete_model_table_sha256": digest.hexdigest(),
            "p_multiple_lattice_class_negative_control": counter,
            "models_not_claimed_actual_Fermat_spectra": True}


def exact_extended_relation(p, roots, N):
    """Exhaust all nonzero kernel classes, including surplus coefficients."""
    roots = sorted(set(roots))
    d = len(roots)
    assert N > d
    P = root_polynomial(p, roots)
    r = N-d
    weights = [2**i for i in range(N)]
    best, checked = None, 0
    for q in product(range(p), repeat=r):
        first = next((x for x in q if x), None)
        if first is None or first > p//2:
            continue  # Exactly one of q and -q.
        residues = [0]*N
        for i, x in enumerate(P):
            for j, y in enumerate(q):
                residues[i+j] = (residues[i+j]+x*y) % p
        c = [balanced(x, p) for x in residues]
        if next(x for x in c if x) < 0:
            c = [-x for x in c]
        C = sum(b*abs(x) for b, x in zip(weights, c))
        S = sum(b for b, x in zip(weights, c) if x)
        score = (C, S, tuple(c))
        best = score if best is None or score < best else best
        checked += 1
    assert checked == (p**r-1)//2
    C, S, c = best
    assert all(sum(x*pow(root, i, p) for i, x in enumerate(c)) % p == 0
               for root in roots)
    rhs = factorial(N)*2**(N*(N-1)//2)*p**d
    assert min(p, C)**N <= rhs
    if rhs < p**N:
        assert C < p and C**N <= rhs
    # The original degree-d family remains admissible after appending zeros.
    baseline = exact_balanced_relation(p, roots)
    assert C <= baseline["minimum_C_in_this_nonzero_scalar_class_family"]
    return {"p": p, "distinct_eigenvalues": roots, "d": d, "N": N,
            "nonzero_kernel_classes_checked_up_to_sign": checked,
            "minimum_C_on_extended_support": C,
            "minimum_C_on_degree_d_support":
                baseline["minimum_C_in_this_nonzero_scalar_class_family"],
            "annihilator_terms": [[b, x] for b, x in zip(weights, c) if x],
            "S": S, "H": S*C,
            "all_positive_indices_below_p": weights[-1] < p,
            "Minkowski_bound_power_N": rhs,
            "Minkowski_bound_is_strictly_below_p": rhs < p**N,
            "global_optimality_across_other_supports_claimed": False}


def extended_coefficient_models():
    rows, classes = [], 0
    digest = sha256()
    for p, d, N in ((7, 1, 3), (13, 2, 4), (17, 1, 4)):
        for roots in combinations(range(1, p), d):
            row = exact_extended_relation(p, roots, N)
            assert row["all_positive_indices_below_p"]
            classes += row["nonzero_kernel_classes_checked_up_to_sign"]
            rows.append(row)
            digest.update(json.dumps(row, sort_keys=True).encode())
    improvements = [row for row in rows if row["minimum_C_on_extended_support"]
                    < row["minimum_C_on_degree_d_support"]]
    assert improvements
    return {"complete_spectral_models": len(rows),
            "nonzero_kernel_classes_up_to_sign": classes,
            "strict_C_improvement_models": len(improvements),
            "first_strict_improvement": improvements[0],
            "model_records": rows,
            "model_records_sha256": digest.hexdigest(),
            "models_not_claimed_actual_Fermat_spectra": True}


def actual_spectra():
    records, prime_count, regular = [], 0, 0
    for p in primerange(13, 10001):
        prime_count += 1
        J = bernoulli_indices(p)
        if not J:
            regular += 1
            continue
        eigenvalues = sorted({pow(2, p-j, p) for j in J})
        row = exact_balanced_relation(p, eigenvalues)
        row["fresh_full_J"] = J
        assert row["all_positive_indices_below_p"]
        assert all(sum(c*pow(b, p-j, p) for b, c in row["annihilator_terms"]) % p == 0
                   for j in J)
        records.append(row)
    extra = []
    for p in (16843, 89209):
        J = bernoulli_indices(p)
        row = exact_balanced_relation(p, {pow(2, p-j, p) for j in J})
        row["fresh_full_J"] = J
        assert row["all_positive_indices_below_p"]
        extra.append(row)
    by_p = {r["p"]: r for r in records+extra}
    assert by_p[631]["annihilator_terms"] == [[1, 11], [2, -7], [4, -4]]
    selected = [by_p[p] for p in (37, 157, 631, 2003, 4001, 8191, 16843, 89209)]
    return {"all_primes_13_to_10000": prime_count,
            "regular_primes_in_range": regular,
            "actual_irregular_spectral_records": records,
            "selected_fixed_examples": selected,
            "additional_prime_records": extra,
            "actual_aliasing_examples_in_range": [
                [r["p"], r["fresh_full_J"], r["distinct_eigenvalues"]]
                for r in records if len(r["fresh_full_J"]) > r["d"]],
            "all_prime_spectral_complexity_upper_bound_inferred": False}


def alias_and_weight_one_controls():
    p = 31
    rows = []
    for omega in ([3, 13, 23], [11, 21]):
        roots = {pow(2, u, p) for u in omega}
        assert len(roots) == 1
        row = exact_balanced_relation(p, roots)
        assert all(sum(c*pow(b, u, p) for b, c in row["annihilator_terms"]) % p == 0
                   for u in omega)
        rows.append({"formal_odd_weights": omega, "cost_record": row,
                     "actual_cyclotomic_class_spectrum_claimed": False})
    assert rows[0]["cost_record"]["weight_one_value_mod_p"] != 0
    assert rows[1]["cost_record"]["weight_one_value_mod_p"] == 0
    return rows


def logarithmic_cost_models():
    """Real p=exp(L) parameter models, never claimed to be actual primes."""
    ctx.prec = 256
    rows = []
    for L, d, N in ((100, 18, 49), (1000, 180, 481), (10000, 1803, 4809)):
        L = arb(L)
        assert d*8*arb(2).log() <= L
        assert (N-1)*3*arb(2).log() < L <= N*3*arb(2).log()
        assert N > d
        logS = N*arb(2).log()+(1-arb(2)**(-N)).log()
        logC_over_p = (arb(N+1).lgamma()/N
                      +arb(N-1)/2*arb(2).log()+(arb(d)/N-1)*L)
        small = (-L).exp()
        denominator = (1-2*N*small).log()
        a = arb(108).log()+logS+logC_over_p+8*L.log()
        b = arb(54).log()+logS-L+(1-small).log()
        log_first_ratio = a+(1+(b-a).exp()).log()-3*denominator
        c = arb(12).log()+logC_over_p
        e = arb(12).log()-L-8*L.log()+(1-small).log()
        log_second_ratio = c+(1+(e-c).exp()).log()-denominator
        assert log_first_ratio.is_finite() and log_second_ratio.is_finite()
        assert d*arb(2).log() < L and logC_over_p < 0
        if L > 100:
            assert log_first_ratio < 0 and log_second_ratio < 0
        else:
            assert log_first_ratio > 0  # Asymptotic condition is not a finite threshold.
        rows.append({"log_p_model": str(L), "d_model": d, "N_model": N,
                     "log_Minkowski_C_over_p": str(logC_over_p),
                     "log_first_strict_condition_ratio": str(log_first_ratio),
                     "log_second_strict_condition_ratio": str(log_second_ratio),
                     "actual_prime_or_Hecke_value_claimed": False})
    threshold = 1/(6*arb(2).log())
    chosen_kappa = 1/(8*arb(2).log())
    assert chosen_kappa < threshold
    assert abs(arb(1)/2-3*chosen_kappa*arb(2).log()-arb(1)/8) < arb(2)**(-200)
    return {"kappa_upper_threshold": str(threshold),
            "chosen_kappa": str(chosen_kappa),
            "d_at_most_log_base_two_p_over_eight_is_strictly_admissible": True,
            "parameter_models": rows,
            "GRH_verified_by_parameter_models": False}


def main():
    models = complete_small_models()
    extended = extended_coefficient_models()
    actual = actual_spectra()
    alias = alias_and_weight_one_controls()
    bounds = logarithmic_cost_models()
    sources = [
        "SPECTRAL_ANNIHILATOR_COST_AND_CONDITIONAL_DESCENT.md",
        "verify_spectral_annihilator_cost.py",
        "FIRST_CASE_CYCLOTOMIC_LAYER_AND_EXACT_LOCAL_CERTIFICATES.md",
        "first_case_cyclotomic_layer_checks.json",
        "FIRST_CASE_MONOMIAL_CORRECTION_AND_COMMON_AUXILIARIES.md",
        "INTEGER_ANNIHILATORS_AND_WEIGHTED_LOCALIZATION.md",
        "KUMMER_TWIST_DENSITY_AND_CUBIC_DETECTOR_BRIDGE.md",
        "FIRST_CASE_CUMULANT_RESULTANTS.md",
        "FIRST_CASE_LOCAL_LOG.md",
        "FIRST_CASE_ORBIT_RANK.md",
        "verify_second_case_involution_descent.py",
    ]
    report = {
        "complete_small_eigenvalue_models": models,
        "surplus_coefficient_models": extended,
        "actual_Bernoulli_spectral_costs": actual,
        "aliasing_and_weight_one_formal_controls": alias,
        "growing_complexity_size_models": bounds,
        "proved_in_companion_manuscript": {
            "explicit_cost_from_number_of_distinct_base_two_eigenvalues": True,
            "lattice_volume_argument_given_without_black_box_existence_claim": True,
            "nonzero_mod_p_condition_C_less_than_p_retained": True,
            "exact_scalar_enumeration_minimizes_C_on_this_fixed_support": True,
            "extra_coefficients_upgrade_spectral_bound_to_constant_times_log_p": True,
            "uniform_GRH_auxiliary_window_p_squared_log_p_to_eight": True,
            "both_cases_conditional_on_Hecke_GRH_and_growing_spectral_bound": True},
        "GRH_assumed_as_unconditional_theorem": False,
        "all_prime_spectral_complexity_bound_proved": False,
        "single_irregular_index_first_case_claimed_new_coverage": False,
        "new_continuous_exponent_range": False,
        "full_FLT_proved": False,
        "source_sha256": {n: sha256((ROOT/n).read_bytes()).hexdigest() for n in sources},
    }
    (ROOT/"spectral_annihilator_cost_checks.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({
        "complete_small_spectral_models": models["all_distinct_eigenvalue_models_checked"],
        "surplus_coefficient_models": extended["complete_spectral_models"],
        "surplus_kernel_classes_up_to_sign": extended["nonzero_kernel_classes_up_to_sign"],
        "actual_primes_scanned": actual["all_primes_13_to_10000"],
        "actual_irregular_spectra": len(actual["actual_irregular_spectral_records"]),
        "selected_costs": [[r["p"], r["d"], r["minimum_C_in_this_nonzero_scalar_class_family"],
                            r["mixed_cost_H"]] for r in actual["selected_fixed_examples"]],
        "full_FLT_proved": False}))


if __name__ == "__main__":
    main()

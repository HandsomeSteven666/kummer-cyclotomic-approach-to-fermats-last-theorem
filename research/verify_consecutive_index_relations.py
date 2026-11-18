"""Consecutive-index lattice relations and their conditional descent costs.

Finite computations do not establish GRH or an all-prime irregularity bound.
"""
from hashlib import sha256
from itertools import combinations, product
from math import factorial, ceil, log
from pathlib import Path
import json

from flint import arb, ctx, fmpz_mat
from sympy import primerange

from verify_second_case_involution_descent import bernoulli_indices

ROOT = Path(__file__).resolve().parent


def rref_mod(rows, p, N):
    rows = [[x % p for x in row] for row in rows]
    assert all(len(row) == N for row in rows)
    pivots, h = [], 0
    for j in range(N):
        pivot = next((i for i in range(h, len(rows)) if rows[i][j]), None)
        if pivot is None:
            continue
        rows[h], rows[pivot] = rows[pivot], rows[h]
        inv = pow(rows[h][j], -1, p)
        rows[h] = [x*inv % p for x in rows[h]]
        for i in range(len(rows)):
            if i != h and rows[i][j]:
                a = rows[i][j]
                rows[i] = [(x-a*y) % p for x, y in zip(rows[i], rows[h])]
        pivots.append(j)
        h += 1
        if h == len(rows):
            break
    return rows[:h], pivots


def evaluation_matrix(p, omega, N):
    assert 1 <= N < p
    return [[pow(b, u, p) for b in range(1, N+1)] for u in omega]


def lattice_and_kernel(p, omega, N):
    A = evaluation_matrix(p, omega, N)
    R, pivots = rref_mod(A, p, N)
    free = [j for j in range(N) if j not in pivots]
    B, kernel = [], []
    for j in pivots:
        v = [0]*N
        v[j] = p
        B.append(v)
    for j in free:
        v = [0]*N
        v[j] = 1
        for i, pivot in enumerate(pivots):
            v[pivot] = -R[i][j]
        B.append(v)
        kernel.append(v)
    assert abs(int(fmpz_mat(B).det())) == p**len(pivots)
    assert all(sum(a*x for a, x in zip(row, v)) % p == 0
               for row in A for v in B)
    return B, kernel, len(pivots)


def cost_row(p, omega, c, rho):
    N = len(c)
    terms = [[b, x] for b, x in enumerate(c, 1) if x]
    C = sum(b*abs(x) for b, x in terms)
    S = sum(b for b, x in terms)
    assert terms and any(x % p for x in c)
    assert all(sum(x*pow(b, u, p) for b, x in terms) % p == 0 for u in omega)
    rhs = factorial(N)**2*p**rho
    return {"p": p, "odd_weights": list(omega), "N": N, "matrix_rank_rho": rho,
            "annihilator_terms": terms, "C": C, "S": S, "H": S*C,
            "weight_one_value_mod_p": sum(b*x for b, x in terms) % p,
            "Minkowski_bound_power_N": rhs,
            "Minkowski_bound_below_p": rhs < p**N}


def exact_minimum(p, omega, N):
    _, kernel, rho = lattice_and_kernel(p, omega, N)
    if not kernel:
        return {"p": p, "odd_weights": list(omega), "N": N,
                "matrix_rank_rho": rho, "full_column_rank": True,
                "Minkowski_bound_below_p": False,
                "nonzero_mod_p_relation_exists": False}
    best, checked = None, 0
    for q in product(range(p), repeat=len(kernel)):
        first = next((x for x in q if x), None)
        if first is None or first > p//2:
            continue
        c = [sum(a*v[j] for a, v in zip(q, kernel)) % p for j in range(N)]
        c = [(x+p//2) % p-p//2 for x in c]
        if next(x for x in c if x) < 0:
            c = [-x for x in c]
        C = sum((j+1)*abs(x) for j, x in enumerate(c))
        S = sum(j+1 for j, x in enumerate(c) if x)
        score = (C, S, tuple(c))
        best = score if best is None or score < best else best
        checked += 1
    assert checked == (p**len(kernel)-1)//2
    C, S, c = best
    row = cost_row(p, omega, c, rho)
    assert min(p, C)**N <= row["Minkowski_bound_power_N"]
    if row["Minkowski_bound_below_p"]:
        assert C < p and C**N <= row["Minkowski_bound_power_N"]
    row["nonzero_kernel_classes_checked_up_to_sign"] = checked
    row["minimum_C_on_this_fixed_support"] = True
    return row


def complete_models():
    rows, digest = [], sha256()
    classes = 0
    for p, card, N in ((7, 1, 3), (11, 2, 3), (13, 2, 4),
                       (13, 3, 3), (17, 1, 4), (19, 3, 4)):
        odds = range(3, p-1, 2)
        for omega in combinations(odds, card):
            row = exact_minimum(p, omega, N)
            rows.append(row)
            classes += row.get("nonzero_kernel_classes_checked_up_to_sign", 0)
            digest.update(json.dumps(row, sort_keys=True).encode())
    controls = [exact_minimum(13, [3, 5, 7], 3),
                exact_minimum(13, [3], 2),
                exact_minimum(31, [3, 13, 23], 3)]
    assert controls[0]["full_column_rank"]
    assert controls[-1]["matrix_rank_rho"] == 2
    return {"complete_odd_spectral_models": len(rows),
            "nonzero_kernel_classes_up_to_sign": classes,
            "full_column_rank_models": sum(r.get("full_column_rank", False) for r in rows),
            "complete_table_sha256": digest.hexdigest(),
            "rank_and_trivial_class_controls": controls,
            "formal_models_not_claimed_actual_Fermat_spectra": True}


def lll_candidate(p, J):
    omega = [p-j for j in J]
    r = len(omega)
    N = max(r+1, ceil(r*log(p)/4))
    assert N >= arb(r)*arb(p).log()/4
    B, kernel, rho = lattice_and_kernel(p, omega, N)
    assert kernel and rho <= r
    weighted = fmpz_mat([[b*x for b, x in enumerate(v, 1)] for v in B])
    reduced = weighted.lll()
    candidates = []
    for i in range(N):
        y = [int(reduced[i, j]) for j in range(N)]
        assert all(x % (j+1) == 0 for j, x in enumerate(y))
        c = [x//(j+1) for j, x in enumerate(y)]
        if not any(x % p for x in c):
            continue
        if next(x for x in c if x) < 0:
            c = [-x for x in c]
        row = cost_row(p, omega, c, rho)
        candidates.append(row)
    assert candidates
    row = min(candidates, key=lambda a:(a["H"], a["C"], a["annihilator_terms"]))
    row["fresh_full_J"] = J
    row["rank_upper_bound_r"] = r
    row["LLL_used_only_for_candidate_discovery"] = True
    row["global_cost_optimality_claimed"] = False
    return row


def actual_models():
    previous = json.loads((ROOT/"spectral_annihilator_cost_checks.json").read_text(
        encoding="utf-8"))
    old_rows = previous["actual_Bernoulli_spectral_costs"]["actual_irregular_spectral_records"]
    old_by_p = {row["p"]: row for row in old_rows}
    rows = []
    primes, regular = 0, 0
    for p in primerange(13, 10001):
        primes += 1
        J = bernoulli_indices(p)
        if not J:
            regular += 1
            continue
        assert J == old_by_p[p]["fresh_full_J"]
        row = lll_candidate(p, J)
        row["old_power_two_support_H"] = old_by_p[p]["mixed_cost_H"]
        rows.append(row)
    extra = [lll_candidate(p, bernoulli_indices(p)) for p in (16843, 89209)]
    selected = [row for row in rows+extra if row["p"] in
                (37, 157, 617, 631, 2003, 4001, 8191, 16843, 89209)]
    return {"actual_primes_13_to_10000": primes, "regular_primes": regular,
            "actual_irregular_records": rows, "additional_records": extra,
            "selected_examples": selected,
            "strict_H_improvements_over_previous_fixed_support":
                sum(row["H"] < row["old_power_two_support_H"] for row in rows),
            "all_prime_rank_or_irregularity_upper_bound_inferred": False}


def cost_and_prime_power_controls():
    ctx.prec = 256
    models = []
    # Boundary r = p^(1/4) / (log p)^a; models are real, not actual prime spectra.
    for L, a in ((1000, 2), (10000, 2), (1000, 1), (10000, 1)):
        L, a = arb(L), arb(a)
        log_r = L/4-a*L.log()
        # Continuum optimum N=r log(p)/4. The integer ceiling is not
        # substituted by a real value in the proof; here it only diagnoses scale.
        log_N = log_r+L.log()-arb(4).log()
        log_H_upper_continuum = 4+4*log_N-arb(2).log()
        log_analytic_ratio = log_H_upper_continuum+2*L.log()-L
        expected = 4-9*arb(2).log()+(6-4*a)*L.log()
        assert abs(log_analytic_ratio-expected) < arb(2)**(-200)
        if a == 2:
            assert log_analytic_ratio < 0
        else:
            assert log_analytic_ratio > 0
        models.append({"log_p": str(L), "logarithmic_rank_denominator_power": str(a),
                       "log_continuum_H_log_p_squared_over_p": str(log_analytic_ratio),
                       "integer_ceiling_or_actual_prime_claimed": False})
    exponent_models = []
    for alpha, D, good in ((arb(1)/5, arb(21)/10, True),
                           (arb(1)/6, arb(7)/3, False),
                           (arb(3)/20, arb(12)/5, False),
                           (arb(1)/8, arb(12)/5, True)):
        margin = 3-D-4*alpha
        assert (margin > 0) == good
        exponent_models.append({"alpha": str(alpha), "D": str(D),
                                "strict_cubic_margin": str(margin),
                                "strict_margin_positive": good,
                                "mixed_Hecke_density_proved": False})
    integer_models = []
    ctx.prec = 512
    for L, a in ((100, 2), (1000, 2), (100, 1), (1000, 1)):
        L, a = arb(L), arb(a)
        r_real = (L/4-a*L.log()).exp()
        r = int(r_real.floor().unique_fmpz())
        assert r <= r_real < r+1
        N = int((arb(r)*L/4).ceil().unique_fmpz())
        assert N > r and N-1 < arb(r)*L/4 <= N
        assert arb(N).log() < L
        logC = 2*arb(N+1).lgamma()/N+arb(r)*L/N
        logS = arb(N).log()+arb(N+1).log()-arb(2).log()
        log_ratio = logS+logC+2*L.log()-L
        assert log_ratio.is_finite()
        if a == 2:
            assert log_ratio < 0
        else:
            assert log_ratio > 0
        integer_models.append({"log_p_real_model": str(L),
                               "rank_denominator_log_power": str(a),
                               "integer_r": r, "integer_N": N,
                               "log_exact_factorial_H_bound_times_log_p_squared_over_p":
                                   str(log_ratio),
                               "actual_prime_or_GRH_threshold_claimed": False})
    # Elementary finite check of the rational-prime-power deletion accounting.
    primes = list(primerange(2, 1001))
    repeated = []
    deletion_constant = 4*arb(2).log()+24/arb(1).exp()
    for Y in (100, 1000, 10000, 100000, 1000000):
        total = arb(0)
        terms = 0
        for q in primes:
            power = q*q
            while power <= Y:
                total += arb(q).log()
                terms += 1
                power *= q
        assert total.is_finite() and total > 0
        assert total < deletion_constant*arb(Y).sqrt()
        repeated.append({"Y": Y, "prime_power_terms": terms,
                         "weighted_sum": str(total),
                         "sum_over_sqrt_Y": str(total/arb(Y).sqrt())})
    return {"asymptotic_logarithmic_scale_controls": models,
            "exact_integer_ceiling_real_parameter_models": integer_models,
            "density_interface_exponent_margins": exponent_models,
            "elementary_uniform_prime_power_deletion_constant": str(deletion_constant),
            "rational_prime_power_accounting": repeated,
            "finite_prime_power_sums_claimed_uniform_proof": False}


def main():
    models = complete_models()
    actual = actual_models()
    bounds = cost_and_prime_power_controls()
    sources = [
        "CONSECUTIVE_INDEX_RELATIONS_AND_POLYNOMIAL_SPECTRA.md",
        "verify_consecutive_index_relations.py",
        "SPECTRAL_ANNIHILATOR_COST_AND_CONDITIONAL_DESCENT.md",
        "SHORT_ODD_RELATIONS_AND_UNRESTRICTED_STATE_LOCALIZATION.md",
        "SECOND_CASE_CONJUGATE_PRIME_DESCENT.md",
        "spectral_annihilator_cost_checks.json",
        "INTEGER_ANNIHILATORS_AND_WEIGHTED_LOCALIZATION.md",
        "FIRST_CASE_MONOMIAL_CORRECTION_AND_COMMON_AUXILIARIES.md",
        "KUMMER_TWIST_DENSITY_AND_CUBIC_DETECTOR_BRIDGE.md",
        "FIRST_CASE_ORBIT_RANK.md",
        "LINEAR_REGULAR_UNIT_BLOCKS_AND_TARGET_MASS.md",
        "verify_second_case_involution_descent.py",
    ]
    report = {"complete_small_models": models, "actual_consecutive_index_models": actual,
              "cost_and_prime_power_controls": bounds,
              "proved_in_companion_manuscript": {
                  "rank_sensitive_consecutive_lattice_cost": True,
                  "elementary_rational_prime_power_bound_O_sqrt_Y": True,
                  "GRH_uniform_event_error_O_sqrt_Y_log_p": True,
                  "polynomial_irregularity_family_conditional_descent": True,
                  "mixed_density_interface_without_GRH_as_separate_assumption": True},
              "GRH_proved": False, "all_prime_irregularity_upper_bound_proved": False,
              "fourth_power_cost_order_already_in_earlier_subset_argument": True,
              "same_GRH_small_spectrum_scale_present_in_earlier_manuscript": True,
              "new_asymptotic_family_beyond_all_earlier_manuscripts_claimed": False,
              "new_unconditional_continuous_exponent_range": False,
              "full_FLT_proved": False,
              "source_sha256": {n: sha256((ROOT/n).read_bytes()).hexdigest() for n in sources}}
    (ROOT/"consecutive_index_relation_checks.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({"complete_models": models["complete_odd_spectral_models"],
                      "kernel_classes": models["nonzero_kernel_classes_up_to_sign"],
                      "actual_irregular_spectra": len(actual["actual_irregular_records"]),
                      "strict_H_improvements":
                          actual["strict_H_improvements_over_previous_fixed_support"],
                      "selected_costs": [[r["p"], r["N"], r["C"], r["S"], r["H"]]
                                         for r in actual["selected_examples"]],
                      "full_FLT_proved": False}))


if __name__ == "__main__":
    main()

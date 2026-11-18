"""Unconditional first-case support criterion and geometric spectral bounds.

Formal polynomial/rank models are not Fermat solutions or actual class groups.
"""
from hashlib import sha256
from pathlib import Path
import json

from flint import fmpz_mod_poly_ctx, fmpz_poly
from sympy import primerange

from verify_consecutive_index_relations import rref_mod
from verify_second_case_involution_descent import bernoulli_indices

ROOT = Path(__file__).resolve().parent


def subsets_with_sum_at_most(limit, first=1, current=()):
    for b in range(first, limit+1):
        out = current+(b,)
        yield out
        yield from subsets_with_sum_at_most(limit-b, b+1, out)


def obstruction_columns(p, t, I):
    """Columns of the denominator-cleared necessary identity, mod X^p-1."""
    ring = fmpz_mod_poly_ctx(p)
    X = ring([0, 1])
    factors, G = [], ring([1])
    for b in I:
        A = t+(1-t)*X**b
        B = 1-t+t*X**b
        factors.append(A*B)
        G *= A*B
    columns = []
    for b, factor in zip(I, factors):
        Q, rem = divmod(G, factor)
        assert not rem
        P = b*(X**b*Q-G)
        residue = P % (X**p-1)
        columns.append([int(residue[k]) for k in range(p)])
    matrix = [[col[k] for col in columns] for k in range(p)]
    _, pivots = rref_mod(matrix, p, len(I))
    return len(pivots), columns


def no_wrap_polynomial_models():
    digest, checked, supports = sha256(), 0, 0
    for p in primerange(7, 44):
        for I in subsets_with_sum_at_most((p-1)//2):
            supports += 1
            assert 2*sum(I) <= p-1
            for t in range(2, p):
                if 2*t % p == 1:
                    continue
                rank, cols = obstruction_columns(p, t, I)
                assert rank == len(I), (p, t, I, rank)
                digest.update(json.dumps([p, t, I, rank, cols],
                                         separators=(",", ":")).encode())
                checked += 1
    controls = []
    for p, t, I in ((13, 2, tuple(range(1, 7))),
                    (19, 2, tuple(range(1, 10)))):
        rank, cols = obstruction_columns(p, t, I)
        assert 2*sum(I) > p-1
        assert rank < len(I)
        controls.append({"p": p, "t": t, "support": list(I),
                         "twice_support_sum": 2*sum(I),
                         "formal_mod_X_p_minus_one_rank": rank,
                         "number_of_columns": len(I),
                         "Fermat_solution_or_actual_class_relation_claimed": False})
    return {"supports_checked": supports,
            "all_allowed_parameter_support_models": checked,
            "complete_model_sha256": digest.hexdigest(),
            "wrapped_degree_rank_drop_controls": controls,
            "formal_models_not_Fermat_solutions": True}


def maximum_geometric_length(p, a):
    budget = (p-1)//2
    total, b, m = 0, 1, 0
    while total+b <= budget:
        total += b
        b *= a
        m += 1
    assert 2*total <= p-1 < 2*(total+b)
    return m, total


def exact_geometric_controls():
    checked = 0
    digest = sha256()
    for p in primerange(7, 1001):
        for a in range(2, min(p, 32)):
            m, S = maximum_geometric_length(p, a)
            assert 2*a**m <= 2+(a-1)*(p-1)
            assert 2*a**(m+1) > 2+(a-1)*(p-1)
            if a == 2:
                assert m == (p+1).bit_length()-2
            checked += 1
            digest.update(json.dumps([p, a, m, S]).encode())
    # Pure spectral controls, explicitly not actual irregular spectra.
    controls = []
    for p, omega in ((31, [3, 13, 23]), (127, list(range(3, 116, 14)))):
        lambdas = sorted({pow(2, u, p) for u in omega})
        d = len(lambdas)
        I = [2**i for i in range(d+1)]
        R, pivots = rref_mod([[pow(b, u, p) for b in I] for u in omega], p, len(I))
        m, _ = maximum_geometric_length(p, 2)
        assert d < m and len(pivots) == d and 2*sum(I) <= p-1
        controls.append({"p": p, "formal_odd_weights": omega,
                         "distinct_base_two_eigenvalues": lambdas,
                         "d": d, "required_first_case_minimum": m,
                         "annihilator_support": I,
                         "twice_support_sum": 2*sum(I),
                         "actual_cyclotomic_spectrum_claimed": False})
    return {"geometric_integer_bounds_checked": checked,
            "bounds_digest": digest.hexdigest(),
            "aliasing_controls": controls}


def actual_spectra():
    previous = json.loads((ROOT/"consecutive_index_relation_checks.json").read_text(
        encoding="utf-8"))
    previous_rows = previous["actual_consecutive_index_models"]["actual_irregular_records"]
    previous_by_p = {r["p"]: r for r in previous_rows}
    rows = []
    primes, regular = 0, 0
    for p in primerange(13, 10001):
        primes += 1
        J = bernoulli_indices(p)
        if not J:
            regular += 1
            continue
        old = previous_by_p[p]
        assert old["fresh_full_J"] == J
        omega = [p-j for j in J]
        d = len({pow(2, u, p) for u in omega})
        m, S_max = maximum_geometric_length(p, 2)
        I = [2**i for i in range(d+1)]
        row = {"p": p, "fresh_full_J": J, "base_two_distinct_eigenvalues": d,
               "first_case_necessary_geometric_minimum": m,
               "geometric_first_case_exclusion": d < m,
               "polynomial_annihilator_twice_support_sum": 2*sum(I),
               "previous_actual_relation_twice_support_sum": 2*old["S"],
               "previous_actual_relation_gives_unconditional_first_case_exclusion":
                   2*old["S"] <= p-1}
        assert row["geometric_first_case_exclusion"]
        assert row["polynomial_annihilator_twice_support_sum"] <= p-1
        assert row["previous_actual_relation_gives_unconditional_first_case_exclusion"]
        rows.append(row)
    extra = []
    for p in (16843, 89209, 131071):
        J = bernoulli_indices(p)
        d = len({pow(2, p-j, p) for j in J})
        m, S = maximum_geometric_length(p, 2)
        assert d < m
        extra.append({"p": p, "fresh_full_J": J, "d_2": d,
                      "first_case_necessary_minimum": m,
                      "geometric_first_case_exclusion": True})
    return {"primes_13_to_10000": primes, "regular_primes": regular,
            "actual_irregular_records": rows, "additional_examples": extra,
            "new_unconditional_continuous_exponent_range": False}


def overlap_and_asymptotic_controls():
    # The old +/-1 subset construction already gives the same fourth-power order.
    older = (ROOT/"SHORT_ODD_RELATIONS_AND_UNRESTRICTED_STATE_LOCALIZATION.md").read_text(
        encoding="utf-8")
    old_grh = (ROOT/"SECOND_CASE_CONJUGATE_PRIME_DESCENT.md").read_text(encoding="utf-8")
    assert "2^N>p^r" in older and "B_0^2=O(p^" in older
    assert "log p)^6=o(p)" in old_grh
    return {"fourth_power_cost_order_already_present_in_earlier_subset_argument": True,
            "r_fourth_log_p_sixth_GRH_comparison_already_present": True,
            "phase_50_logarithmic_d_first_case_becomes_unconditional": True,
            "second_case_GRH_or_detection_gap_removed": False}


def second_case_local_degeneracy_models():
    """Exact cyclotomic resultants, not Fermat or global ideal-power models."""
    def vp(n, p):
        n = abs(int(n))
        assert n
        v = 0
        while n % p == 0:
            n //= p
            v += 1
        return v

    digest, odd_count, even_count = sha256(), 0, 0

    def record_norm(n):
        n = abs(int(n))
        data = n.to_bytes(max(1, (n.bit_length()+7)//8), "big")
        digest.update(len(data).to_bytes(8, "big"))
        digest.update(data)

    for p in primerange(5, 32):
        X = fmpz_poly([0, 1])
        Phi = fmpz_poly([1]*p)
        h = (p-1)//2
        ts = {b: 2-X**b-X**(p-b) for b in range(1, h+1)}
        norm_t = {b: int(Phi.resultant(ts[b])) for b in ts}
        assert all(n == p*p for n in norm_t.values())
        difference_norms = {}
        for i in range(1, h+1):
            for j in range(i+1, h+1):
                n = int(Phi.resultant(ts[j]-ts[i]))
                assert n == p*p
                difference_norms[i, j] = n
                record_norm(n)

        for e in (1, 2):
            s = p**(p*e-1)
            y, L = s-1, (p-1)*(p*e-1)
            assert y**p < y**p+1 < (y+1)**p
            expected_norm_alpha = (1+y**p)//s
            assert (1+y**p) % s == 0
            unit_norm = {}
            for b in range(1, p):
                norm_alpha = int(Phi.resultant(1+y*X**b))
                denominator_norm = int(Phi.resultant(1-s-X**b))
                plus_norm = int(Phi.resultant(1+X**b))
                assert norm_alpha == expected_norm_alpha
                assert norm_alpha % p == 0 and vp(norm_alpha//p, p) == 0
                assert plus_norm == 1
                odd_depth = (p-1)*vp(s, p)+vp(plus_norm, p)-vp(denominator_norm, p)
                assert odd_depth == L-1 > 2*(p-1)
                if b <= h:
                    unit_norm[b] = (norm_alpha//p)**2
                for n in (norm_alpha, denominator_norm, plus_norm):
                    record_norm(n)
                odd_count += 1
            for (i, j), n in difference_norms.items():
                even_depth = (2*(p-1)*vp(s, p)+vp(n, p)
                              -vp(norm_t[i], p)-vp(norm_t[j], p)
                              -vp(unit_norm[j], p))
                assert even_depth == 2*L-2 > 2*(p-1)
                even_count += 1
    return {"odd_ratio_exact_norm_models": odd_count,
            "even_ratio_exact_norm_models": even_count,
            "model_primes": list(primerange(5, 32)),
            "e_values": [1, 2],
            "exact_resultant_digest": digest.hexdigest(),
            "all_have_local_pth_roots_by_proved_Hensel_bound": True,
            "actual_Fermat_solutions_claimed": False,
            "global_cyclotomic_ideal_powers_claimed": False,
            "new_second_case_exclusion_claimed": False}


def main():
    polynomial = no_wrap_polynomial_models()
    geometry = exact_geometric_controls()
    actual = actual_spectra()
    overlap = overlap_and_asymptotic_controls()
    local_degeneracy = second_case_local_degeneracy_models()
    sources = [
        "FIRST_CASE_SHORT_SUPPORT_AND_GEOMETRIC_SPECTRA.md",
        "verify_first_case_support_annihilators.py",
        "FIRST_CASE_ORBIT_RANK.md",
        "SHORT_ODD_RELATIONS_AND_UNRESTRICTED_STATE_LOCALIZATION.md",
        "SECOND_CASE_CONJUGATE_PRIME_DESCENT.md",
        "INTEGER_ANNIHILATORS_AND_WEIGHTED_LOCALIZATION.md",
        "SPECTRAL_ANNIHILATOR_COST_AND_CONDITIONAL_DESCENT.md",
        "CONSECUTIVE_INDEX_RELATIONS_AND_POLYNOMIAL_SPECTRA.md",
        "consecutive_index_relation_checks.json",
        "verify_second_case_involution_descent.py",
    ]
    report = {"non_wrapping_polynomial_models": polynomial,
              "geometric_support_bounds": geometry,
              "actual_complete_spectra": actual,
              "overlap_and_assumption_audit": overlap,
              "second_case_local_degeneracy_controls": local_degeneracy,
              "proved_in_companion_manuscript": {
                  "first_case_full_spectral_relation_support_criterion": True,
                  "coefficient_height_not_needed_for_first_case_support_test": True,
                  "base_a_distinct_eigenvalue_lower_bound": True,
                  "low_cost_first_case_branch_is_unconditional": True},
              "second_case_unconditionally_closed_for_all_exponents": False,
              "all_prime_geometric_spectral_upper_bound_proved": False,
              "full_FLT_proved": False,
              "source_sha256": {n: sha256((ROOT/n).read_bytes()).hexdigest() for n in sources}}
    (ROOT/"first_case_support_annihilator_checks.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({"polynomial_models": polynomial["all_allowed_parameter_support_models"],
                      "support_models": polynomial["supports_checked"],
                      "geometric_models": geometry["geometric_integer_bounds_checked"],
                      "actual_irregular_spectra":
                          len(actual["actual_irregular_records"]),
                      "second_case_odd_exact_norm_models":
                          local_degeneracy["odd_ratio_exact_norm_models"],
                      "second_case_even_exact_norm_models":
                          local_degeneracy["even_ratio_exact_norm_models"],
                      "first_case_branch_uses_GRH": False,
                      "full_FLT_proved": False}))


if __name__ == "__main__":
    main()

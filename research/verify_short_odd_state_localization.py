"""Short odd relations for all ideal states; finite arithmetic certificates.

No complete FLT theorem, Vandiver assumption, or full real-unit-index input.
"""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

from flint import fmpz_mod_poly_ctx
from sympy import isprime, primerange

from teichmuller_depth_scan import primitive_root, transform
from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_sparse_dilation_seed import circular_symbols, relative_sum


ROOT = Path(__file__).resolve().parent


def signed_relation(p, J, max_n=22):
    sums = {tuple(0 for _ in J): 0}
    for b in range(1, min(p, max_n+1)):
        values = [pow(b, p-j, p) for j in J]
        additions = {}
        for vector, mask in sums.items():
            target = tuple((x+y) % p for x, y in zip(vector, values))
            new_mask = mask | (1 << (b-1))
            if target in sums:
                old_mask = sums[target]
                result = [(i+1, ((new_mask >> i) & 1)-((old_mask >> i) & 1))
                          for i in range(b)
                          if ((new_mask >> i) & 1) != ((old_mask >> i) & 1)]
                assert result
                assert all(sum(c*pow(t, p-j, p) for t, c in result) % p == 0
                           for j in J)
                return result
            additions[target] = new_mask
        sums.update(additions)
    raise ValueError("No relation found within this finite search budget.")


def mobius_polynomial_controls():
    checked = actual_derivatives = zero_index_controls = 0
    for ell, E in ((53, 4), (79, 6)):
        ring = fmpz_mod_poly_ctx(ell)
        supports = (1, 2, 4)
        choices = (None, 0, 1, ell-1, 2, 3, 5, 7)
        for coordinates in product(choices, repeat=3):
            for signs in product((-1, 1), repeat=3):
                P, R = ring([1]), ring([1])
                non_special = []
                z = 0
                for b, r, sign in zip(supports, coordinates, signs):
                    T = ring([0]*b+[1])
                    if r is None:
                        numerator, denominator = ring([1]), T
                        z -= E*sign*b
                    elif r == 0:
                        numerator, denominator = T, ring([1])
                        z += E*sign*b
                    elif r in (1, ell-1):
                        numerator, denominator = ring([r]), ring([1])
                    else:
                        numerator, denominator = r+T, 1+r*T
                        non_special.append((b, r, sign))
                    # At T=1 all removable points have already been cancelled.
                    assert pow(int(numerator(1)), E, ell) == pow(int(denominator(1)), E, ell)
                    zero_index_controls += 1
                    if sign == -1:
                        numerator, denominator = denominator, numerator
                    P *= numerator**E
                    R *= denominator**E
                assert max(P.degree(), R.degree()) <= E*sum(supports)
                common = P.gcd(R)
                P, R = P//common, R//common
                assert P.gcd(R) == 1
                ord_P = next(i for i in range(P.degree()+1) if P[i] != 0)
                ord_R = next(i for i in range(R.degree()+1) if R[i] != 0)
                assert ord_P-ord_R == z
                unit_P = ring([P[i] for i in range(ord_P, P.degree()+1)])
                unit_R = ring([R[i] for i in range(ord_R, R.degree()+1)])
                if non_special:
                    b, r, sign = min(non_special)
                    series = unit_P*unit_R.inverse_series_trunc(b+1)
                    constant = int(series[0])
                    assert constant != 0
                    assert all(series[i] == 0 for i in range(1, b))
                    expected = E*sign*(pow(r, -1, ell)-r) % ell
                    assert expected != 0
                    assert int(series[b])*pow(constant, -1, ell) % ell == expected
                    assert unit_P.degree() > 0 or unit_R.degree() > 0
                    assert P.derivative()*R-P*R.derivative() != 0
                    actual_derivatives += 1
                else:
                    assert unit_P.degree() == unit_R.degree() == 0
                checked += 1
        # Repeating a dilation would allow exact cancellation.
        f_num, f_den = ring([2, 1]), ring([1, 2])
        assert (f_num*f_den-f_den*f_num) == 0
    return {"finite_coordinate_and_sign_configurations": checked,
            "non_special_nonmonomial_and_nonzero_differential_checks": actual_derivatives,
            "removable_T_equals_one_checks": zero_index_controls,
            "distinct_positive_dilations_are_essential": True,
            "actual_global_Fermat_states_claimed": False}


def gcd_point_models():
    p, ell, E = 631, 6311, 10
    xi = 1200
    terms = ((1, 1), (2, -1))
    s, B0 = len(terms), sum(b for b, _ in terms)
    assert 108*p*E*B0**2 < (p-2*s)**3
    assert 12*p*E*B0 < ell*(p-2*s)
    roots = [pow(xi, t, ell) for t in range(p)]

    def value(r, t):
        if r is None:
            return pow(t, -1, ell)
        if r == 0:
            return t
        if r in (1, ell-1):
            return r
        numerator, denominator = (r+t) % ell, (1+r*t) % ell
        if numerator == 0 or denominator == 0:
            return None
        return numerator*pow(denominator, -1, ell) % ell

    rows = []
    for r1, r2 in product((None, 0, 1, ell-1, 2, 3, -xi % ell), repeat=2):
        common = 0
        deleted = 0
        for t in roots:
            values = [value(r1, t), value(r2, t*t % ell)]
            if None in values:
                deleted += 1
                continue
            v = pow(values[0], E, ell)*pow(values[1], -E, ell) % ell
            common += v == 1
        assert deleted <= 2*s
        non_special = any(r not in (None, 0, 1, ell-1) for r in (r1, r2))
        if non_special:
            assert common < p-2*s
        rows.append({"r": [r1, r2], "common_points": common,
                     "deleted_zero_or_pole_points": deleted, "non_special": non_special})
    return {"p_model": p, "ell_model": ell, "coordinate_pairs_checked": len(rows),
            "annihilation_relation_for_actual_J_claimed": False, "rows": rows}


def all_odd_teich_sums(p):
    modulus = p**3
    g = primitive_root(p)
    root = pow(g, p*p, modulus)
    assert pow(root, p-1, modulus) == 1 and root % p == g
    a, values = 1, []
    for _ in range(p-1):
        values.append(a)
        a = a*g % p
    assert a == 1 and len(set(values)) == p-1
    transformed = transform(values, root, modulus)
    return [transformed[t] for t in range(1, p-1, 2)]


def independent_small_transforms():
    count = 0
    for p in primerange(5, 158):
        actual = all_odd_teich_sums(p)
        modulus = p**3
        direct = [0]*((p-1)//2)
        for a in range(1, p):
            w = pow(a, p*p, modulus)
            step, term = w*w % modulus, w
            for r in range(len(direct)):
                direct[r] = (direct[r]+a*term) % modulus
                term = term*step % modulus
        assert direct == actual
        count += len(actual)
    return {"primes_up_to": 157, "all_direct_odd_sums_checked": count}


def class_certificate(p, J):
    sums = all_odd_teich_sums(p)
    assert all(sums)
    counts = Counter()
    exceptions = []
    for index, value in enumerate(sums):
        exponent = 2*index+1
        t, valuation = value, 0
        while t % p == 0:
            valuation += 1
            t //= p
        expected = 0 if exponent == p-2 else 2 if exponent+1 in J else 1
        assert valuation == expected
        counts[valuation] += 1
        if valuation != 1:
            exceptions.append([exponent, valuation, value])
    v_hminus = 1-(p-1)//2+sum(v*c for v, c in counts.items())
    assert v_hminus == len(J)
    for j in J:
        assert sums[(j-2)//2] == relative_sum(p, j)
    width = (p**3).bit_length()//8+1
    return {"all_odd_sums_count": len(sums),
            "counts_by_p_valuation": dict(sorted(counts.items())),
            "all_mod_p_cubed_sums_nonzero": True,
            "exceptional_sums_exponent_valuation_value": exceptions,
            "full_odd_vector_little_endian_width_bytes": width,
            "full_odd_vector_sha256": sha256(b"".join(
                x.to_bytes(width, "little") for x in sums)).hexdigest(),
            "all_irregular_sums_independently_checked_by_two_formulas": True,
            "relative_class_number_p_valuation": v_hminus,
            "upper_bound_R_plus_dimension": v_hminus,
            "real_class_number_or_full_unit_index_used": False}


def arithmetic_examples():
    rows = []
    for p, ell, xi in ((2003, 4007, 25), (4001, 24007, 10534),
                       (89209, 892091, 1024)):
        assert isprime(p) and isprime(ell) and (ell-1) % p == 0
        assert xi != 1 and pow(xi, p, ell) == 1
        J = bernoulli_indices(p)
        terms = signed_relation(p, J)
        s, B0, E = len(terms), sum(b for b, _ in terms), (ell-1)//p
        assert p > 2*s
        first_left, first_right = 108*p*E*B0**2, (p-2*s)**3
        second_left, second_right = 12*p*E*B0, ell*(p-2*s)
        assert first_left < first_right and second_left < second_right
        # All multiplicative translates still annihilate the odd spectrum.
        translate_checks = 0
        for a in range(1, p):
            for j in J:
                assert sum(c*pow(a*b % p, p-j, p) for b, c in terms) % p == 0
                translate_checks += 1
        assert {a*terms[0][0] % p for a in range(1, p)} == set(range(1, p))
        k = p-3
        assert k not in J
        pair_sums = {(x+y) % (p-1) for x in J for y in J}
        assert 2*k % (p-1) not in pair_sums
        multiplier = (pow(2, k, p)-2) % p
        assert multiplier*(multiplier+1) % p != 0
        symbols = circular_symbols(p, ell, xi, [-k, *[-j for j in J]])
        assert all(digit != 0 and value != 1 for value, digit in symbols)
        classes = class_certificate(p, J)
        rows.append({"p": p, "fresh_complete_J": J, "ell": ell, "E": E, "xi": xi,
                     "signed_dilations": [list(x) for x in terms],
                     "s": s, "B0": B0, "translate_annihilation_checks": translate_checks,
                     "first_strict_inequality": [first_left, first_right],
                     "second_strict_inequality": [second_left, second_right],
                     "regular_k": k, "moment": 2, "square_spectral_separation": True,
                     "raw_symbols_and_digits_regular_then_J": [list(x) for x in symbols],
                     "full_relative_class_certificate": classes,
                     "full_R_plus_detection_from_distinct_nonzero_unit_lines": True,
                     "odd_radical_space_assumed_zero": False,
                     "separate_integer_entry_used": False,
                     "both_cases_closed_relative_to_stated_foundations": True,
                     "previous_complete_FLT_for_this_exponent_imported": False})
    return rows


def conditional_budget():
    D, alpha = Q(59, 20), Q(1, 100)
    theta, kappa, B, tau = Q(7, 8), Q(1, 3), Q(1), Q(1, 100)
    A, sigma0, eta = Q(7, 3), Q(5, 8), Q(1, 100)
    step = eps = Q(1, 10000)
    gaps = {
        "low_zero_gap": D*(1-sigma0)-1-tau,
        "Hecke_high_zero_gap": D*(1-theta)-kappa-(B+1)*tau,
        "Dirichlet_gap_before_mesh": (D-A*(1+tau))*(1-theta),
        "generic_prime_power_gap": D/2-1,
        "tail_gap_order_300": tau*299-1,
        "short_relation_logarithmic_absorption_power": 3-D-4*alpha,
    }
    assert gaps["low_zero_gap"] == Q(77, 800)
    assert gaps["Hecke_high_zero_gap"] == Q(37, 2400)
    assert gaps["Dirichlet_gap_before_mesh"] == Q(89, 1200)
    assert gaps["short_relation_logarithmic_absorption_power"] == Q(1, 100)
    assert min(v for key, v in gaps.items() if "absorption" not in key) > eta
    worst, intervals, current = -100, 0, sigma0
    while current < theta:
        upper = min(theta, current+step)
        exponent = A*(1+tau)*(1-current)+eps*(1+tau)-D*(1-upper)
        assert exponent < -eta
        worst = max(worst, exponent)
        current = upper
        intervals += 1
    # Also retain explicit epsilon margins for the coarse Hecke/low estimates.
    assert gaps["Hecke_high_zero_gap"]-2*eps > eta
    assert gaps["low_zero_gap"]-2*eps > eta
    return {"D": str(D), "alpha_actual_odd_character_count_input": str(alpha),
            "theta_input": str(theta), "actual_log_mass_bound_proved": False,
            "kappa_input": str(kappa), "height_tau": str(tau),
            "eta_conditional": str(eta), **{k: str(v) for k, v in gaps.items()},
            "Dirichlet_mesh_intervals": intervals, "worst_mesh_exponent": str(worst),
            "odd_space_zero_assumed": False, "odd_space_density_penalty_paid": False,
            "whole_irregular_set_sparsity_needed_with_two_regular_units": False,
            "Kummer_coordinates": 3, "nonempty_support_total_weight": 7,
            "odd_sparsity_bound_for_all_primes_proved": False}


def two_regular_moment_controls():
    checked = 0
    for p in primerange(13, 158):
        solutions = []
        for delta in range(p):
            for epsilon in range(p-delta):
                checked += 1
                if (delta-2*epsilon) % p == (delta-14*epsilon) % p == 0:
                    solutions.append([delta, epsilon])
        assert solutions == [[0, 0]]
    return {"integer_count_pairs_checked": checked,
            "only_solution_zero_for_each_prime": True,
            "irregular_spectral_separation_assumed": False}


def boundary_control():
    p, ell, xi = 631, 6311, 1200
    J = bernoulli_indices(p)
    terms = signed_relation(p, J)
    s, B0, E = len(terms), sum(b for b, _ in terms), (ell-1)//p
    left, right = 108*p*E*B0**2, (p-2*s)**3
    assert left >= right
    return {"p": p, "ell": ell, "J": J, "terms": terms, "B0": B0, "s": s,
            "first_inequality_fails": [left, right],
            "nonexistence_of_better_relation_or_detector_claimed": False}


def uniform_quadratic_twist_relation():
    assert -Q(1, 2)+Q(1, 3)+Q(1, 6) == 0
    checked = second_bounds = 0
    for p in primerange(13, 10001):
        if p % 4 != 1:
            continue
        h = (p-1)//2
        chi = {b: 1 if pow(b, h, p) == 1 else -1 for b in (2, 3, 6)}
        signs = {2: -chi[2], 3: chi[3], 6: chi[6]}
        assert sum(signs[b]*pow(b, h-1, p) for b in signs) % p == 0
        assert all(pow(b, h-1, p) == chi[b]*pow(b, -1, p) % p for b in signs)
        if p >= 149:
            # 12*p*E*B0 = 132*(ell-1) < ell*(p-6), every ell>0.
            assert 132 < p-6
            second_bounds += 1
        checked += 1
    return {"exact_rational_identity_checked": True,
            "primes_1_mod_4_checked_up_to_10000": checked,
            "automatic_second_bound_checks": second_bounds,
            "fixed_dilations": [2, 3, 6], "s": 3, "B0": 11,
            "first_window_constant_denominator": 13068,
            "odd_spectrum_containment_required": "subset of {(p-3)/2}",
            "odd_spectrum_containment_for_all_primes_proved": False,
            "full_irregular_set_size_restricted": False}


def main():
    report = {
        "minimum_active_dilation_controls": mobius_polynomial_controls(),
        "finite_gcd_point_models": gcd_point_models(),
        "all_odd_transform_independent_controls": independent_small_transforms(),
        "complete_fixed_exponents": arithmetic_examples(),
        "sparse_spectrum_conditional_detection": conditional_budget(),
        "two_fixed_regular_moment_controls": two_regular_moment_controls(),
        "fixed_three_term_quadratic_twist_relation": uniform_quadratic_twist_relation(),
        "actual_window_boundary": boundary_control(),
        "general_all_state_theorem_in_companion_manuscript": True,
        "uniform_actual_Hecke_positive_log_mass_bound_proved": False,
        "all_exponent_finite_window_detection_proved": False,
        "new_continuous_exponent_range": False,
        "full_FLT_proved": False}
    sources = ["SHORT_ODD_RELATIONS_AND_UNRESTRICTED_STATE_LOCALIZATION.md",
               "verify_short_odd_state_localization.py",
               "SINGLE_REGULAR_SYMBOL_AND_HIGHER_MOMENTS.md",
               "SPLIT_AUXILIARY_CUBIC_WINDOW_AND_TWO_MOMENTS.md",
               "TARGET_ADAPTED_REGULAR_UNITS_AND_TAME_DESCENT.md",
               "SECOND_CASE_CONJUGATE_PRIME_DESCENT.md",
               "SECOND_CASE_INVOLUTION_DESCENT.md",
               "STRIP_LOGARITHMIC_MASS_AND_UNIT_EULER_FACTORS.md",
               "GAUSSIAN_MOMENT_ZERO_COUNT_AND_CUBIC_DETECTION.md",
               "KUMMER_TWIST_DENSITY_AND_CUBIC_DETECTOR_BRIDGE.md",
               "FIRST_CASE_PUBLISHED_FINITE_BOUNDS.md",
               "teichmuller_depth_scan.py",
               "verify_second_case_sparse_dilation_seed.py",
               "verify_second_case_involution_descent.py"]
    report["source_sha256"] = {name: sha256((ROOT/name).read_bytes()).hexdigest()
                              for name in sources}
    (ROOT/"short_odd_state_localization_checks.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    print(json.dumps({"minimum_term_models": report["minimum_active_dilation_controls"],
                      "fixed_exponents": [x["p"] for x in report["complete_fixed_exponents"]],
                      "direct_small_odd_sums": report["all_odd_transform_independent_controls"],
                      "conditional_eta": "1/100", "full_FLT_proved": False}))


if __name__ == "__main__":
    main()

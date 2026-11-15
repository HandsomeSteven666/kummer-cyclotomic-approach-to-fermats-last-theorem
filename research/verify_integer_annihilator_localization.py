"""Weighted annihilator certificates; no all-exponent FLT assertion.

LLL discovers candidates only. Modular identities, local bounds, actual unit
symbols and relative class numbers are checked independently after discovery.
"""

from fractions import Fraction as Q
from functools import reduce
from hashlib import sha256
from itertools import product
import json
from math import gcd
from pathlib import Path

from flint import fmpz_mat, fmpz_mod_poly_ctx
from sympy import isprime, primerange

from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_sparse_dilation_seed import circular_symbols
from verify_short_odd_state_localization import class_certificate
from verify_gaussian_moment_detector import conditional_budgets


ROOT = Path(__file__).resolve().parent


def costs(terms):
    assert terms and len({b for b, c in terms}) == len(terms)
    assert all(b > 0 and c != 0 for b, c in terms)
    S, C = sum(b for b, c in terms), sum(b*abs(c) for b, c in terms)
    return len(terms), S, C, S*C


def find_relation(p, J):
    best = None
    r, scale = len(J), p**4
    for N in range(r+1, min(23, p)):
        matrix = fmpz_mat(N+r, N+r)
        for b in range(1, N+1):
            matrix[b-1, b-1] = b
            for i, j in enumerate(J):
                matrix[b-1, N+i] = scale*pow(b, p-j, p)
        for i in range(r):
            matrix[N+i, N+i] = scale*p
        reduced = matrix.lll()
        for row in range(N+r):
            if any(reduced[row, N+i] for i in range(r)):
                continue
            assert all(int(reduced[row, b-1]) % b == 0 for b in range(1, N+1))
            terms = [(b, int(reduced[row, b-1])//b) for b in range(1, N+1)
                     if reduced[row, b-1] != 0]
            if not terms:
                continue
            common = reduce(gcd, (abs(c) for b, c in terms))
            if common % p == 0:
                continue  # A relation zero coefficientwise modulo p is not useful.
            terms = [(b, c//common) for b, c in terms]
            # Canonical sign, independent of the LLL basis sign choices.
            if terms[0][1] < 0:
                terms = [(b, -c) for b, c in terms]
            assert all(sum(c*pow(b, p-j, p) for b, c in terms) % p == 0 for j in J)
            s, S, C, H = costs(terms)
            score = (H, C, S, s, terms)
            if best is None or score < best[0]:
                best = (score, terms)
    assert best is not None
    return best[1]


def weighted_rational_controls():
    configurations = non_special_count = distinct_root_checks = 0
    for ell, E in ((53, 4), (79, 6)):
        ring = fmpz_mod_poly_ctx(ell)
        choices = (None, 0, 1, ell-1, 2, 3, 5, 7)
        for template in ((11, -7, -4), (-1, 2, 0), (-1, -2, 0), (-1, 0, 4)):
            terms = [(b, c) for b, c in zip((1, 2, 4), template) if c]
            s, S, C, H = costs(terms)
            assert sum(abs(c) for b, c in terms) < ell
            for coordinates in product(choices, repeat=s):
                P, R = ring([1]), ring([1])
                non_special, z = [], 0
                for (b, coefficient), r in zip(terms, coordinates):
                    T = ring([0]*b+[1])
                    if r is None:
                        numerator, denominator = ring([1]), T
                        z -= E*coefficient*b
                    elif r == 0:
                        numerator, denominator = T, ring([1])
                        z += E*coefficient*b
                    elif r in (1, ell-1):
                        numerator, denominator = ring([r]), ring([1])
                    else:
                        numerator, denominator = r+T, 1+r*T
                        non_special.append((b, r, coefficient))
                    assert pow(int(numerator(1)), E, ell) == pow(int(denominator(1)), E, ell)
                    if coefficient < 0:
                        numerator, denominator = denominator, numerator
                    P *= numerator**(E*abs(coefficient))
                    R *= denominator**(E*abs(coefficient))
                assert max(P.degree(), R.degree()) <= E*C
                common = P.gcd(R)
                P, R = P//common, R//common
                assert P.gcd(R) == 1
                ord_P = next(i for i in range(P.degree()+1) if P[i] != 0)
                ord_R = next(i for i in range(R.degree()+1) if R[i] != 0)
                assert ord_P-ord_R == z
                U_P = ring([P[i] for i in range(ord_P, P.degree()+1)])
                U_R = ring([R[i] for i in range(ord_R, R.degree()+1)])
                if non_special:
                    b, r, coefficient = min(non_special)
                    series = U_P*U_R.inverse_series_trunc(b+1)
                    constant = int(series[0])
                    assert constant != 0 and all(series[i] == 0 for i in range(1, b))
                    expected = E*coefficient*(pow(r, -1, ell)-r) % ell
                    assert expected != 0
                    assert int(series[b])*pow(constant, -1, ell) % ell == expected
                    assert P.derivative()*R-P*R.derivative() != 0
                    non_special_count += 1
                else:
                    assert U_P.degree() == U_R.degree() == 0
                # Every remaining multiplicity is E times a nonzero integer
                # with absolute value <= sum |c| < ell, so derivative gcd
                # computes the complete radical here, without inseparable loss.
                base = U_P*U_R
                radical = base//base.gcd(base.derivative())
                assert radical.degree() <= 2*S
                distinct_root_checks += 1
                configurations += 1
        X = ring([0, 1])
        # Coefficients divisible by the characteristic destroy the differential.
        P, R = (2+X)**ell, (1+2*X)**ell
        assert P.derivative()*R-P*R.derivative() == 0
        p = (ell-1)//E
        assert ell % p == 1 and ell % p == 1 % p
    return {"weighted_coordinate_configurations": configurations,
            "non_special_first_term_and_differential_checks": non_special_count,
            "distinct_nonzero_root_bound_checks": distinct_root_checks,
            "characteristic_dividing_coefficient_negative_controls": 2,
            "global_Fermat_states_claimed": False}


def universal_two_dilation_controls():
    checked = optimality_checks = 0
    for p in primerange(13, 10001):
        if p % 4 != 1:
            continue
        h = (p-1)//2
        epsilon = 1 if pow(2, h, p) == 1 else -1
        terms = [(1, -1), (2, 2*epsilon)]
        assert sum(c*pow(b, h-1, p) for b, c in terms) % p == 0
        assert costs(terms) == (2, 3, 5, 15)
        # Exhaust every possible primitive relation with cost less than 15.
        # S<=sqrt(14), so only two-point support {1,2} needs testing.
        for c1 in range(-4, 5):
            for c2 in range(-2, 3):
                if not c1 or not c2 or gcd(abs(c1), abs(c2)) != 1:
                    continue
                if 3*(abs(c1)+2*abs(c2)) >= 15:
                    continue
                assert (c1+c2*pow(2, h-1, p)) % p != 0
                optimality_checks += 1
        checked += 1
    # Directly model a large set of weights sharing the same eigenvalue:
    # this checks that rank/number of characters is not being confused
    # with the number of roots of the chosen integer polynomial.
    eigenvalue_models = []
    for p in (31, 73, 127, 631):
        n = p-1
        weights = [u for u in range(1, n, 2) if 4*pow(2, 2*u, p) % p == 1]
        for u in weights:
            assert (-1+4*pow(4, u, p)) % p == 0
        eigenvalue_models.append({"p": p, "odd_weights": weights,
                                  "actual_nonzero_radical_components_claimed": False})
    return {"primes_1_mod_4_up_to_10000": checked,
            "all_lower_cost_primitive_two_point_candidates_checked": optimality_checks,
            "minimum_cost": 15, "new_cubic_window_denominator": 1620,
            "old_three_sign_window_denominator": 13068,
            "improvement_ratio": str(Q(121, 15)),
            "two_eigenvalue_polynomial_models": eigenvalue_models}


def trivial_coefficient_control():
    p, ell, E, xi, r = 37, 149, 4, 16, 2
    common = deleted = 0
    for i in range(p):
        t = pow(xi, i, ell)
        numerator, denominator = (r+t) % ell, (1+r*t) % ell
        if not numerator or not denominator:
            deleted += 1
            continue
        v = numerator*pow(denominator, -1, ell) % ell
        assert pow(v, E*p, ell) == 1
        common += 1
    assert common >= p-2
    assert 12*p*E*p >= ell*(p-2)
    assert 108*p*E < (p-2)**3 and 12*p*E < ell*(p-2)
    return {"p": p, "ell": ell, "relation_c1": p, "non_special_r": r,
            "common_points_for_actual_weighted_function": common,
            "deleted_zero_pole_points": deleted,
            "correct_second_bound_fails": True,
            "incorrectly_dropping_coefficient_cost_would_pass": True}


def actual_certificates():
    candidates, class_cache = {}, {}
    for p in (631, 2003, 4001, 89209):
        J = bernoulli_indices(p)
        candidates[p] = (J, find_relation(p, J))
        class_cache[p] = class_certificate(p, J)
    assert candidates[631][1] == [(1, 11), (2, -7), (4, -4)]
    assert candidates[89209][1] == [(1, 1), (2, -2)]
    rows = []
    for p, ell, xi in ((631, 6311, 1200), (2003, 4007, 25),
                       (4001, 24007, 10534), (89209, 892091, 1024),
                       (89209, 238747370431, 69856619807)):
        J, terms = candidates[p]
        assert isprime(p) and isprime(ell) and (ell-1) % p == 0
        assert xi != 1 and pow(xi, p, ell) == 1
        E = (ell-1)//p
        s, S, C, H = costs(terms)
        assert all(1 <= b < p and c % ell != 0 for b, c in terms)
        assert p > 2*s
        first = [108*p*E*H, (p-2*s)**3]
        second = [12*p*E*C, ell*(p-2*s)]
        assert first[0] < first[1] and second[0] < second[1]
        assert C*12*E < ell  # Characteristic nonvanishing is automatic.
        modular_relations = [[sum(c*pow(b, p-j, p) for b, c in terms),
                              sum(c*pow(b, p-j, p) for b, c in terms)//p]
                             for j in J]
        assert all(value % p == 0 for value, quotient in modular_relations)
        k = p-3
        assert k not in J
        assert 2*k % (p-1) not in {(a+b) % (p-1) for a in J for b in J}
        multiplier = (pow(2, k, p)-2) % p
        assert multiplier*(multiplier+1) % p != 0
        symbols = circular_symbols(p, ell, xi, [-k, *[-j for j in J]])
        assert all(digit != 0 and value != 1 for value, digit in symbols)
        rows.append({"p": p, "full_fresh_J": J, "ell": ell, "E": E, "xi": xi,
                     "signed_integer_dilations": [list(x) for x in terms],
                     "s": s, "support_cost_S": S, "degree_cost_C": C,
                     "mixed_cost_H": H, "modular_relation_integer_sums_and_quotients": modular_relations,
                     "first_strict_inequality": first, "second_strict_inequality": second,
                     "p_divides_E": E % p == 0, "regular_k": k, "moment": 2,
                     "raw_symbols_and_digits_regular_then_J": [list(x) for x in symbols],
                     "full_R_plus_class_certificate": class_cache[p],
                     "real_unit_full_rank_or_Vandiver_used": False,
                     "odd_radical_space_assumed_zero": False,
                     "separate_integer_entry_used": False,
                     "both_cases_closed_relative_to_stated_foundations": True})
    return rows


def main():
    report = {
        "weighted_rational_function_controls": weighted_rational_controls(),
        "optimal_two_dilation_controls": universal_two_dilation_controls(),
        "trivial_p_coefficient_negative_control": trivial_coefficient_control(),
        "actual_weighted_localization_certificates": actual_certificates(),
        "inherited_fixed_cubic_conditional_budget": conditional_budgets(),
        "recent_primary_source_scope": {
            "url": "https://arxiv.org/abs/2609.13932",
            "title": "Density of Vanishing of Certain Eigenspaces of Cyclotomic Class Groups",
            "authors": ["Xuejun Guo", "Zhengyu Tao"],
            "inspected": "primary abstract only, fixed-even-d blocks and relative-density-one scope",
            "full_proof_reviewed": False,
            "used_as_proof_input": False,
            "used_to_infer_uniform_bounded_annihilator_cost": False},
        "LLL_candidates_claimed_globally_optimal": False,
        "uniform_bounded_cost_annihilator_for_all_primes_proved": False,
        "uniform_actual_Hecke_positive_log_mass_bound_proved": False,
        "all_exponent_finite_window_detection_proved": False,
        "new_continuous_exponent_range": False,
        "full_FLT_proved": False}
    sources = ["INTEGER_ANNIHILATORS_AND_WEIGHTED_LOCALIZATION.md",
               "verify_integer_annihilator_localization.py",
               "SHORT_ODD_RELATIONS_AND_UNRESTRICTED_STATE_LOCALIZATION.md",
               "verify_short_odd_state_localization.py",
               "SINGLE_REGULAR_SYMBOL_AND_HIGHER_MOMENTS.md",
               "SPLIT_AUXILIARY_CUBIC_WINDOW_AND_TWO_MOMENTS.md",
               "SECOND_CASE_CONJUGATE_PRIME_DESCENT.md",
               "SECOND_CASE_INVOLUTION_DESCENT.md",
               "FIRST_CASE_PUBLISHED_FINITE_BOUNDS.md",
               "GAUSSIAN_MOMENT_ZERO_COUNT_AND_CUBIC_DETECTION.md",
               "verify_gaussian_moment_detector.py",
               "teichmuller_depth_scan.py",
               "verify_second_case_sparse_dilation_seed.py",
               "verify_second_case_involution_descent.py"]
    report["source_sha256"] = {name: sha256((ROOT/name).read_bytes()).hexdigest()
                              for name in sources}
    (ROOT/"integer_annihilator_localization_checks.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    print(json.dumps({"weighted_models": report["weighted_rational_function_controls"],
                      "actual_auxiliary_certificates": len(report["actual_weighted_localization_certificates"]),
                      "p631_new_mixed_cost": report["actual_weighted_localization_certificates"][0]["mixed_cost_H"],
                      "quadratic_family_optimal_cost": 15,
                      "full_FLT_proved": False}))


if __name__ == "__main__":
    main()

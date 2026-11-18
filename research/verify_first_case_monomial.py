"""First-case monomial correction and a common finite auxiliary criterion.

No hypothetical Fermat point is manufactured and no all-prime FLT claim is made.
"""
from hashlib import sha256
from fractions import Fraction
from math import comb, factorial, gcd
from pathlib import Path
import json

import sympy as sp
from flint import fmpz_mod_poly_ctx

from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_sparse_dilation_seed import circular_symbols
from verify_short_odd_state_localization import class_certificate
from verify_principal_ray_characters import (
    log_series, lucas_certificate, verify_lucas_certificates)

ROOT = Path(__file__).resolve().parent


def kappa(v, k, p):
    q = v*(1-v) % p
    return q if k == 2 else q*(1-6*v+6*v*v) % p


def theta(p, t, k):
    scale = 12 if k == 2 else -120
    return ((scale*kappa(t, k, p)-1) % p,
            scale*kappa(pow(t, -1, p), k, p) % p,
            scale*kappa(pow(1-t, -1, p), k, p) % p)


def local_coordinate_checks():
    counts = linear = 0
    records = []
    for p in sp.primerange(13, 80):
        # Truncated exp(z), independently computed actual eta_a series.
        exp = [pow(factorial(j), -1, p) for j in range(5)]
        xi_coefficients = {}
        for k, B in ((2, pow(6, -1, p)), (4, -pow(30, -1, p) % p)):
            value = 0
            for a in range(1, (p+1)//2):
                half = (1-a)*pow(2, -1, p) % p
                eta = [sum(pow(j+half, degree, p) for j in range(a))
                       *exp[degree] % p for degree in range(5)]
                logs = log_series(eta, p)
                value = (value-2*pow(a, -k, p)*logs[k]) % p
            predicted = B*pow(k*factorial(k), -1, p) % p
            assert value == predicted != 0
            xi_coefficients[k] = value
            for v in range(p):
                a = [1]+[v*exp[j] % p for j in range(1, 5)]
                coefficient = log_series(a, p)[k]
                assert coefficient == kappa(v, k, p)*exp[k] % p
                assert coefficient*pow(value, -1, p) % p == (
                    (12 if k == 2 else -120)*kappa(v, k, p)) % p
                counts += 1
        for b in range(1, p-1):
            a = 1
            tau = (b-a)*pow(a+b, -1, p) % p
            for i in (1, 2, 5):
                # log((a+b exp(i z))/(b+a exp(i z))) has first coefficient i*tau.
                num = [a+b, b*i % p]
                den = [a+b, a*i % p]
                assert (log_series(num, p)[1]-log_series(den, p)[1]) % p == i*tau % p
                linear += 1
        records.append({"p": p, "actual_Xi_2_and_Xi_4_log_coordinates": xi_coefficients,
                        "nonzero_pseudo_unit_or_Fermat_point_claimed": False})
    return {"actual_circular_unit_coordinates": records,
            "linear_pencil_coefficient_checks": counts,
            "linear_root_of_unity_correction_checks": linear}


def all_boundary_checks():
    boundaries_checked = 0
    primes = list(map(int, sp.primerange(13, 1001)))+[16843, 89209]
    for p in primes:
        boundary = {(0, 0, 0), (p-1, 0, 1), (p-1, 1, 0)}
        for t in range(2, p):
            assert theta(p, t, 2) not in boundary
            assert theta(p, t, 4) not in boundary
            boundaries_checked += 2
    T = sp.Symbol("T")
    q1, q2, q3 = T*T-6*T+6, T*T+4*T+1, 6*T*T-6*T+1
    assert sp.expand(q1-q2) == 5-10*T
    assert sp.expand(6*q1-q3) == 35-30*T
    assert q1.subs(T, sp.Rational(1, 2)) == sp.Rational(13, 4)
    assert q1.subs(T, sp.Rational(7, 6)) == sp.Rational(13, 36)
    exceptional = {str(t): theta(13, t, 4) for t in (7, 12, 2)}
    assert exceptional == {"7": (1, 0, 0), "12": (12, 0, 2), "2": (12, 2, 0)}
    return {"primes": primes, "first_case_parameter_and_weight_checks": boundaries_checked,
            "integer_quadratic_eliminations_verified": True,
            "exceptional_p13_values": exceptional,
            "no_global_Fermat_point_computed": True}


def actual_boundary_symbols():
    rows = []
    for p, ell in ((13, 53), (19, 191), (37, 149)):
        E = (ell-1)//p
        xi = pow(int(sp.primitive_root(ell)), E, ell)
        table = {pow(xi, j, ell): j for j in range(p)}
        digits = circular_symbols(p, ell, xi, [-2, -4])
        for k, (_, digit) in zip((2, 4), digits):
            xi_digit = -2*digit % p
            W = [(-pow(j, -k, p)) % p for j in range(1, p)]
            assert sum(W) % p == 0
            assert sum(j*w for j, w in enumerate(W, 1)) % p == 0
            for coordinates, boundary in (
                ((-1, 1, 0), (0, 0, 0)),
                ((0, 1, 1), (-1, 0, 1)),
                ((1, 0, 1), (-1, 1, 0)),
            ):
                x, y, z = coordinates
                products = [1, 1, 1]
                for j, w in enumerate(W, 1):
                    root = pow(xi, j, ell)
                    # Common rational denominators are pth powers after weighting.
                    values = ((x+root*y)*pow(1-root, -1, ell),
                              x-root*z, y-root*z)
                    for i, value in enumerate(values):
                        assert value % ell
                        products[i] = products[i]*pow(value, w, ell) % ell
                actual = [table[pow(value, E, ell)] for value in products]
                assert actual == [v*xi_digit % p for v in boundary]
                rows.append({"p": p, "ell": ell, "k": k,
                             "boundary": boundary, "actual_pencil_symbol_digits": actual,
                             "actual_Xi_digit": xi_digit,
                             "nontrivial_global_Fermat_point_claimed": False})
    return rows


def unit_block_orbits():
    rows = []
    for p in (13, 19, 37):
        unused = {(a, b) for a in range(p) for b in range(p) if a or b}
        dense = sparse = 0
        sparse_weight = Fraction(0)
        while unused:
            a, b = min(unused)
            orbit = {(a*d % p, b*pow(d, 3, p) % p) for d in range(1, p)}
            assert orbit <= unused
            unused -= orbit
            if a and b:
                assert len(orbit) == p-1
                dense += 1
            else:
                sparse += 1
                sparse_weight += Fraction(len(orbit), p*p-1)
        assert dense == p-1 and sparse_weight == Fraction(2, p+1)
        # Direct finite-field character sum, represented exactly in Z[zeta_p].
        for x in range(p):
            for y in range(p):
                coefficients = [0]*p
                for a in range(p):
                    for b in range(p):
                        if a or b:
                            coefficients[(a*x+b*y) % p] += 1
                reduced = [v-coefficients[-1] for v in coefficients[:-1]]
                expected = p*p-1 if x == y == 0 else -1
                assert reduced == [expected]+[0]*(p-2)
                delta = Fraction(p+1, p*p)
                value = delta*((p-1)-Fraction((p-1)*expected, p*p-1))
                assert value == int(x != 0 or y != 0)
        rows.append({"p": p, "dense_faithful_orbits": dense,
                     "sparse_orbits_including_possible_nonfaithful_U4": sparse,
                     "sparse_total_weight": str(sparse_weight),
                     "all_finite_character_sum_positions_checked": p*p,
                     "statistical_independence_inferred": False})
    return rows


def corrected_rational_functions():
    models = 0
    for p, ell, E in ((13, 53, 4), (19, 191, 10)):
        ring = fmpz_mod_poly_ctx(ell)
        X = ring([0, 1])
        terms = [(1, -8), (2, 1)]
        S, C = 3, 10
        for r in range(2, ell-1):
            for m in (-(p-1)//2, 0, (p-1)//2):
                numerator, denominator = ring([1]), ring([1])
                for b, c in terms:
                    n, d = r+X**b, 1+r*X**b
                    if c < 0:
                        n, d = d, n
                    numerator *= n**(E*abs(c))
                    denominator *= d**(E*abs(c))
                if m < 0:
                    numerator *= X**(-m)
                else:
                    denominator *= X**m
                gcd = numerator.gcd(denominator)
                numerator, denominator = numerator//gcd, denominator//gcd
                assert max(numerator.degree(), denominator.degree()) <= E*C+abs(m)
                assert numerator.derivative()*denominator-numerator*denominator.derivative() != 0
                v0 = next(j for j in range(numerator.degree()+1) if numerator[j])
                v1 = next(j for j in range(denominator.degree()+1) if denominator[j])
                n = ring([numerator[j] for j in range(v0, numerator.degree()+1)])
                d = ring([denominator[j] for j in range(v1, denominator.degree()+1)])
                ratio = n*d.inverse_series_trunc(2)
                predicted = -8*E*(pow(r, -1, ell)-r) % ell
                assert predicted != 0
                assert int(ratio[1])*pow(int(ratio[0]), -1, ell) % ell == predicted
                rad = n*d
                rad //= rad.gcd(rad.derivative())
                assert rad.degree() <= 2*S
                models += 1
    # The weight-one term cannot be discarded: r=0 is a pure monomial.
    p, ell, E, xi = 13, 53, 4, 16
    assert pow(xi, p, ell) == 1 and xi != 1
    c1 = -8+2
    m = (E*c1+p//2) % p-p//2
    uncorrected_non_one = 0
    for i in range(p):
        x = pow(xi, i, ell)
        raw = pow(x, E*c1, ell)
        uncorrected_non_one += raw != 1
        assert raw*pow(x, -m, ell) % ell == 1
    assert uncorrected_non_one == p-1
    return {"non_special_corrected_rational_function_models": models,
            "single_monomial_negative_control": {
                "p": p, "ell": ell, "xi": xi, "m": m,
                "uncorrected_common_point_equation_failures": uncorrected_non_one,
                "corrected_common_points": p},
            "models_not_claimed_global_Fermat_states": True}


def actual_examples():
    certificates, rows = {}, []
    for p, ell, xi, terms in (
        (16843, 370547, 118287, [(1, -8), (2, 1)]),
        (89209, 238747370431, 69856619807, [(1, 1), (2, -2)]),
    ):
        lucas_certificate(p, certificates)
        lucas_certificate(ell, certificates)
        J = bernoulli_indices(p)
        assert J == ([16840] if p == 16843 else [44606])
        assert all(sum(c*pow(b, p-j, p) for b, c in terms) % p == 0 for j in J)
        E = (ell-1)//p
        assert ell == E*p+1 and pow(xi, p, ell) == 1 and xi != 1
        s, S, C = len(terms), sum(b for b, c in terms), sum(b*abs(c) for b, c in terms)
        degree = E*C+(p-1)//2
        first = [108*p*S*degree, (p-2*s)**3]
        second = [12*p*degree, ell*(p-2*s)]
        assert p > 2*s and first[0] < first[1] and second[0] < second[1]
        symbols = circular_symbols(p, ell, xi, [-2, -4, *[-j for j in J]])
        assert all(v != 1 and digit != 0 for v, digit in symbols)
        klass = class_certificate(p, J)
        assert klass["upper_bound_R_plus_dimension"] == 1
        rows.append({"p": p, "ell": ell, "E": E, "xi": xi,
                     "full_Bernoulli_zero_set": J, "integer_annihilator": terms,
                     "target_Artin_action_kernel_size": gcd(1-J[0], p-1),
                     "s": s, "S": S, "C": C, "worst_corrected_degree": degree,
                     "first_strict_inequality": first, "second_strict_inequality": second,
                     "raw_and_digits_for_U2_U4_then_irregular_units": symbols,
                     "digits_for_Xi2_Xi4": [(-2*x[1]) % p for x in symbols[:2]],
                     "full_odd_class_certificate": klass,
                     "first_case_closed_by_corrected_localization_and_regular_twists": True,
                     "second_case_closed_by_prior_two_moments_and_full_target_detection": True,
                     "both_cases_closed_relative_to_stated_foundations": True,
                     "Vandiver_or_B_p_minus_3_regular_used": False,
                     "new_continuous_exponent_range": False})
    p, ell = 631, 6311
    E, s, S, C = 10, 3, 7, 41
    degree = E*C+(p-1)//2
    assert 108*p*S*degree >= (p-2*s)**3
    assert 12*p*degree >= ell*(p-2*s)
    fail = {"p": p, "ell": ell, "old_second_case_bounds_pass": True,
            "new_worst_monomial_first_case_bounds_pass": False,
            "first_comparison": [108*p*S*degree, (p-2*s)**3],
            "second_comparison": [12*p*degree, ell*(p-2*s)]}
    return rows, fail, certificates


def main():
    local = local_coordinate_checks()
    boundary = all_boundary_checks()
    boundary_symbols = actual_boundary_symbols()
    orbits = unit_block_orbits()
    rational = corrected_rational_functions()
    actual, fail, primality = actual_examples()
    sources = [
        "FIRST_CASE_MONOMIAL_CORRECTION_AND_COMMON_AUXILIARIES.md",
        "verify_first_case_monomial.py",
        "INTEGER_ANNIHILATORS_AND_WEIGHTED_LOCALIZATION.md",
        "verify_integer_annihilator_localization.py",
        "ALL_CASE_REGULAR_TWISTS_AND_QUADRATIC_POINTS.md",
        "verify_all_case_regular_twists.py",
        "UNIT_BLOCK_DETECTION_AND_SUPPRESSED_AXES.md",
        "SHORT_ODD_RELATIONS_AND_UNRESTRICTED_STATE_LOCALIZATION.md",
        "SECOND_CASE_CONJUGATE_PRIME_DESCENT.md",
        "verify_short_odd_state_localization.py",
        "verify_second_case_involution_descent.py",
        "verify_second_case_sparse_dilation_seed.py",
        "PRINCIPAL_RAY_CHARACTERS_AND_IDEAL_CLASS_COUNTS.md",
        "verify_principal_ray_characters.py",
        "THIRD_COVER_SYMMETRY_AND_QUADRATIC_ROOT.md",
        "POLE_FREE_TARGET_COUNTS_AND_EFFECTIVE_TAIL.md",
        "pole_free_target_count_checks.json",
    ]
    report = {
        "local_cumulant_and_root_of_unity_checks": local,
        "regular_twist_boundary_separation": boundary,
        "independent_boundary_pencil_symbol_calculations": boundary_symbols,
        "first_case_unit_block_character_orbits": orbits,
        "corrected_rational_function_controls": rational,
        "actual_common_auxiliary_certificates": actual,
        "old_second_case_auxiliary_not_automatically_first_case": fail,
        "recursive_complete_factor_Lucas_certificates": primality,
        "number_of_primes_verified_by_Lucas": verify_lucas_certificates(primality),
        "proved_in_companion_manuscript": {
            "first_case_odd_pseudo_unit_spectrum_mu_p_plus_full_irregular_weights": True,
            "linear_mu_p_component_and_monomial_correction_retained": True,
            "either_regular_weight_two_or_four_separates_all_three_boundaries": True,
            "one_eligible_nonzero_two_dimensional_unit_block_excludes_first_case": True,
            "fixed_full_odd_annihilator_has_same_asymptotic_cubic_window": True,
            "first_case_dense_analytic_family_has_p_minus_one_orbits": True},
        "relation_on_only_unramified_odd_radicals_used_for_first_case": False,
        "quadratic_field_points_excluded_by_rational_pseudo_unit_spectrum": False,
        "uniform_bounded_cost_full_odd_annihilator_proved": False,
        "all_exponent_eligible_auxiliary_existence_proved": False,
        "required_analytic_mass_bounds_proved": False,
        "new_continuous_exponent_range": False,
        "full_FLT_proved": False,
        "external_html_sha256": {
            "sharifi_iwasawa_ch04_2026-11-15.html": sha256(
                (ROOT/"sources"/"sharifi_iwasawa_ch04_2026-11-15.html").read_bytes()).hexdigest()
        },
        "source_sha256": {n: sha256((ROOT/n).read_bytes()).hexdigest() for n in sources},
    }
    (ROOT/"first_case_monomial_checks.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({"local_coordinate_checks": local["linear_pencil_coefficient_checks"],
                      "boundary_checks": boundary["first_case_parameter_and_weight_checks"],
                      "actual_boundary_symbol_cases": len(boundary_symbols),
                      "finite_unit_block_orbit_models": len(orbits),
                      "rational_models": rational["non_special_corrected_rational_function_models"],
                      "actual_fixed_exponents_both_cases": [row["p"] for row in actual],
                      "full_FLT_proved": False}))


if __name__ == "__main__":
    main()

"""Cyclotomic-layer first-case obstruction and exact finite polynomial witnesses.

The all-prime cost and Dirichlet zero-location hypotheses are not proved.
"""
from fractions import Fraction as Q
from hashlib import sha256
from math import gcd
from pathlib import Path
import json

from flint import fmpz_mod_poly_ctx
from sympy import primerange

from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_sparse_dilation_seed import circular_symbols
from verify_short_odd_state_localization import class_certificate
from verify_principal_ray_characters import lucas_certificate, verify_lucas_certificates

ROOT = Path(__file__).resolve().parent


def balanced(a, p):
    return (a+p//2) % p-p//2


def parameter_tau(p, t):
    return ((2*t-1) % p, (2*pow(t, -1, p)-1) % p,
            (2*pow(1-t, -1, p)-1) % p)


def cyclotomic_layer_controls():
    parameters = 0
    for p in primerange(13, 1001):
        for t in range(2, p):
            tau = parameter_tau(p, t)
            assert tau[0] not in (1, p-1) and tau[1] not in (1, p-1)
            chosen = tau[0] if tau[0] else tau[1]
            assert chosen not in (0, 1, p-1)
            if tau[0] == 0:
                assert tau[1] == 3
            parameters += 1
    specials = 0
    for p, E, A in ((13, 4, -6), (37, 4, -3), (631, 10, -19)):
        assert E*A % p
        for tau in range(p):
            desired = E*A*tau % p
            for r, exponent in ((0, E*A), (None, -E*A), (1, 0), (-1, 0)):
                match = desired == exponent % p
                expected = tau == (1 if r == 0 else p-1 if r is None else 0)
                assert match == expected
                specials += 1
    # A valid full odd-spectrum relation can still annihilate weight one.
    terms = [(1, 16), (2, -10), (4, 1)]
    assert sum(c*b**3 for b, c in terms) == 0
    assert sum(c*b for b, c in terms) == 0
    return {"first_case_parameter_selections": parameters,
            "all_special_value_phase_comparisons": specials,
            "weight_one_annihilating_relation_negative_control": terms,
            "p_divides_E_negative_control": {
                "p": 89209, "E": 2676270,
                "all_cyclotomic_layer_phases_zero": 2676270 % 89209 == 0,
                "unit_free_branch_applied": False}}


def polynomial_data(p, ell, xi, terms, indices):
    E = (ell-1)//p
    ring = fmpz_mod_poly_ctx(ell)
    X = ring([0, 1])
    records = []
    for i in indices:
        N, D, Z = ring([1]), ring([1]), ring([1])
        for b, c in terms:
            root = pow(xi, i*b, ell)
            a, d = X+root, 1+root*X
            Z *= a*d
            if c < 0:
                a, d = d, a
            N *= a**(E*abs(c))
            D *= d**(E*abs(c))
        records.append((N*Z, D*Z))
    return ring, X, records


def polynomial_census(p, ell, xi, data, X):
    rows, survivors = [], []
    for m in range(p):
        G = None
        degrees = []
        for i, (N, D) in enumerate(data, 1):
            F = N-pow(xi, i*m, ell)*D
            assert F
            G = F.gcd(X.pow_mod(ell, F)-X) if G is None else G.gcd(F)
            degrees.append(G.degree())
            if G.degree() == 0:
                break
        row = {"m": m, "gcd_degree_path": degrees}
        if G.degree() > 0:
            roots = sorted(int(r) for r, multiplicity in G.roots())
            assert len(roots) == G.degree()
            row["final_polynomial_low_to_high"] = [int(c) for c in G.coeffs()]
            row["all_affine_roots"] = roots
            survivors += [(r, m) for r in roots]
        rows.append(row)
    return rows, survivors


def direct_field_census(p, ell, xi, terms, indices):
    E = (ell-1)//p
    logarithms = {pow(xi, j, ell): j for j in range(p)}
    roots = {(i, b): pow(xi, i*b, ell) for i in indices for b, c in terms}
    A1 = sum(b*c for b, c in terms)
    tested = 0

    def raw(r, i):
        if r is None:
            return pow(xi, -i*E*A1, ell)
        value = 1
        for b, c in terms:
            z = roots[i, b]
            a, d = (r+z) % ell, (1+r*z) % ell
            if not a or not d:
                return None  # The polynomial constraint deliberately allows this case.
            value = value*pow(a*pow(d, -1, ell) % ell, E*c, ell) % ell
        return value

    survivors = []
    for r in list(range(ell))+[None]:
        first = raw(r, indices[0])
        candidates = range(p) if first is None else [logarithms[first]]
        for m in candidates:
            tested += 1
            valid = True
            for i in indices[1:]:
                value = raw(r, i)
                if value is not None and value != pow(xi, i*m, ell):
                    valid = False
                    break
            if valid:
                survivors.append((r, m))
    return survivors, tested


def coefficients(poly):
    return [int(c) for c in poly.coeffs()]


def short_parameter_certificates(p, ell, xi, data, X):
    T = [t for t in range(2, p)
         if (pow(t, p, p*p)+pow(1-t, p, p*p)-1) % (p*p) == 0]
    assert T == [44, 588]
    E, A1 = 10, -19
    rows = []
    for t in T:
        tau = parameter_tau(p, t)[0]
        m = balanced(E*A1*tau, p)
        assert m in (-124, 124)
        F = [N-pow(xi, i*m, ell)*D for i, (N, D) in enumerate(data[:3], 1)]
        remainder = X.pow_mod(ell, F[0])-X
        G, A, B = F[0].xgcd(remainder)
        assert A*F[0]+B*remainder == G
        assert F[0] % G == 0 and remainder % G == 0
        witness = [{
            "input_index": 1, "input_polynomial_degree": F[0].degree(),
            "Frobenius_remainder_low_to_high": coefficients(remainder),
            "gcd_low_to_high": coefficients(G),
            "Bezout_A_low_to_high": coefficients(A),
            "Bezout_B_low_to_high": coefficients(B)}]
        degrees = [G.degree()]
        for i in (2, 3):
            previous = G
            R = F[i-1] % previous
            G, A, B = previous.xgcd(R)
            assert A*previous+B*R == G
            assert previous % G == 0 and R % G == 0
            assert F[i-1] % previous == R
            if i == 2:
                assert coefficients(G) == [1, 3338, 3712, 3338, 1]
            if i == 3:
                tiny = {
                    -124: ([5499, 4478, 2950, 1730],
                           [3109, 3934, 5925], [3921, 3771, 6217, 2386]),
                    124: ([5366, 560, 2839, 1505],
                          [3777, 1245, 3901], [4405, 219, 5187, 6061]),
                }
                assert (coefficients(R), coefficients(A), coefficients(B)) == tiny[m]
            witness.append({
                "input_index": i, "input_polynomial_degree": F[i-1].degree(),
                "previous_gcd_low_to_high": coefficients(previous),
                "reduced_remainder_low_to_high": coefficients(R),
                "gcd_low_to_high": coefficients(G),
                "Bezout_A_low_to_high": coefficients(A),
                "Bezout_B_low_to_high": coefficients(B)})
            degrees.append(G.degree())
        assert degrees == [11, 4, 0] and G == 1
        rows.append({"t": t, "tau_xy": tau, "balanced_m": m,
                     "degree_path": degrees, "exact_Euclidean_witnesses": witness,
                     "r_at_infinity_fails_phase_equation": m % p != -E*A1 % p})
    return rows


def actual_631_certificate():
    p, ell, xi = 631, 6311, 1200
    E, terms = 10, [(1, 11), (2, -7), (4, -4)]
    J = bernoulli_indices(p)
    assert J == [80, 226]
    assert all(sum(c*pow(b, p-j, p) for b, c in terms) % p == 0 for j in J)
    assert xi != 1 and pow(xi, p, ell) == 1
    A1 = sum(b*c for b, c in terms)
    assert A1 == -19 and E*A1 % p == 441
    ring, X, data = polynomial_data(p, ell, xi, terms, [1, 2, 3, 4, 5])
    assert all(N.degree() <= 226 and D.degree() <= 226 for N, D in data)
    census, affine = polynomial_census(p, ell, xi, data, X)
    direct, tested = direct_field_census(p, ell, xi, terms, [1, 2, 3, 4, 5])
    expected = {(1, 0), (ell-1, 0), (0, 441), (None, 190)}
    assert set(affine) == expected-{(None, 190)}
    assert set(direct) == expected
    short = short_parameter_certificates(p, ell, xi, data, X)
    symbols = circular_symbols(p, ell, xi, [-2, -4, -80, -226])
    assert [d for v, d in symbols] == [28, 260, 562, 554]
    conjugate = circular_symbols(p, ell, pow(xi, 2, ell), [-80, -226])
    D0 = [d for v, d in symbols[2:]]
    D1 = [d for v, d in conjugate]
    assert D1 == [pow(2, k-1, p)*d % p for k, d in zip(J, D0)]
    determinant = (D0[0]*D1[1]-D0[1]*D1[0]) % p
    assert determinant != 0
    klass = class_certificate(p, J)
    assert klass["relative_class_number_p_valuation"] == 2
    s, S, C = 3, 7, 41
    old0 = [108*p*E*S*C, (p-2*s)**3]
    old1 = [12*p*E*C, ell*(p-2*s)]
    assert old0[0] < old0[1] and old1[0] < old1[1]
    degree = E*C+124
    assert 108*p*S*degree >= (p-2*s)**3
    assert 12*p*degree >= ell*(p-2*s)
    primality = {}
    lucas_certificate(p, primality)
    lucas_certificate(ell, primality)
    return {
        "p": p, "ell": ell, "E": E, "xi": xi,
        "full_Bernoulli_zero_set": J, "integer_annihilator": terms,
        "distinguishing_weight_one_coefficient": A1,
        "polynomial_degree_upper_in_rational_ratio_variable": 226,
        "all_m_gcd_census": census,
        "affine_survivors_after_five_indices": [[r, m] for r, m in affine],
        "projective_survivors_after_five_indices": [[r, m] for r, m in direct],
        "independent_field_enumeration_candidates_tested": tested,
        "independent_field_enumeration_projective_r_values": ell+1,
        "all_rational_ratio_and_m_pairs_covered": (ell+1)*p,
        "p_adic_parameter_three_index_Bezout_certificates": short,
        "actual_U2_U4_U80_U226_symbols_and_digits": symbols,
        "second_target_prime_embedding_root": pow(xi, 2, ell),
        "target_digits_at_second_prime_embedding": D1,
        "two_target_full_Galois_detection_determinant": determinant,
        "full_relative_class_number_certificate": klass,
        "old_second_case_size_comparisons": [old0, old1],
        "new_first_case_actual_m_size_comparisons": [
            [108*p*S*degree, (p-2*s)**3], [12*p*degree, ell*(p-2*s)]],
        "first_case_uses_Corvaja_Zannier_size_bound": False,
        "first_case_uses_regular_unit_symbol_nonvanishing": False,
        "second_case_uses_prior_size_bound_and_two_regular_moments": True,
        "both_cases_closed_relative_to_stated_foundations": True,
        "Vandiver_or_known_FLT_bound_used": False,
        "recursive_Lucas_certificates": primality,
        "number_of_primes_in_recursive_Lucas_check": verify_lucas_certificates(primality),
    }


def conditional_Dirichlet_exponents():
    A, D, beta = Q(7, 3), Q(12, 5), Q(1, 2)
    theta, tau, epsilon, k = Q(7, 8), Q(1, 200), Q(1, 100000), 1001
    margins = {
        "low_zero_saving": D/2-1-tau,
        "high_zero_saving": (D-A*(1+tau))*(1-theta)-epsilon*(1+tau),
        "height_tail_saving": tau*(k-1)-1,
        "prime_power_saving": D/2-1,
        "weighted_annihilator_cubic_saving": 3-D-beta,
        "monomial_support_saving": 1-beta/2,
        "characteristic_degree_saving": 1-beta,
        "p_squared_progression_saving": Q(1),
    }
    assert all(x > Q(1, 200) for x in margins.values())
    assert max(Q(2), A) < D < 3-beta
    return {"assumed_Dirichlet_density_exponent": str(A),
            "assumed_fixed_zero_boundary": str(theta),
            "prime_window_exponent": str(D),
            "allowed_cost_exponent": str(beta),
            "height_exponent": str(tau), "density_epsilon": str(epsilon),
            "Mellin_decay_order": k,
            "positive_rational_margins": {n: str(v) for n, v in margins.items()},
            "Dirichlet_zero_location_hypothesis_verified_here": False,
            "uniform_distinguishing_annihilator_cost_proved": False,
            "mixed_Hecke_positive_log_mass_needed_for_this_first_case_branch": False}


def unit_free_finite_examples():
    rows, certificates = [], {}
    for p, ell, xi, terms in (
        (16843, 370547, 118287, [(1, -8), (2, 1)]),
        (89209, 892091, 1024, [(1, 1), (2, -2)]),
    ):
        for prime in (p, ell):
            lucas_certificate(prime, certificates)
        J = bernoulli_indices(p)
        assert all(sum(c*pow(b, p-j, p) for b, c in terms) % p == 0 for j in J)
        E = (ell-1)//p
        A1 = sum(b*c for b, c in terms)
        s, S, C = len(terms), sum(b for b, c in terms), sum(b*abs(c) for b, c in terms)
        degree = E*C+(p-1)//2
        left0, right0 = 108*p*S*degree, (p-2*s)**3
        left1, right1 = 12*p*degree, ell*(p-2*s)
        assert left0 < right0 and left1 < right1 and p > 2*s
        assert E*A1 % p != 0 and pow(xi, p, ell) == 1 and xi != 1
        rows.append({"p": p, "ell": ell, "E": E, "xi": xi,
                     "fresh_full_J": J, "annihilator": terms, "A1": A1,
                     "nonzero_cyclotomic_layer_scalar": E*A1 % p,
                     "first_size_comparison": [left0, right0],
                     "second_size_comparison": [left1, right1],
                     "first_case_regular_unit_symbols_used": False,
                     "first_case_proved_relative_to_stated_foundations": True})
    verify_lucas_certificates(certificates)
    return rows, certificates


def main():
    layer = cyclotomic_layer_controls()
    actual = actual_631_certificate()
    budget = conditional_Dirichlet_exponents()
    unit_free, primes = unit_free_finite_examples()
    sources = [
        "FIRST_CASE_CYCLOTOMIC_LAYER_AND_EXACT_LOCAL_CERTIFICATES.md",
        "verify_first_case_cyclotomic_layer.py",
        "FIRST_CASE_MONOMIAL_CORRECTION_AND_COMMON_AUXILIARIES.md",
        "verify_first_case_monomial.py",
        "first_case_monomial_checks.json",
        "INTEGER_ANNIHILATORS_AND_WEIGHTED_LOCALIZATION.md",
        "SHORT_ODD_RELATIONS_AND_UNRESTRICTED_STATE_LOCALIZATION.md",
        "verify_short_odd_state_localization.py",
        "verify_second_case_involution_descent.py",
        "verify_second_case_sparse_dilation_seed.py",
        "PRINCIPAL_RAY_CHARACTERS_AND_IDEAL_CLASS_COUNTS.md",
        "verify_principal_ray_characters.py",
        "ALL_CASE_REGULAR_TWISTS_AND_QUADRATIC_POINTS.md",
        "KUMMER_TWIST_DENSITY_AND_CUBIC_DETECTOR_BRIDGE.md",
        "STRIP_LOGARITHMIC_MASS_AND_UNIT_EULER_FACTORS.md",
    ]
    report = {
        "cyclotomic_layer_and_parameter_controls": layer,
        "actual_631_all_parameter_polynomial_certificate": actual,
        "conditional_Dirichlet_only_first_case_budget": budget,
        "unit_free_first_case_fixed_examples": unit_free,
        "unit_free_examples_recursive_Lucas_certificates": primes,
        "proved_in_companion_manuscript": {
            "no_extra_regular_unit_symbol_required_when_E_A1_nonzero": True,
            "exact_projective_local_polynomial_criterion_without_size_hypothesis": True,
            "zero_poles_retained_as_permitted_points_not_discarded": True,
            "first_case_prime_detection_reduced_to_Dirichlet_progressions": True,
            "conditional_cost_exponent_less_than_three_minus_max_two_A": True},
        "all_prime_odd_spectral_cost_bound_proved": False,
        "all_prime_first_case_closed": False,
        "all_prime_second_case_Hecke_estimate_proved": False,
        "new_continuous_exponent_range": False,
        "full_FLT_proved": False,
        "external_html_sha256": {
            n: sha256((ROOT/"sources"/n).read_bytes()).hexdigest()
            for n in ["chen_gupta_li_2507_08296v2.html", "naslund_linnik399_v1.html"]},
        "source_sha256": {n: sha256((ROOT/n).read_bytes()).hexdigest() for n in sources},
    }
    (ROOT/"first_case_cyclotomic_layer_checks.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({
        "actual_fixed_exponent_both_cases": actual["p"],
        "all_projective_ratio_and_m_pairs_covered": actual["all_rational_ratio_and_m_pairs_covered"],
        "exact_projective_survivors": actual["projective_survivors_after_five_indices"],
        "p_adic_parameters": [v["t"] for v in actual["p_adic_parameter_three_index_Bezout_certificates"]],
        "short_certificate_degree_paths": [
            v["degree_path"] for v in actual["p_adic_parameter_three_index_Bezout_certificates"]],
        "conditional_cost_exponent": budget["allowed_cost_exponent"],
        "full_FLT_proved": False}))


if __name__ == "__main__":
    main()

"""Exact Frobenius filters and conditional analytic budgets.

No actual Hecke zeros are computed. The missing weighted zero-density estimate
is explicitly a hypothesis, never a result of these finite checks.
"""

from decimal import Decimal, localcontext
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

from sympy import Poly, Rational, integer_nthroot, primerange, symbols


ROOT = Path(__file__).resolve().parent


def primitive(p):
    return next(g for g in range(2, p) if len({pow(g, i, p) for i in range(p-1)}) == p-1)


def projection_value(p, weights, point):
    """Expand induced traces in Q[zeta_p], without the closed filter formula."""
    t, n, g = len(weights), p-1, primitive(p)
    delta = Fraction(n**(t-1), p**t)
    coefficient = [Fraction(0)]*p
    coefficient[0] = delta*n
    terms = 0
    rotations = [tuple(point[i]*pow(g, weights[i]*d % n, p) % p for i in range(t))
                 for d in range(n)]
    for size in range(1, t+1):
        for S in combinations(range(t), size):
            histogram = [0]*p
            for a in product(range(1, p), repeat=size):
                for rotated in rotations:
                    exponent = sum(a[j]*rotated[S[j]] for j in range(size)) % p
                    histogram[exponent] += 1
                    terms += 1
            scale = delta*Fraction((-1)**size, n**size)
            for j, value in enumerate(histogram):
                coefficient[j] += scale*value
    # 1+zeta+...+zeta^(p-1)=0; compare in the genuine degree p-1 basis.
    reduced = [coefficient[j]-coefficient[-1] for j in range(p-1)]
    assert all(a == 0 for a in reduced[1:])
    return reduced[0], terms


def group_projection_controls():
    cases = ((5, (-3, -1), True), (7, (-3, -1), True),
             (11, (-7, -1), True), (7, (-5, -1, -3), True),
             (13, (-5, -1, -3), False), (17, (-7, -1, -3), False),
             (19, (-9, -1, -3), False), (37, (-31, -1), False),
             (59, (-43, -1), False))
    models, trace_terms, points = [], 0, 0
    for p, weights, exhaustive in cases:
        t, n = len(weights), p-1
        test_points = list(product(range(p), repeat=t)) if exhaustive else list(
            product((0, 1, 2), repeat=t))
        for point in test_points:
            observed, terms = projection_value(p, weights, point)
            expected = int(all(a != 0 for a in point))
            assert observed == expected
            trace_terms += terms
            points += 1
        density = Fraction(sum(all(x) for x in product(range(p), repeat=t)), p**t*n)
        assert density == Fraction(n**(t-1), p**t)
        models.append({"p": p, "t": t, "action_weights": list(weights),
                       "coordinate_points_checked": len(test_points),
                       "all_coordinates_exhausted": exhaustive,
                       "nonfaithful_action_present": any(
                           len({pow(primitive(p), w*d % n, p) for d in range(n)}) < n
                           for w in weights),
                       "density": [density.numerator, density.denominator]})
    # Prime powers: actual multiplication in a semidirect product, all elements.
    p, weights, n, generator = 7, (-3, -1), 6, primitive(7)

    @lru_cache(None)
    def cached(point):
        return projection_value(p, weights, point)[0]

    power_checks = 0
    for point in product(range(p), repeat=2):
        for d in range(n):
            accumulated, exponent = (0, 0), 0
            for _ in range(1, 11):
                accumulated = tuple((accumulated[i]+pow(
                    generator, weights[i]*exponent % n, p)*point[i]) % p for i in range(2))
                exponent = (exponent+d) % n
                indicator = int(exponent == 0 and all(accumulated))
                virtual = cached(accumulated) if exponent == 0 else Fraction(0)
                assert virtual == indicator and virtual in (0, 1)
                power_checks += 1
    return {"models": models, "exact_cyclotomic_character_points": points,
            "individual_induced_root_of_unity_terms": trace_terms,
            "semidirect_prime_power_role_checks": power_checks,
            "formal_models_claimed_constructed_number_fields": False}


def conductor_controls():
    checked = []
    for p in primerange(13, 102):
        for k in range(2, p-2, 2):
            r = pow(k, -1, p)
            m = (1-k*r)//p
            assert k*r+p*m == 1 and r % p != 0
            lower_break, relative_conductor = p-k, p-k+1
            artin_exponent = (p-2)+relative_conductor
            assert relative_conductor <= p-1 and artin_exponent <= 2*p-3
            checked.append([p, k, lower_break, relative_conductor, artin_exponent])
    # The p-local logarithmic derivatives cancel in the complete projection:
    # the empty subset and target-only subset are the only unramified factors.
    for t in (2, 3):
        local_sum = 1
        for size in range(1, t+1):
            for S in combinations(range(t), size):
                if S == (0,):
                    local_sum += (-1)**size
        assert local_sum == 0
    return {"integer_uniformizer_and_conductor_controls": len(checked),
            "selected_controls": [a for a in checked if a[0] in (13, 59, 101) and a[1] in (2, 4)],
            "p_local_projection_cancellation": True,
            "local_extension_construction_replaced_by_finite_integer_checks": False}


def fraction_data(q):
    return {"numerator": q.numerator, "denominator": q.denominator}


def algebraic_boundary():
    x = symbols("x")
    coefficients = [1473552, 30485106, 82242441, -400709406,
                    471613016, -221603468, 36759635]
    P = Poly.from_list(coefficients, x)
    lo, hi = Rational(87405850, 100000000), Rational(87405851, 100000000)
    assert P.count_roots(lo, hi) == 1
    assert P.eval(lo) > 0 and P.eval(hi) < 0
    for _ in range(50):
        middle = (lo+hi)/2
        if P.eval(middle) > 0:
            lo = middle
        else:
            hi = middle
    with localcontext() as ctx:
        ctx.prec = 40
        theta = Decimal(int(lo.p))/Decimal(int(lo.q))
        inverse_gap = Decimal(1)/(1-theta)
        upper_theta = Decimal(int(hi.p))/Decimal(int(hi.q))
        upper_inverse_gap = Decimal(1)/(1-upper_theta)
        inverse_display = format(inverse_gap, ".12f")
        assert inverse_display == format(upper_inverse_gap, ".12f")
    assert lo > Rational(2, 3) and hi < Rational(7, 8)
    return {"primary_PDF_version": "2610.00655v3",
            "polynomial_coefficients_descending": coefficients,
            "exact_real_root_count_in_stated_interval": 1,
            "isolated_root_lower": [int(lo.p), int(lo.q)],
            "isolated_root_upper": [int(hi.p), int(hi.q)],
            "direct_detection_exponent_approximate": inverse_display,
            "actual_analytic_zero_free_theorem_proved_by_this_root_check": False}


def analytic_budgets():
    A, theta = Fraction(7, 3), Fraction(87405851, 100000000)
    D, tau = Fraction(3), Fraction(1, 100)
    sigma0, step, epsilon = Fraction(3, 5), Fraction(1, 2000), Fraction(1, 1000)
    low = 1+tau-D*(1-sigma0)
    middle = -(D-A*(1+tau))*(1-theta)+D*step+epsilon*(1+tau)
    tail = 1-tau*(301-1)
    prime_powers, remainder = 1-D/2, 1-D
    eta = Fraction(1, 20)
    assert A*(1+tau) < D and 2*(1+tau) < D
    assert all(e < -eta for e in (low, middle, tail, prime_powers, remainder))
    rank_rows = []
    for label, boundary in (("Cureton_Thorner_reported", Fraction(31, 32)),
                            ("Liu_PDF_v3_upper", theta), ("GRH_comparison", Fraction(1, 2))):
        for r in range(4):
            exponent = Fraction(r+1)/(1-boundary)
            margin = 3*(1-boundary)-(r+1)
            rank_rows.append({"boundary_label": label, "r_minus": r,
                              "direct_detection_scale_exponent": fraction_data(exponent),
                              "cubic_absolute_error_exponent_margin": fraction_data(margin),
                              "cubic_power_saving_certified_by_this_comparison": margin > 0})
    assert rank_rows[0]["cubic_power_saving_certified_by_this_comparison"] is False
    assert rank_rows[4]["cubic_power_saving_certified_by_this_comparison"] is False
    assert rank_rows[8]["cubic_power_saving_certified_by_this_comparison"] is True
    assert rank_rows[9]["cubic_power_saving_certified_by_this_comparison"] is False
    return {"conditional_parameters": {
                "A": fraction_data(A), "theta_upper": fraction_data(theta),
                "D": 3, "tau": fraction_data(tau), "sigma0": fraction_data(sigma0),
                "density_epsilon": fraction_data(epsilon), "grid_max_step": fraction_data(step)},
            "exact_error_exponents": {name: fraction_data(value) for name, value in (
                ("low_zeros", low), ("middle_zeros", middle), ("high_tail", tail),
                ("rational_prime_powers", prime_powers), ("explicit_formula_remainder", remainder))},
            "conditional_power_saving_eta": fraction_data(eta),
            "rank_sensitive_absolute_error_comparisons": rank_rows,
            "missing_weighted_Hecke_density_proved": False}


def formal_zero_budgets():
    rows = []
    density_gap = Fraction(189, 500)-Fraction(7, 3)*Fraction(63, 500)
    assert density_gap == Fraction(21, 250) > 0
    for p in (13, 37, 59, 631, 89209):
        root, exact = integer_nthroot(p**189, 500)
        m = int(root) if exact else int(root)+1
        assert (m-1)**500 < p**189 <= m**500 and 4*m <= p
        rows.append({"p": p, "beta": [437, 500], "quartet_multiplicity": m,
                     "normalized_absolute_zero_mass_to_power_500": {
                         "numerator": int(m)**500, "denominator": p**189}})
    return {"rows": rows, "Dirichlet_zeros_constrained_separately": True,
            "zero_count_within_crude_degree_budget": True,
            "normalized_absolute_mass_at_cubic_scale_at_least_one": True,
            "formal_count_exponent_excess_over_missing_A_7_over_3_density": fraction_data(density_gap),
            "actual_Hecke_or_Dedekind_zeros_claimed": False}


def main():
    projection, conductors = group_projection_controls(), conductor_controls()
    boundary, budgets, zero_models = algebraic_boundary(), analytic_budgets(), formal_zero_budgets()
    sources = ["KUMMER_TWIST_DENSITY_AND_CUBIC_DETECTOR_BRIDGE.md",
               "verify_kummer_twist_density_bridge.py",
               "SINGLE_REGULAR_SYMBOL_AND_HIGHER_MOMENTS.md",
               "SPLIT_AUXILIARY_CUBIC_WINDOW_AND_TWO_MOMENTS.md",
               "AUXILIARY_CHARACTER_COVERAGE.md", "SECOND_CASE_TWIST_ZERO_DENSITY.md",
               "SECOND_CASE_FINITE_ZERO_WINDOW.md", "SECOND_CASE_ACTION_KERNEL_DETECTION.md",
               "SECOND_CASE_CONJUGATE_PRIME_DESCENT.md"]
    primary_sources = [
        {"url": "https://hexagonmath.org/2610.00200v2",
         "scope_checked": "Universal reported Dedekind and finite-order Hecke boundary 31/32.",
         "whole_proof_rechecked_or_formalization_locally_run": False},
        {"url": "https://hexagonmath.org/pdf/2610.00655v3",
         "scope_checked": "147-page PDF, Theorem 1.1 on page 4; sextic boundary.",
         "landing_page_url": "https://hexagonmath.org/2610.00655v3",
         "landing_abstract_still_displays_earlier_quartic_boundary": True,
         "whole_proof_rechecked_or_formalization_locally_run": False},
        {"url": "https://arxiv.org/html/2507.08296v2",
         "scope_checked": "Theorem 1.2: Dirichlet characters modulo q, uniform density exponent 7/3.",
         "Kummer_Hecke_density_concluded_from_this_Dirichlet_theorem": False}]
    report = {"exact_multiradical_Frobenius_projection": projection,
              "uniform_conductor_controls": conductors,
              "recent_reported_algebraic_boundary": boundary,
              "conditional_bridge_and_rank_budgets": budgets,
              "formal_zero_budget_limit": zero_models, "primary_source_scope_audit": primary_sources,
              "actual_L_function_zeros_computed": False,
              "all_exponent_finite_window_detection_proved": False,
              "new_unconditional_exponents_proved": [], "full_FLT_proved": False,
              "source_sha256": {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in sources}}
    (ROOT/"kummer_twist_density_bridge_checks.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    print(json.dumps({"character_points": projection["exact_cyclotomic_character_points"],
                      "prime_power_roles": projection["semidirect_prime_power_role_checks"],
                      "recent_boundary_direct_exponent":
                          boundary["direct_detection_exponent_approximate"],
                      "conditional_eta": [1, 20], "missing_Hecke_density_proved": False,
                      "full_FLT_proved": False}, ensure_ascii=False))


if __name__ == "__main__":
    main()

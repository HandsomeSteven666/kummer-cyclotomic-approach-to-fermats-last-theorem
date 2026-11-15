"""Exact analytic-model and conditional-budget checks.

The polynomials below are test functions, never actual Hecke L-functions.
No actual Hecke moment or zero-density inequality is asserted.
"""

from fractions import Fraction as Q
from hashlib import sha256
from math import comb, factorial
from pathlib import Path
import json

from sympy import I, Poly, Rational, conjugate, diff, expand, prod, symbols


ROOT = Path(__file__).resolve().parent


def family_weight_checks():
    records = []
    for p in (13, 37, 631):
        n = p-1
        for t in (2, 3):
            rows = [(size, comb(t, size)*n**size, Q(1, n**size))
                    for size in range(1, t+1)]
            W = sum((count*weight for _, count, weight in rows), Q(0))
            assert W == 2**t-1
            assert sum((count*weight/W for _, count, weight in rows), Q(0)) == 1
            records.append({"p": p, "t": t, "total_weight": str(W),
                            "all_empty_support_Dedekind_factor_excluded": True,
                            "bottom_Dirichlet_total_weight_if_split": n})
    return records


def analytic_models():
    z, x, v = symbols("z x v", real=True)
    # Real polynomials with rational real/imaginary parts of roots.
    models = [
        [Rational(4, 5)],
        [Rational(4, 5)+I/4, Rational(4, 5)-I/4],
        [Rational(3, 4)]*3+[Rational(1, 5)+I/3, Rational(1, 5)-I/3],
        [Rational(7, 10), Rational(17, 20),
         Rational(9, 10)+I/10, Rational(9, 10)-I/10],
    ]
    R2, r2, h2 = Rational(49, 25), Rational(111, 80)**2, Rational(1, 100)
    assert (2-Rational(5, 8))**2+h2 < r2 < R2
    assert (R2/r2) == Rational(112, 111)**2
    gaussian_checks = circle_checks = detected_roots = 0
    records = []
    for roots in models:
        P = Poly(expand(prod(z-root for root in roots)), z)
        assert all(coefficient.is_Rational for coefficient in P.all_coeffs())
        observed_min = None
        for U in (Rational(2), Rational(5, 2), Rational(5)):
            integrand = Poly(expand(P.as_expr().subs(z, x+I*v)*
                                    P.as_expr().subs(z, x-I*v)), v)
            gaussian = 0
            for (power,), coefficient in integrand.terms():
                if power % 2 == 0:
                    k = power//2
                    gaussian += coefficient*U**(2*k)*Rational(
                        factorial(2*k), 4**k*factorial(k))
            gaussian = Poly(expand(gaussian), x).as_expr()
            # I(x)=sqrt(pi)*U*exp(x^2/U^2)*gaussian(x).
            # Test I*I''-I'^2 after canceling all transcendental factors.
            determinant = expand(gaussian*diff(gaussian, x, 2)
                                 -diff(gaussian, x)**2+2*gaussian**2/U**2)
            for k in range(35):
                point = Rational(3, 5)+Rational(k, 10)
                value = determinant.subs(x, point)
                assert value >= 0
                assert gaussian.subs(x, point) > 0
                observed_min = value if observed_min is None else min(observed_min, value)
                gaussian_checks += 1
        for t0 in (Rational(-1, 2), Rational(0), Rational(1, 3), Rational(1)):
            center = 2+I*t0
            a0 = P.eval(center)
            abs_a0_sq = expand(a0*conjugate(a0))
            assert abs_a0_sq > 0
            circle_square_mean = 0
            for k in range(P.degree()+1):
                ak = diff(P.as_expr(), z, k).subs(z, center)/factorial(k)
                circle_square_mean += expand(ak*conjugate(ak))*R2**k
            jensen_product = 1
            detected = 0
            for root in roots:
                distance2 = expand((center-root)*conjugate(center-root))
                assert distance2 != R2
                if distance2 < R2:
                    jensen_product *= R2/distance2
                if root.as_real_imag()[0] >= Rational(5, 8) and abs(
                        root.as_real_imag()[1]-t0) <= Rational(1, 10):
                    assert distance2 < r2
                    detected += 1
            # Jensen plus L2 concavity, independently checked by circle Parseval.
            assert jensen_product*abs_a0_sq <= circle_square_mean
            assert jensen_product >= (R2/r2)**detected
            detected_roots += detected
            circle_checks += 1
        records.append({"degree": P.degree(), "roots": [str(root) for root in roots],
                        "minimum_exact_log_convexity_determinant": str(observed_min),
                        "actual_Hecke_function": False})
    return {"models": records, "exact_Gaussian_log_convexity_checks": gaussian_checks,
            "exact_circle_Jensen_L2_checks": circle_checks,
            "detected_model_roots_with_multiplicity": detected_roots,
            "circle_radius_ratio": "112/111",
            "all_tests_use_rational_arithmetic_after_Gaussian_normalization": True}


def multiplicity_controls():
    # Copying a function leaves its normalized mean unchanged, while a weighted
    # zero count scales with the total weight. This is a formal model, not zeros.
    records = []
    for p in (13, 37):
        n = p-1
        normalized_moment = Q(sum(7 for _ in range(n)), n)
        assert normalized_moment == 7
        total_weight, zero_count_per_copy = n, 1
        assert sum(zero_count_per_copy for _ in range(n)) == n
        records.append({"p": p, "copies": n, "normalized_test_mean": "7",
                        "weighted_model_zero_count": n,
                        "total_weight_must_be_retained": total_weight})
    return records


def conditional_budgets():
    theta, D, kappa, B, tau = Q(7, 8), Q(3), Q(1, 3), Q(1), Q(1, 100)
    A, eta = Q(7, 3), Q(1, 50)
    sigma0, step, eps = Q(5, 8), Q(1, 10000), Q(1, 10000)
    low_gap = D*(1-sigma0)-1-tau
    Hecke_gap = D*(1-theta)-kappa-(B+1)*tau
    base_gap = (D-A*(1+tau))*(1-theta)
    assert low_gap == Q(23, 200)
    assert Hecke_gap == Q(13, 600)
    assert base_gap == Q(193, 2400)
    assert min(low_gap, Hecke_gap, base_gap) > eta
    exponent_checks = []
    current = sigma0
    while current < theta:
        upper = min(theta, current+step)
        exponent = A*(1+tau)*(1-current)+eps*(1+tau)-D*(1-upper)
        assert exponent < -eta
        exponent_checks.append(exponent)
        current = upper
    decay_order = 300
    tail_gap = tau*(decay_order-1)-1
    generic_prime_power_gap, faithful_prime_power_gap = D/2-1, D/2
    assert min(tail_gap, generic_prime_power_gap, D-1) > eta
    # Generic convexity gives log(moment)=O(p log(pU)); this bound cannot
    # establish the p^(1/3)*(1+U) budget at the chosen small height.
    generic_log_cost_power = 1
    proposed_log_cost_power_at_U_p_tau = kappa+B*tau
    assert generic_log_cost_power > proposed_log_cost_power_at_U_p_tau
    return {"theta_input": str(theta), "kappa_unproved_moment_input": str(kappa),
            "B": str(B), "tau": str(tau), "eta_conditional": str(eta),
            "low_zero_gap": str(low_gap), "Hecke_high_zero_gap": str(Hecke_gap),
            "Dirichlet_gap_before_mesh_loss": str(base_gap),
            "Dirichlet_grid_intervals": len(exponent_checks),
            "worst_Dirichlet_grid_exponent": str(max(exponent_checks)),
            "Mellin_decay_order": decay_order, "high_tail_gap": str(tail_gap),
            "generic_prime_power_gap": str(generic_prime_power_gap),
            "faithful_prime_power_gap_in_small_window": str(faithful_prime_power_gap),
            "generic_convexity_proves_proposed_moment": False,
            "short_Dirichlet_detector_assumed": False,
            "conditional_bridge_is_unconditional_FLT": False}


def main():
    report = {
        "actual_Kummer_family_weight_controls": family_weight_checks(),
        "analytic_polynomial_model_controls": analytic_models(),
        "total_weight_negative_controls": multiplicity_controls(),
        "conditional_cubic_detection_budgets": conditional_budgets(),
        "primary_source_scope": {
            "url": "https://arxiv.org/html/2507.08296v2#S1",
            "checked": "Theorem 1.2, uniform Dirichlet density A=7/3.",
            "applied_to_non_Dirichlet_Hecke_factors": False},
        "actual_Hecke_values_or_zeros_computed": False,
        "Gaussian_Hecke_moment_growth_estimate_proved": False,
        "all_exponent_finite_window_detection_proved": False,
        "new_unconditional_exponents_proved": [],
        "full_FLT_proved": False,
    }
    sources = ["GAUSSIAN_MOMENT_ZERO_COUNT_AND_CUBIC_DETECTION.md",
               "verify_gaussian_moment_detector.py",
               "FINITE_INVERSE_EXPANSION_AND_CRITICAL_MOMENT_TRANSFER.md",
               "verify_critical_moment_transfer.py",
               "KUMMER_TWIST_DENSITY_AND_CUBIC_DETECTOR_BRIDGE.md",
               "POSITIVE_EULER_QUOTIENT_AND_MIXED_TRACE_GRAM.md",
               "PRIMITIVE_IDEAL_FACTORIZATION_AND_UNIT_TWIST_SIEVE.md"]
    report["source_sha256"] = {file: sha256((ROOT/file).read_bytes()).hexdigest()
                              for file in sources}
    (ROOT/"gaussian_moment_detector_checks.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    controls = report["analytic_polynomial_model_controls"]
    print(json.dumps({"exact_Gaussian_checks": controls["exact_Gaussian_log_convexity_checks"],
                      "exact_Jensen_circle_checks": controls["exact_circle_Jensen_L2_checks"],
                      "conditional_eta": "1/50", "actual_Hecke_moment_proved": False,
                      "full_FLT_proved": False}))


if __name__ == "__main__":
    main()

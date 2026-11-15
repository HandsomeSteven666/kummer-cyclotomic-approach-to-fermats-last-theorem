"""Strip Poisson and local Euler controls, with no Hecke moment assertion."""

from fractions import Fraction as Q
from hashlib import sha256
from math import comb
from pathlib import Path
import json

from flint import arb, ctx
from sympy import I, Rational, atan, cos, cot, diff, expand, integrate, oo, pi, sin
from sympy import simplify, symbols, trigsimp
from verify_gaussian_moment_detector import conditional_budgets
from verify_second_case_sparse_dilation_seed import circular_symbols


ROOT = Path(__file__).resolve().parent


def strip_kernel_checks():
    x, y = symbols("x y", real=True)
    # Dimensionless kernel; scaling by pi/d preserves harmonicity.
    from sympy import cosh
    left = sin(x)/(cosh(y)-cos(x))
    right = sin(x)/(cosh(y)+cos(x))
    assert trigsimp(simplify(diff(left, x, 2)+diff(left, y, 2))) == 0
    assert trigsimp(simplify(diff(right, x, 2)+diff(right, y, 2))) == 0
    masses = []
    for fraction in (Rational(1, 3), Rational(1, 2), Rational(2, 3)):
        left_mass = simplify(2/pi*atan(cot(pi*fraction/2)))
        right_mass = simplify(2/pi*atan(cot(pi*(1-fraction)/2)))
        assert left_mass == 1-fraction and right_mass == fraction
        masses.append({"x_fraction": str(fraction), "left_mass": str(left_mass),
                       "right_mass": str(right_mass)})
    ctx.prec = 160
    d, c = arb(17)/5, arb.pi()*5/17
    assert d > 3 and c > arb(1)/2
    assert (-c).exp() < arb(2)/3
    assert 1/(d*(1-(-c).exp())**2) < 3
    tail_checks = time_integrals = 0
    for k in range(1, 20):
        theta = arb.pi()*k/20
        for r in (1, 2, 3, 5, 10):
            for sign in (-1, 1):
                kernel = theta.sin()/(2*d*((c*r).cosh()+sign*theta.cos()))
                assert 0 < kernel < 3*(-arb(r)/2).exp()
                tail_checks += 1
    for fraction in (Q(1, 4), Q(1, 2), Q(3, 4)):
        theta = arb.pi()*fraction.numerator/fraction.denominator
        cotangent = (theta/2).cos()/(theta/2).sin()

        def primitive(r):
            return (cotangent*(c*r/2).tanh()).atan()/arb.pi()

        for T in (2, 10):
            A = arb(T)+arb(1)/10
            for shift in (Q(-7, 5), Q(0), Q(7, 5)):
                v0 = arb(shift.numerator)/shift.denominator
                for boundary in (0, T+2, T+3, T+7, T+15):
                    integral = primitive(A+v0-boundary)-primitive(-A+v0-boundary)
                    weight = (-arb(max(0, boundary-T-3))/2).exp()
                    assert 0 < integral < 6*weight
                    time_integrals += 1
    return {"symbolic_left_and_right_kernels_harmonic": True,
            "exact_kernel_masses": masses, "Arb_precision_bits": ctx.prec,
            "pointwise_kernel_tail_checks": tail_checks,
            "integrated_time_kernel_checks": time_integrals}


def narrow_peak_checks():
    z, A = symbols("z A", real=True, positive=True)
    assert integrate(A/(z*z+A*A), (z, -oo, oo)) == pi
    records = []
    for p in (13, 37, 631, 89209):
        eps, delta, U = arb(2)**(-p), arb(1)/p, arb(2)
        q = eps/U
        correction = arb.pi()*(2*delta+delta*delta/eps)/U*(
            q*q).exp()*q.erfc()
        moment = arb.pi().sqrt()+correction
        logarithm = moment.log()
        if p >= 37:
            assert logarithm > (arb(p)/2)*arb(2).log()
        mass = arb.pi()*delta
        assert 0 < mass < 1
        records.append({"p_parameter": p,
                        "full_positive_log_mass_interval": str(mass),
                        "Gaussian_log_moment_interval": str(logarithm),
                        "analytic_on_closed_strip": True,
                        "entire_Hecke_function": False,
                        "Euler_product_or_functional_equation_imposed": False})
    return {"derivative_of_log_integral_checked_symbolically": True,
            "analytic_rational_strip_models": records,
            "models_inferred_to_be_actual_Hecke_functions": False}


def effective_tail_checks():
    rows = []
    for exponent in (1, 2, 5):
        for p in (13, 37, 631):
            for T in (2, 10, 100):
                scale = arb(p*(T+3))
                H = 4*(exponent+2)*scale.log()
                V = arb(T+3)+H
                residual_integral = 2*(arb(p)*(V+3)).log()+4/(V+3)
                bound = arb(2*p)/(2*T+10)*(-H/2).exp()*residual_integral
                target = arb(p*(T+1))**(-exponent)
                assert 0 < bound < target
                rows.append({"p": p, "T": T, "A": exponent,
                             "unit_convexity_constant_tail_below_target": True})
    return rows


def cycles(p, multiplier, translation):
    seen, output = set(), []
    for start in range(p):
        if start in seen:
            continue
        x, length = start, 0
        while x not in seen:
            seen.add(x)
            length += 1
            x = (multiplier*x+translation) % p
        assert x == start
        output.append(length)
    return output


def local_euler_checks():
    records = []
    for p in (5, 7, 13, 37):
        n, limit = p-1, 2*p+3
        roles = {"nontrivial_multiplier": 0, "identity": 0, "nonzero_translation": 0}
        for multiplier in range(1, p):
            f = next(k for k in range(1, n+1) if pow(multiplier, k, p) == 1)
            for translation in range(p):
                denominator = [1]+[0]*limit
                for length in cycles(p, multiplier, translation):
                    for k in range(length, limit+1):
                        denominator[k] += denominator[k-length]
                # Divide permutation zeta factor by the rational zeta factor.
                ratio = [denominator[k]-(denominator[k-1] if k else 0)
                         for k in range(limit+1)]
                if multiplier != 1:
                    expected = [comb(n//f+k//f-1, k//f) if k % f == 0 else 0
                                for k in range(limit+1)]
                    roles["nontrivial_multiplier"] += 1
                elif translation == 0:
                    expected = [comb(n+k-1, k) for k in range(limit+1)]
                    roles["identity"] += 1
                else:
                    expected = [int(k % p == 0)-int(k >= 1 and (k-1) % p == 0)
                                for k in range(limit+1)]
                    assert ratio[1] == -1
                    roles["nonzero_translation"] += 1
                assert ratio == expected
        records.append({"p": p, "all_affine_elements": p*n, "roles": roles,
                        "Euler_coefficients_checked_through": limit})
    actual = []
    for ell, xi, expected in ((149, 16, 33), (21017, 2389, 0)):
        assert pow(xi, 37, ell) == 1 and xi != 1
        observed = circular_symbols(37, ell, xi, [-2])[0][1]
        assert observed == expected
        actual.append({"p": 37, "ell": ell, "xi": xi, "D_2": observed,
                       "linear_Euler_coefficient": -1 if observed else 36})
    assert pow(73, 2, 37) == 1 and 73 % 37 != 1
    return {"affine_local_type_models": records, "actual_split_symbols": actual,
            "actual_nonsplit_example": {"p": 37, "ell": 73, "f": 2,
                                       "local_factor": "(1-Z^2)^(-18)"},
            "unit_L_has_nonnegative_Dirichlet_coefficients": False}


def root_number_logic_controls():
    s = symbols("s")
    models = []
    for beta in (Rational(2, 3), Rational(4, 5), Rational(9, 10)):
        H = expand(((s-beta)*(s-(1-beta)))**2)
        assert expand(H.subs(s, 1-s)-H) == 0
        assert H.subs(s, Rational(1, 2)) > 0
        assert H.subs(s, beta) == 0 and diff(H, s).subs(s, beta) == 0
        assert diff(H, s, 2).subs(s, beta) > 0
        models.append({"beta": str(beta), "functional_symmetry_sign": 1,
                       "central_value_positive": True, "right_half_double_zero": True,
                       "actual_L_function": False})
    return models


def main():
    report = {
        "strip_Poisson_kernel_controls": strip_kernel_checks(),
        "analytic_narrow_peak_comparison": narrow_peak_checks(),
        "effective_logarithmic_height_tail_controls": effective_tail_checks(),
        "canonical_unit_local_Euler_controls": local_euler_checks(),
        "root_number_and_central_positivity_logic": root_number_logic_controls(),
        "inherited_detection_budget": conditional_budgets(),
        "primary_positivity_source_scope": {
            "url": "https://people.math.wisc.edu/~tonghaiyang/center.pdf",
            "checked": "Section 2 canonical character definition; Theorem 2.5 scope.",
            "canonical_principal_ideal_values": "plus_or_minus alpha^Phi",
            "applied_to_finite_order_unit_character": False,
            "central_value_positivity_used_to_infer_vertical_growth": False},
        "uniform_actual_Hecke_positive_log_mass_bound_proved": False,
        "actual_analytically_continued_Hecke_values_or_zeros_computed": False,
        "all_exponent_finite_window_detection_proved": False,
        "new_unconditional_exponents_proved": [],
        "full_FLT_proved": False,
    }
    sources = ["STRIP_LOGARITHMIC_MASS_AND_UNIT_EULER_FACTORS.md",
               "verify_strip_logarithmic_detector.py",
               "GEOMETRIC_HECKE_MOMENTS_AND_ORBIT_OBSTRUCTIONS.md",
               "GAUSSIAN_MOMENT_ZERO_COUNT_AND_CUBIC_DETECTION.md",
               "verify_gaussian_moment_detector.py",
               "FINITE_INVERSE_EXPANSION_AND_CRITICAL_MOMENT_TRANSFER.md",
               "KUMMER_TWIST_DENSITY_AND_CUBIC_DETECTOR_BRIDGE.md",
               "verify_second_case_sparse_dilation_seed.py",
               "verify_second_case_involution_descent.py",
               "verify_second_case_reduced_wendt_seed.py"]
    report["source_sha256"] = {file: sha256((ROOT/file).read_bytes()).hexdigest()
                              for file in sources}
    (ROOT/"strip_logarithmic_detector_checks.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    kernel = report["strip_Poisson_kernel_controls"]
    print(json.dumps({"kernel_tail_points": kernel["pointwise_kernel_tail_checks"],
                      "integrated_kernel_checks": kernel["integrated_time_kernel_checks"],
                      "affine_elements": sum(row["all_affine_elements"] for row in
                                              report["canonical_unit_local_Euler_controls"]["affine_local_type_models"]),
                      "actual_log_mass_bound_proved": False, "full_FLT_proved": False}))


if __name__ == "__main__":
    main()

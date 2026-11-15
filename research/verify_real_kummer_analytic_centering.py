"""Exact finite controls for real Kummer analytic centering.

The analytic theorems are proved in the companion manuscript. These tests
check their finite algebra and an entire contour model, not actual L-values.
"""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from math import prod
from pathlib import Path

from flint import fmpz_mat, fmpz_poly
from sympy import I, Rational, diff, erfc, exp, expand, pi, simplify, sqrt, symbols
from sympy import isprime, primitive_root

from verify_second_case_sparse_dilation_seed import circular_symbols


ROOT = Path(__file__).resolve().parent


def real_structure_controls():
    rows = []
    for p in (13, 17, 37, 631, 2003):
        n, g = p-1, int(primitive_root(p))
        weights = tuple(1-k for k in (2, 4, 6, 8, 10))
        deltas = [pow(g, j, p) for j in range(n)]
        checked = 0
        for w in weights:
            # Exponent of chi(delta^{-1} n_i delta) for a basis n_i.
            diagonal = [pow(delta, -w, p) for delta in deltas]
            for j in range(n):
                cj = (j+n//2) % n
                assert (cj+n//2) % n == j
                # J conjugates the scalar and exchanges delta,c*delta.
                assert (diagonal[cj]+diagonal[j]) % p == 0
                assert (cj+1) % n == ((j+1) % n+n//2) % n
                checked += 1
        # An even Artin weight is outside the theorem's real-radical scope.
        even_diagonal = [pow(delta, -2, p) for delta in deltas]
        failures = sum((even_diagonal[(j+n//2) % n]+even_diagonal[j]) % p != 0
                       for j in range(n))
        assert failures == n
        # A p-th root value fixed by inversion is trivial for odd p.
        assert [a for a in range(p) if 2*a % p == 0] == [0]
        rows.append({"p": p, "odd_Artin_weights": weights,
                     "exact_diagonal_intertwining_checks": checked,
                     "real_fixed_basis_dimension": n,
                     "even_weight_negative_control_failures": failures})
    return rows


def centered_fourier_control(p, d):
    n = p-1
    points = list(product(range(p), repeat=d))
    characters = list(product(range(1, p), repeat=d))
    N, size = n**d, p**d
    assert len(characters) == N and len(points) == size
    phi = fmpz_poly([1]*p)

    def v(x):
        return prod(n if z == 0 else -1 for z in x)

    # Independently evaluate every Fourier mean by reduction modulo Phi_p.
    for x in points:
        counts = [0]*p
        for a in characters:
            counts[sum(ai*xi for ai, xi in zip(a, x)) % p] += 1
        assert fmpz_poly(counts) % phi == fmpz_poly([v(x)])

    vec = [v(x) for x in points]
    Hscaled = [[v(tuple((xi-yi) % p for xi, yi in zip(x, y)))
                for y in points] for x in points]
    B = fmpz_mat([[N*Hscaled[i][j]-vec[i]*vec[j]
                   for j in range(size)] for i in range(size)])
    # K_c = B/N^2, a_d = size/N.
    assert B*B == size*N*B
    assert B.rank() == N-1
    assert all(B[0, j] == 0 and B[j, 0] == 0 for j in range(size))
    assert B*fmpz_mat(size, 1, vec) == fmpz_mat(size, 1)
    assert sum(z*z for z in vec) == size*N
    assert sum(int(B[j, j]) for j in range(size)) == size*N*(N-1)
    # Entire marginal subspaces are killed, not merely one sample vector.
    for omitted in range(d):
        marginal = fmpz_mat([
            [int(all(x[i] == y[i] for i in range(d) if i != omitted))
             for y in points] for x in points])
        assert B*marginal == fmpz_mat(size, size)

    # A complex coefficient vector with a very large origin coefficient.
    cr = [1000 if i == 0 else (7*i % 11)-5 for i in range(size)]
    ci = [2000 if i == 0 else (3*i % 7)-3 for i in range(size)]
    real_mean = Q(sum(c*z for c, z in zip(cr, vec)), N)
    imag_mean = Q(sum(c*z for c, z in zip(ci, vec)), N)
    exact_total = fmpz_poly([])
    for a in characters:
        hr, hi = [0]*p, [0]*p
        for x, re, im in zip(points, cr, ci):
            t = sum(ai*xi for ai, xi in zip(a, x)) % p
            hr[t] += re
            hi[t] += im
        # Sum |sum c_x chi(x)|^2. The imaginary cross term vanishes
        # after averaging because a and -a both occur in this family.
        hrr = fmpz_poly([hr[(-j) % p] for j in range(p)])
        hii = fmpz_poly([hi[(-j) % p] for j in range(p)])
        exact_total += fmpz_poly(hr)*hrr+fmpz_poly(hi)*hii
    reduced = exact_total % phi
    assert reduced.degree() <= 0
    variance = Q(int(reduced[0]), N)-real_mean**2-imag_mean**2
    quadratic = Q(sum((cr[i]*cr[j]+ci[i]*ci[j])*int(B[i, j])
                      for i in range(size) for j in range(size)), N*N)
    assert variance == quadratic >= 0
    br = B*fmpz_mat(size, 1, cr)
    bi = B*fmpz_mat(size, 1, ci)
    projected_energy = Q(sum(int(br[i, 0])**2+int(bi[i, 0])**2
                             for i in range(size)), size*N**3)
    assert projected_energy == variance
    if d == 1:
        nr, ni = Q(sum(cr[1:]), n), Q(sum(ci[1:]), n)
        assert variance == Q(p, n)*sum(
            (Q(re)-nr)**2+(Q(im)-ni)**2
            for re, im in zip(cr[1:], ci[1:]))
        # Norm-grouped coefficients of a faithful target have this form.
        invariant = fmpz_mat(size, 1, [17]+[-3]*(size-1))
        assert B*invariant == fmpz_mat(size, 1)
    upper = Q(size, N)*sum(cr[i]**2+ci[i]**2 for i in range(1, size))
    assert variance <= upper
    return {"p": p, "dimension": d, "Artin_classes": size,
            "raw_characters": N, "rank": N-1,
            "exact_Fourier_mean_reductions": size,
            "independent_cyclotomic_variance": str(variance),
            "origin_excluded_operator_upper_bound": str(upper),
            "exact_projected_discrepancy_energy": str(projected_energy),
            "all_coordinate_marginal_subspaces_annihilated": True,
            "projection_identity_and_zero_row": True}


def conductor_controls():
    supports = {"0": (None,), "A": (2, 4), "B": (6, 8),
                "0A": (None, 2, 4), "0B": (None, 6, 8),
                "AB": (2, 4, 6, 8), "0AB": (None, 2, 4, 6, 8)}
    rows = []
    for p in (13, 37, 631):
        for name, weights in supports.items():
            unit_weights = [k for k in weights if k is not None]
            local_depth = p-min(unit_weights)+1 if unit_weights else 0
            exponent = p-2+local_depth
            expected = p-2 if name == "0" else (
                2*p-7 if name in ("B", "0B") else 2*p-3)
            assert exponent == expected
            # Model the already proved independent local filtration:
            # nonzero coefficients cannot remove its first graded term.
            checks = 0
            for coefficients in product((1, 2, p-1), repeat=len(weights)):
                active = [k for k, a in zip(weights, coefficients)
                          if k is not None and a % p != 0]
                assert (p-min(active)+1 if active else 0) == local_depth
                checks += 1
            rows.append({"p": p, "support": name, "dimension": len(weights),
                         "global_conductor_exponent": exponent,
                         "nonzero_coefficient_filtration_model_checks": checks,
                         "fresh_local_class_field_conductor_computation": False})
    return rows


def entire_contour_model_controls():
    z, b, A, u, s = symbols("z b A u s")
    # For A>0 this is the Gaussian contour integral in manuscript section 4.
    primitive = erfc(-b/(2*sqrt(A)))/2
    assert simplify(primitive+primitive.subs(b, -b)-1) == 0
    assert simplify(diff(primitive, b)
                    -exp(-b*b/(4*A))/(2*sqrt(pi*A))) == 0
    models = []
    a = Rational(1, 4)
    for h in (1, 6, 18, 315):
        lam = exp(a*(s-Rational(1, 2))**2)
        assert simplify(lam-lam.subs(s, 1-s)) == 0
        integral = lam*erfc(-a*(s-Rational(1, 2))/sqrt(h+a))/2
        assert simplify(integral+integral.subs(s, 1-s)-lam) == 0
        assert simplify(exp(h*z*z)-exp(h*(-z)**2)) == 0
        models.append({"half_degree": h,
                       "entire_completed_Gaussian_model_residue_identity": True})
    # log(1+u)<=u for u>=0 reduces the tail estimate to this exact square.
    c = pi/2+A+Rational(1, 10)
    assert expand(c*c/2+u*u/2-c*u-(u-c)**2/2) == 0
    return {"models": models,
            "Gaussian_contour_primitive_derivative_checked": True,
            "tail_majorant_completed_square_checked": True,
            "actual_Hecke_value_or_numerical_contour_integration": False}


def actual_zero_class_control():
    p, ell, xi = 37, 21017, 2389
    assert isprime(ell) and (ell-1) % p == 0
    assert xi != 1 and pow(xi, p, ell) == 1
    digits = [digit for _, digit in
              circular_symbols(p, ell, xi, [-2, -4, -6, -8, -32])]
    assert digits == [0, 0, 14, 7, 3]
    # Re-evaluate the character exponent for every coefficient pair and
    # every Galois conjugate prime. No assumed nonzero Frobenius.
    checks = 0
    for a, b, t in product(range(1, p), repeat=3):
        exponent = (a*digits[0]*t+b*digits[1]*pow(t, 3, p)) % p
        assert exponent == 0
        checks += 1
    return {"p": p, "ell": ell, "xi": xi,
            "fresh_D2_D4_D6_D8_D32": digits,
            "exact_character_at_prime_checks": checks,
            "common_rational_prime_coefficient": p-1,
            "centered_rational_prime_coefficient": 0,
            "prime_norm_is_a_square": False,
            "this_prime_is_an_auxiliary_descent_certificate": False}


def main():
    cases = ((3, 1), (3, 2), (3, 3), (3, 4),
             (5, 1), (5, 2), (5, 3), (7, 2), (13, 1))
    report = {
        "real_structure_controls": real_structure_controls(),
        "complete_centered_Fourier_controls": [
            centered_fourier_control(p, d) for p, d in cases],
        "same_support_conductor_controls": conductor_controls(),
        "entire_contour_model_controls": entire_contour_model_controls(),
        "actual_zero_Artin_class_prime": actual_zero_class_control(),
        "root_number_partial_theorem_source": {
            "author": "Jacques Queyrut",
            "title": "Sur l'equation fonctionnelle des series L d'Artin pour des caracteres reels",
            "year": 1974, "journal": "Memoires de la SMF", "volume": 37,
            "url": "https://www.numdam.org/item/10.24033/msmf.140.pdf",
            "checked_printed_pages": [133, 135],
            "quadratic_extension_trivial_restriction_hypothesis_proved_in_manuscript": True,
            "partial_root_number_theorem_used_as_standard_input": True,
            "root_number_reciprocity_reproved_or_numerically_computed": False},
        "recent_large_sieve_scope_rechecked": {
            "url": "https://arxiv.org/abs/2610.04045",
            "checked_on": "2026-11-15", "latest_listed_version": "v1",
            "submission_date": "2026-10-02",
            "full_text_url": "https://arxiv.org/html/2610.04045v1",
            "actual_varying_p_unit_twist_energy_bound_supplied": False},
        "analytic_results_proved_in_companion_manuscript": {
            "real_Kummer_root_number_one_with_checked_standard_partial_theorem": True,
            "same_conductor_centering_commutes_with_completed_FE": True,
            "full_conductor_scale_smoothed_ideal_energy_reduction": True,
            "positive_log_mass_reduction_for_original_L_functions": True},
        "actual_continued_Hecke_values_or_zeros_computed": False,
        "fixed_polynomial_length_truncation_substituted_for_actual_L": False,
        "uniform_mean_or_nonzero_Artin_energy_bound_proved": False,
        "uniform_target_plus_dense_positive_log_mass_bound_proved": False,
        "all_exponent_finite_window_detection_proved": False,
        "new_continuous_exponent_range": False,
        "full_FLT_proved": False}
    sources = ["REAL_KUMMER_ROOT_NUMBERS_AND_ANALYTIC_CENTERING.md",
               "verify_real_kummer_analytic_centering.py",
               "DENSE_UNIT_TRACE_GRAM_AND_COMMON_FROBENIUS.md",
               "dense_unit_trace_gram_checks.json",
               "UNIT_BLOCK_DETECTION_AND_SUPPRESSED_AXES.md",
               "unit_block_detector_checks.json",
               "KUMMER_TWIST_DENSITY_AND_CUBIC_DETECTOR_BRIDGE.md",
               "PRIMITIVE_IDEAL_FACTORIZATION_AND_UNIT_TWIST_SIEVE.md",
               "STRIP_LOGARITHMIC_MASS_AND_UNIT_EULER_FACTORS.md",
               "verify_second_case_sparse_dilation_seed.py",
               "verify_second_case_involution_descent.py"]
    report["source_sha256"] = {
        name: sha256((ROOT/name).read_bytes()).hexdigest() for name in sources}
    (ROOT/"real_kummer_analytic_centering_checks.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({
        "centered_Fourier_cases": len(cases),
        "exact_Fourier_class_reductions": sum(
            row["exact_Fourier_mean_reductions"] for row in
            report["complete_centered_Fourier_controls"]),
        "real_structure_generator_checks": sum(
            row["exact_diagonal_intertwining_checks"] for row in
            report["real_structure_controls"]),
        "actual_zero_class_character_checks":
            report["actual_zero_Artin_class_prime"]["exact_character_at_prime_checks"],
        "full_FLT_proved": False}))


if __name__ == "__main__":
    main()

"""Ordinary ideal count profiles and exact positive-kernel controls.

Finite profiles do not establish a global square-root counting estimate.
No actual continued Hecke value is computed.
"""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import gcd
from pathlib import Path

from flint import arb, ctx, fmpz_poly
from sympy import Rational, divisors, expand_func, gamma, primerange, primitive_root
from sympy import prod, simplify
from sympy import I, integrate, oo, symbols

from verify_second_case_sparse_dilation_seed import circular_symbols


ROOT = Path(__file__).resolve().parent


def actual_A_ideal_counts():
    p, bound, n = 37, 100000, 36
    ds = [int(f) for f in divisors(n)]
    orders = {a: next(f for f in ds if pow(a, f, p) == 1)
              for a in range(1, p)}
    prime_ideals, samples, nonsplit = [], [], []
    for ell in primerange(2, bound+1):
        ell = int(ell)
        if ell == p:
            continue
        f = orders[ell % p]
        if f > bound.bit_length() or ell**f > bound:
            continue
        norm = ell**f
        if f == 1:
            xi = pow(int(primitive_root(ell)), (ell-1)//p, ell)
            A, B = [v[1] for v in circular_symbols(p, ell, xi, [-2, -4])]
            for t in range(1, p):
                prime_ideals.append((norm, A*t % p, B*pow(t, 3, p) % p))
            if ell in (149, 223, 21017):
                samples.append({"ell": ell, "xi": xi, "D2": A, "D4": B})
        else:
            # For these actual primes, neither coordinate is fixed by
            # ell's action. In particular there is no f=3 prime here.
            assert 1 % f != 0 and 3 % f != 0, (ell, f)
            prime_ideals.extend([(norm, 0, 0)]*(n//f))
            nonsplit.append({"ell": ell, "f": f, "prime_ideal_norm": norm,
                             "prime_ideal_multiplicity": n//f})
    prime_ideals.sort()
    assert len(prime_ideals) == 9522
    assert prime_ideals[0][0] == 149
    assert 149**3 > bound  # No triple products are omitted.
    counts = {1: Counter({(0, 0): 1})}
    for norm, x, y in prime_ideals:
        counts.setdefault(norm, Counter())[x, y] += 1
    pairs = 0
    for i, left in enumerate(prime_ideals):
        if left[0]**2 > bound:
            break
        for right in prime_ideals[i:]:
            norm = left[0]*right[0]
            if norm > bound:
                break
            counts.setdefault(norm, Counter())[
                (left[1]+right[1]) % p, (left[2]+right[2]) % p] += 1
            pairs += 1
    assert sum(sum(c.values()) for c in counts.values()) == 13447
    assert counts[21017] == Counter({(0, 0): 36})
    return counts, {"p": p, "norm_bound": bound,
                    "all_p_coprime_integral_ideals": 13447,
                    "prime_ideals": len(prime_ideals),
                    "two_prime_factor_ideals_including_squares": pairs,
                    "rational_norm_blocks": len(counts),
                    "nonsplit_primes": nonsplit,
                    "fresh_symbol_samples": samples}


def profile_at(C, p=37):
    n = p-1
    rows = [sum(value for (x, _), value in C.items() if x == i)
            for i in range(p)]
    cols = [sum(value for (_, y), value in C.items() if y == i)
            for i in range(p)]
    total = sum(C.values())
    full = Q(p*p*sum(v*v for v in C.values())
             -p*(sum(v*v for v in rows)+sum(v*v for v in cols))
             +total*total, n*n)
    mean = Q(p*p*C[0, 0]-p*(rows[0]+cols[0])+total, n*n)
    variance = full-mean*mean
    assert full >= 0 and variance >= 0
    # Independently verify Galois invariance for the generator of Delta.
    g = int(primitive_root(p))
    assert all(C[x*g % p, y*pow(g, 3, p) % p] == value
               for (x, y), value in list(C.items()) if value)
    # u2 is faithful: the actual axis partial sums all coincide.
    assert all(value == rows[1] for value in rows[1:])
    axis_mean = Q(rows[0])-Q(sum(rows[1:]), n)
    axis_square = Q(p*sum(v*v for v in rows)-total*total, n)
    assert axis_square == axis_mean*axis_mean
    return full, mean, variance, axis_mean, total


def independent_cyclotomic_profile(C, p=37):
    n, phi = p-1, fmpz_poly([1]*p)
    mean_poly, norm_poly = fmpz_poly([]), fmpz_poly([])
    # Every dense character orbit has size n, with representative (1,I).
    for I in range(1, p):
        hist = [0]*p
        for (x, y), count in C.items():
            hist[(x+I*y) % p] += count
        poly = fmpz_poly(hist)
        conjugate = fmpz_poly([hist[(-j) % p] for j in range(p)])
        mean_poly += poly
        norm_poly += poly*conjugate
    M, F = mean_poly % phi, norm_poly % phi
    assert M.degree() <= 0 and F.degree() <= 0
    return Q(int(F[0]), n), Q(int(M[0]), n)


def actual_prefix_profiles(counts):
    prefix = Counter()
    full_max, centered_max, axis_max = (Q(-1) for _ in range(3))
    max_rows, records = {}, []
    for norm in sorted(counts):
        if norm == 1:
            continue  # Remove exactly the baseline.
        prefix.update(counts[norm])
        full, mean, variance, axis, total = profile_at(prefix)
        for label, value in (("full", full), ("centered", variance),
                             ("axis", axis*axis)):
            ratio = value/norm
            if ratio > {"full": full_max, "centered": centered_max,
                        "axis": axis_max}[label]:
                max_rows[label] = {"endpoint": norm, "B_squared": str(ratio),
                                   "ordinary_count_mean_square": str(value)}
                if label == "full":
                    full_max = ratio
                elif label == "centered":
                    centered_max = ratio
                else:
                    axis_max = ratio
        records.append({"endpoint": norm, "nonbaseline_ideals": total,
                        "full_count_mean_square": str(full),
                        "common_count_mean": str(mean),
                        "centered_count_variance": str(variance),
                        "faithful_u2_axis_count": str(axis),
                        "faithful_u2_axis_variance": "0"})
    checks = []
    for cutoff in (149, 5329, 21017, 100000):
        C = Counter()
        for norm, block in counts.items():
            if 1 < norm <= cutoff:
                C.update(block)
        full, mean, variance, axis, total = profile_at(C)
        direct_full, direct_mean = independent_cyclotomic_profile(C)
        assert (direct_full, direct_mean) == (full, mean)
        checks.append({"cutoff": cutoff, "nonbaseline_ideals": total,
                       "independent_cyclotomic_second_moment": str(direct_full),
                       "independent_cyclotomic_mean": str(direct_mean),
                       "centered_variance": str(variance)})
    assert records[0]["faithful_u2_axis_count"] == "-1"
    return {"all_norm_endpoint_profiles": records,
            "finite_interval_optimal_B_squared_for_beta_half": max_rows,
            "independent_Phi_p_endpoint_controls": checks,
            "all_Y_beyond_100000_count_bound_inferred": False,
            "finite_profile_identified_as_actual_L_value": False}


def smoothing_moment_controls():
    ctx.prec = 192
    recurrence_checks = 0
    for u in (Rational(2, 5), Rational(3, 5)):
        for A in range(1, 6):
            assert simplify(expand_func(gamma(u+A)/gamma(u))
                            -prod(u+j for j in range(A))) == 0
            recurrence_checks += 1
    rows = []
    two_pi = 2*arb.pi()
    for p in (37, 631):
        h = (p-1)//2
        log_q = (2*p-3)*arb(p).log()
        for numerator in (2, 3):
            u = arb(numerator)/5
            r = u/2
            # Markov negative moment: Pr(Y_u<=p^3) <= exp(log_upper).
            log_lower_tail = (3*r*arb(p).log()-r*log_q/2
                              +h*(r*two_pi.log()+r*r
                                  +(u-r).gamma().log()-u.gamma().log()))
            assert log_lower_tail < 0
            if numerator == 3:
                claimed = arb("1.503e-5") if p == 37 else arb("8.007e-344")
                assert log_lower_tail.exp() < claimed
            # The second positive moment has two independent expressions.
            direct_second_log = (log_q-2*h*two_pi.log()+4*h
                                 +h*((u+2).gamma().log()-u.gamma().log()))
            recurrent_second_log = (log_q-2*h*two_pi.log()+4*h
                                    +h*(u*(u+1)).log())
            assert direct_second_log.overlaps(recurrent_second_log)
            rows.append({"p": p, "half_degree": h, "u": str(Q(numerator, 5)),
                         "q_exponent": 2*p-3, "polynomial_cutoff": "p^3",
                         "log_upper_bound_for_one_minus_V_at_cutoff":
                             str(log_lower_tail),
                         "upper_bound_for_one_minus_V_at_cutoff":
                             str(log_lower_tail.exp()),
                         "second_moment_log_interval": str(direct_second_log)})
    return {"Arb_precision_bits": 192,
            "independent_exact_Gamma_recurrence_checks": recurrence_checks,
            "negative_moment_polynomial_cutoff_controls": rows,
            "actual_Hecke_tail_sum_computed": False,
            "complex_height_kernel_assumed_positive": False}


def abel_bound_controls():
    # A one-jump ideal-count model checks the lower endpoint convention.
    # For Re s>0: s*integral_Q^infty X^(-s-1) dX = Q^(-s).
    rows = []
    x = symbols("x", positive=True)
    s = Rational(3, 5)+I/7
    for Q0 in (14, 38, 632):
        integral = integrate(x**(-s-1), (x, Q0, oo), conds="none")
        assert simplify(expand_func(s*integral-Q0**(-s))) == 0
        for beta in (Q(0), Q(1, 2), Q(11, 20)):
            sigma = Q(3, 5)
            assert beta < sigma
            # A single vector jump of norm Q0^beta attains the assumed
            # envelope at Q0, with no missing endpoint boundary term.
            ratio = sigma/(sigma-beta)
            assert ratio >= 1
            rows.append({"minimal_norm": Q0, "beta": str(beta),
                         "sigma": str(sigma), "Abel_envelope_factor": str(ratio)})
    assert Q(1, 2) < Q(3, 5)
    assert 1/(Q(3, 5)-Q(1, 2)) == 10
    return {"one_jump_endpoint_models": rows,
            "height_exponent_in_log_mass_from_hypothesis": "log(T+3)",
            "global_counting_hypothesis_verified": False}


def dual_phase_controls():
    rows = []
    for p in (13, 37, 631, 2003, 89209):
        n, h = p-1, (p-1)//2
        assert n-3-2*h == -3
        generic_exponent = Q(n-1, n+1)
        assert generic_exponent == Q(p-2, p) > Q(3, 5)
        rows.append({"p": p, "degree": n, "Gamma_R_zero_shifts": h,
                     "Gamma_R_one_shifts": h, "dual_phase_parameter": -3,
                     "generic_count_exponent": str(generic_exponent),
                     "dense_conductor_prefactor_p_exponent": str(Q(2*p-3, p)),
                     "generic_estimate_implies_beta_below_three_fifths": False})
    return rows


def main():
    counts, arithmetic = actual_A_ideal_counts()
    report = {
        "fresh_actual_ideal_enumeration": arithmetic,
        "actual_ordinary_prefix_profiles": actual_prefix_profiles(counts),
        "positive_kernel_and_moment_controls": smoothing_moment_controls(),
        "ordinary_count_to_analytic_function_controls": abel_bound_controls(),
        "ordinary_dual_phase_and_generic_exponent_controls": dual_phase_controls(),
        "summation_formula_primary_source": {
            "authors": ["John B. Friedlander", "Henryk Iwaniec"],
            "title": "Summation Formulae for Coefficients of L-functions",
            "journal": "Canadian Journal of Mathematics", "year": 2005,
            "volume": 57, "issue": 3, "pages": "494-505",
            "url": "https://doi.org/10.4153/CJM-2005-021-5",
            "checked": "Pages 494-497, hypotheses, Proposition 1.1, Theorem 1.2",
            "coefficient_bound_and_Gamma_shape_hypotheses_checked_in_manuscript": True,
            "starting_range": "X >= sqrt(q)",
            "normalization_checked_against_original_page_499": {
                "leading_constant": "q^(1/(2n))/(pi*sqrt(n))",
                "remainder_conductor_factor": "q^(1/n)",
                "original_printed_page_496_leading_constant_typo_corrected": True},
            "varying_degree_implied_constants_controlled_here": False,
            "global_square_root_projected_count_estimate_supplied": False},
        "proved_in_companion_manuscript": {
            "ordinary_projected_count_hypothesis_implies_all_height_actual_L_bound": True,
            "no_family_size_or_conductor_loss_in_Abel_transfer": True,
            "real_axis_smoothing_is_a_positive_probability_tail": True,
            "explicit_positive_and_negative_moment_tail_bounds": True,
            "finite_real_axis_count_range_plus_explicit_remainder_interface": True},
        "uniform_actual_square_root_ideal_count_bound_proved": False,
        "uniform_target_plus_dense_positive_log_mass_bound_proved": False,
        "actual_continued_Hecke_values_or_zeros_computed": False,
        "new_continuous_exponent_range": False,
        "full_FLT_proved": False}
    sources = ["PROJECTED_IDEAL_COUNTS_AND_POSITIVE_SMOOTHING.md",
               "verify_projected_ideal_counts.py",
               "REAL_KUMMER_ROOT_NUMBERS_AND_ANALYTIC_CENTERING.md",
               "real_kummer_analytic_centering_checks.json",
               "DENSE_UNIT_TRACE_GRAM_AND_COMMON_FROBENIUS.md",
               "dense_unit_trace_gram_checks.json",
               "GEOMETRIC_HECKE_MOMENTS_AND_ORBIT_OBSTRUCTIONS.md",
               "STRIP_LOGARITHMIC_MASS_AND_UNIT_EULER_FACTORS.md",
               "FINITE_INVERSE_EXPANSION_AND_CRITICAL_MOMENT_TRANSFER.md",
               "UNIT_BLOCK_DETECTION_AND_SUPPRESSED_AXES.md",
               "verify_second_case_sparse_dilation_seed.py",
               "verify_second_case_involution_descent.py"]
    report["source_sha256"] = {
        name: sha256((ROOT/name).read_bytes()).hexdigest() for name in sources}
    (ROOT/"projected_ideal_counts_checks.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({
        "actual_p_coprime_ideals": arithmetic["all_p_coprime_integral_ideals"],
        "exact_ordinary_count_endpoints":
            len(report["actual_ordinary_prefix_profiles"]["all_norm_endpoint_profiles"]),
        "finite_beta_half_B_squared":
            report["actual_ordinary_prefix_profiles"][
                "finite_interval_optimal_B_squared_for_beta_half"],
        "global_counting_hypothesis_proved": False,
        "full_FLT_proved": False}))


if __name__ == "__main__":
    main()

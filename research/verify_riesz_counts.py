"""Riesz transfer, explicit full tails, endpoint resonance and actual ideals.

Actual target Hecke values are not computed. The CM resonance datum has
poles and is explicitly separate from the nontrivial detection factors.
"""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import ceil, comb, factorial, log
from pathlib import Path

from flint import acb, arb, ctx, fmpz_poly
from sympy import Poly, Rational, symbols

from verify_critical_moment_transfer import explicit_R
from verify_projected_ideal_counts import (
    actual_A_ideal_counts, independent_cyclotomic_profile, profile_at)


ROOT = Path(__file__).resolve().parent


def gauss_add(a, b):
    return a[0]+b[0], a[1]+b[1]


def gauss_mul(a, b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def gauss_inv(a):
    norm = a[0]*a[0]+a[1]*a[1]
    return a[0]/norm, -a[1]/norm


def exact_beta_transfer():
    rows = []
    for k in (1, 2, 13, 37, 73):
        for t in (Q(0), Q(1, 7), Q(5, 2)):
            s = Q(3, 5), t
            integral, denominator = (Q(0), Q(0)), (Q(1), Q(0))
            for j in range(k+1):
                shifted = s[0]+j, s[1]
                term = gauss_mul((Q((-1)**j*comb(k, j)), Q(0)),
                                 gauss_inv(shifted))
                integral = gauss_add(integral, term)
                denominator = gauss_mul(denominator, shifted)
            expected = gauss_mul((Q(factorial(k)), Q(0)),
                                 gauss_inv(denominator))
            assert integral == expected
            multiplier = gauss_mul(denominator,
                                   (Q(1, factorial(k)), Q(0)))
            assert gauss_mul(multiplier, integral) == (1, 0)
            rows.append({"k": k, "sigma": "3/5", "t": str(t),
                         "exact_Beta_inverse_identity": True})
    # Interior maximum of a one-norm Riesz model.
    Y = symbols("Y", positive=True)
    for k in (1, 2, 37):
        M = 149
        f = (1-Rational(M)/Y)**(2*k)/Y
        assert f.diff(Y).subs(Y, (2*k+1)*M) == 0
    return rows


def analytic_constants_and_bounds():
    ctx.prec = 192
    a = arb(1)/4
    C0 = (2*arb.pi())**(-arb(3)/2)*a.gamma()/(1-a).gamma()
    rows, checks = [], 0
    for p in (13, 37, 631):
        h, k = (p-1)//2, p
        assert k == 2*h+1
        C = 2*arb(factorial(k))*C0**h
        Znear = (2*explicit_R(p)).exp()/(1-arb(p)**(-arb(5)/4))
        Ztrivial = arb(5)**(p-1)
        Z = Znear if Znear < Ztrivial else Ztrivial
        assert C0 < 1 and Z <= Ztrivial
        for label, q_exp in (("target", p-2), ("A", 2*p-3),
                             ("B", 2*p-7)):
            logq = q_exp*arb(p).log()
            logH = logq+arb(4)/3*(2*C*Z).log()
            q_integer = p**q_exp
            H_integer = q_integer*(4*factorial(p)*5**(p-1))**2
            logH_integer = arb(H_integer).log()
            assert logH_integer > logH
            assert logH > arb(64).log()
            # At H=q(2CZ)^(4/3), the kernel contribution is exactly 1/2.
            first_log = C.log()+Z.log()+arb(3)/4*(logq-logH)
            assert first_log.exp().overlaps(arb(1)/2)
            base_bound = (1+logH/arb(p).log())*(-logH/2).exp()
            assert base_bound < arb(1)/2
            rows.append({"p": p, "support": label, "smoothing_order": k,
                         "q_exponent": q_exp, "log_C_h_interval": str(C.log()),
                         "log_Z_p_interval": str(Z.log()),
                         "log_finite_cutoff_H_interval": str(logH),
                         "explicit_integer_cutoff_log_interval": str(logH_integer),
                         "explicit_integer_cutoff_bits": H_integer.bit_length(),
                         "integer_cutoff_binary_sha256": sha256(
                             H_integer.to_bytes((H_integer.bit_length()+7)//8,
                                                "big")).hexdigest(),
                         "baseline_at_H_over_sqrt_H_upper": str(base_bound),
                         "tail_normalized_square_root_constant_at_most_one": True})
        if p <= 37:
            for tau in (Q(0), Q(1, 8), Q(1), Q(4), Q(16), Q(128)):
                t = arb(tau.numerator)/tau.denominator
                s = acb(-a, t)
                beta = s.gamma()*factorial(k)/(s+k+1).gamma()
                gamma_ratio = (2*arb.pi())**(-arb(3)/2)*abs(
                    (1-s).gamma()/s.gamma())
                lhs = abs(beta)*gamma_ratio**h
                rhs = arb(factorial(k))*C0**h/(a*a+t*t)
                assert lhs <= rhs
                checks += 1
    # Uniform multiplier bound, retaining all smoothing-order dependence.
    for k in (1, 13, 37, 631):
        for t in (arb(0), arb(1)/7, arb(2), arb(20)):
            sigma = arb(3)/5
            s, multiplier = acb(sigma, t), acb(sigma, t)
            for j in range(1, k+1):
                multiplier *= 1+s/j
            bound = sigma.exp()*arb(k)**sigma*abs(s)*(arb.pi()*abs(t)/2).exp()
            assert abs(multiplier) <= bound
            checks += 1
    return {"Arb_precision_bits": 192,
            "explicit_finite_range_tail_controls": rows,
            "pointwise_Gamma_and_multiplier_inequalities_checked": checks,
            "small_p_dependence_of_actual_finite_extrema_established": False}


def interval_horner(coefficients, lo, hi):
    out = (Q(0), Q(0))
    for c in reversed(coefficients):
        products = (out[0]*lo, out[0]*hi, out[1]*lo, out[1]*hi)
        out = min(products)+c, max(products)+c
    return out


def bilinear(C, D, p=37):
    n = p-1
    rowsC, rowsD, colsC, colsD = [0]*p, [0]*p, [0]*p, [0]*p
    for (x, y), v in C.items():
        rowsC[x] += v
        colsC[y] += v
    for (x, y), v in D.items():
        rowsD[x] += v
        colsD[y] += v
    return Q(p*p*sum(v*D[x] for x, v in C.items())
             -p*(sum(a*b for a, b in zip(rowsC, rowsD))
                  +sum(a*b for a, b in zip(colsC, colsD)))
             +sum(C.values())*sum(D.values()), n*n)


def finite_order_one_extremum(counts):
    """Certify ALL points in [38,100000], not merely norm endpoints."""
    t = symbols("t")
    events = sorted({38, 100000}|{m for m in counts if 1 < m <= 100000})
    U0, U1 = Counter(), Counter()
    candidates, internal = [], []
    for lower, upper in zip(events, events[1:]):
        if lower in counts:
            for x, c in counts[lower].items():
                U0[x] += c
                U1[x] += lower*c
        H00, H01, H11 = bilinear(U0, U0), bilinear(U0, U1), bilinear(U1, U1)
        coeff = (Q(0), H00, -2*H01, H11)
        left, right = Q(1, upper), Q(1, lower)
        for q in (left, right):
            value = interval_horner(coeff, q, q)[0]
            candidates.append((value, value,
                               {"kind": "endpoint", "Y": str(1/q)}))
        deriv = Poly(sum(Rational((j*coeff[j]).numerator,
                                  (j*coeff[j]).denominator)*t**(j-1)
                         for j in range(1, 4)), t)
        if deriv.is_zero:
            continue
        roots = deriv.intervals(
            eps=Rational(1, 10**35),
            inf=Rational(left.numerator, left.denominator),
            sup=Rational(right.numerator, right.denominator))
        for (root_lo, root_hi), multiplicity in roots:
            lo, hi = Q(root_lo), Q(root_hi)
            if hi <= left or lo >= right:
                continue
            assert left <= lo <= hi <= right
            flo, fhi = interval_horner(coeff, lo, hi)
            info = {"kind": "interior_critical_point",
                    "norm_interval": [lower, upper],
                    "t_isolating_interval": [str(lo), str(hi)],
                    "multiplicity": multiplicity}
            candidates.append((flo, fhi, info))
            internal.append(info)
    global_lo = max(c[0] for c in candidates)
    global_hi = max(c[1] for c in candidates)
    winners = [info for lo, hi, info in candidates if hi >= global_lo]
    assert global_lo >= 0 and global_hi-global_lo < Q(1, 10**15)
    return {"p": 37, "smoothing_order": 1, "real_Y_range": [38, 100000],
            "all_norm_intervals": len(events)-1,
            "isolated_internal_critical_points": len(internal),
            "finite_B_squared_exact_enclosure": [str(global_lo), str(global_hi)],
            "maximizer_candidates": winners,
            "this_is_the_global_H_S_range": False}


def actual_riesz_samples(counts):
    rows = []
    for k, Y in ((1, 223), (2, 22201), (37, 223),
                 (37, 50653), (37, 100000)):
        C = Counter()
        for norm, block in counts.items():
            if 1 < norm < Y:
                w = (Y-norm)**k
                for x, value in block.items():
                    C[x] += w*value
        F, M, V, axis, total = profile_at(C)
        F /= Y**(2*k)
        M /= Y**k
        V /= Y**(2*k)
        assert F == M*M+V
        if Y == 223 or (k == 37 and Y == 100000):
            directF, directM = independent_cyclotomic_profile(C)
            assert directF/Y**(2*k) == F and directM/Y**k == M
        if Y == 223:
            assert F == Q(419, 12)*Q(Y-149, Y)**(2*k)
            assert M == Q(1, 36)*Q(Y-149, Y)**k
        rows.append({"smoothing_order": k, "Y": Y,
                     "full_Riesz_count_mean_square": str(F),
                     "common_Riesz_count_mean": str(M),
                     "centered_Riesz_count_variance": str(V),
                     "faithful_u2_axis_variance": "0",
                     "actual_Hecke_L_value_inferred": False})
    return rows


def cm_endpoint_controls():
    """Actual coefficients of zeta_Q(i)^6, not detection-family data."""
    h, degree, D, limit = 6, 12, 4**6, 100000
    spf = list(range(limit+1))
    for p in range(2, int(limit**0.5)+1):
        if spf[p] == p:
            for j in range(p*p, limit+1, p):
                if spf[j] == j:
                    spf[j] = p
    base, powered = [0]*(limit+1), [0]*(limit+1)
    base[1] = powered[1] = 1
    for m in range(2, limit+1):
        p, rest, exponent = spf[m], m, 0
        while rest % p == 0:
            rest //= p
            exponent += 1
        if p == 2:
            local1, localh = 1, comb(h+exponent-1, exponent)
        elif p % 4 == 1:
            local1 = exponent+1
            localh = comb(2*h+exponent-1, exponent)
        elif exponent % 2:
            local1 = localh = 0
        else:
            local1 = 1
            localh = comb(h+exponent//2-1, exponent//2)
        base[m] = base[rest]*local1
        powered[m] = powered[rest]*localh
        assert powered[m] >= base[m] >= 0
    rows = []
    ctx.prec = 160
    for N in (10000, 100000):
        j = ceil(degree*(2*N*N/D)**(1/degree)-3/8)
        while D*(8*j+3)**degree < 2*N*N*(8*degree)**degree:
            j += 1
        while D*(8*(j-1)+3)**degree >= 2*N*N*(8*degree)**degree:
            j -= 1
        X = Q(D*(8*j+3)**degree, N*(8*degree)**degree)
        H = degree*N//(3*(8*j+3))
        assert X >= 2*N and 1 <= H < N//2
        tail, min_cos = arb(0), arb(1)
        for m in range(N-H+1, N+1):
            ratio_root = (arb(Q(m, N).numerator)/Q(m, N).denominator).log()
            ratio_root = (ratio_root/degree).exp()
            phase = 2*arb.pi()*(arb(j)+arb(3)/8)*ratio_root-3*arb.pi()/4
            c = phase.cos()
            assert c > arb(1)/2
            if c < min_cos:
                min_cos = c
            weight = (-arb(degree+1)/(2*degree)*arb(m).log()).exp()
            tail += powered[m]*weight*c
        ideal_mass = sum(base[N-H+1:N+1])
        assert ideal_mass >= Q(H, 2)
        lower = arb(H)/4*(-arb(degree+1)/(2*degree)*arb(N).log()).exp()
        assert tail > lower > 0
        rows.append({"N": N, "exact_resonant_X": str(X), "H": H,
                     "Gaussian_ideal_mass_in_terminal_block": ideal_mass,
                     "terminal_cosine_lower_interval": str(min_cos),
                     "actual_CM_power_dual_block_interval": str(tail),
                     "verified_elementary_lower_interval": str(lower),
                     "endpoint_at_least_one_large": True})
    return {"degree": degree, "CM_zeta_power": h, "conductor": D,
            "Gamma_C_power": h, "root_number": 1,
            "dual_phase": "-3*pi/4", "pole_order_at_one": h,
            "actual_coefficients_checked": limit,
            "endpoint_blocks": rows,
            "is_a_nontrivial_detection_family_counterexample": False}


def main():
    ctx.prec = 192
    beta = exact_beta_transfer()
    constants = analytic_constants_and_bounds()
    counts, arithmetic = actual_A_ideal_counts()
    report = {
        "exact_Beta_Mellin_controls": beta,
        "explicit_Gamma_kernel_and_tail_controls": constants,
        "actual_p37_ideal_enumeration": arithmetic,
        "actual_finite_order_one_continuous_extremum":
            finite_order_one_extremum(counts),
        "actual_higher_Riesz_ideal_samples": actual_riesz_samples(counts),
        "same_Gamma_and_root_number_CM_endpoint_controls": cm_endpoint_controls(),
        "source_audit_corrections": {
            "original_FI_checked_printed_pages": [496, 499],
            "correct_leading_constant": "q^(1/(2n))/(pi*sqrt(n))",
            "correct_remainder_conductor_factor": "q^(1/n)",
            "previous_count_transfer_and_probability_lemmas_affected": False},
        "recent_sharp_dual_counterexample_source": {
            "author": "Khai-Hoan Nguyen-Dang",
            "title": "Counterexamples of Friedlander--Iwaniec dual sums conjecture",
            "url": "https://arxiv.org/abs/2607.16695",
            "read_version": "v1", "date": "2026-07-18",
            "checked_sections": ["Theorem 1.2", "Corollary 1.3", "Remark 1.5", "Section 2"],
            "counterexamples_disprove_actual_detection_family_bound": False},
        "proved_in_companion_manuscript": {
            "full_Riesz_dual_identity_and_explicit_tail": True,
            "global_square_root_Riesz_constant_exists_unconditionally": True,
            "global_constant_reduced_to_explicit_finite_algebraic_extremum": True,
            "all_height_transfer_with_log_k_plus_linear_T_loss": True,
            "balanced_Gamma_root_plus_one_sharp_endpoint_resonance": True},
        "actual_global_finite_H_extremum_computed": False,
        "required_small_p_dependence_of_log_B_proved": False,
        "uniform_target_plus_dense_positive_log_mass_bound_proved": False,
        "actual_detection_Hecke_values_or_zeros_computed": False,
        "new_continuous_exponent_range": False,
        "full_FLT_proved": False}
    sources = ["RIESZ_COUNTS_AND_SHARP_DUAL_OBSTRUCTIONS.md",
               "verify_riesz_counts.py",
               "PROJECTED_IDEAL_COUNTS_AND_POSITIVE_SMOOTHING.md",
               "projected_ideal_counts_checks.json", "verify_projected_ideal_counts.py",
               "REAL_KUMMER_ROOT_NUMBERS_AND_ANALYTIC_CENTERING.md",
               "real_kummer_analytic_centering_checks.json",
               "STRIP_LOGARITHMIC_MASS_AND_UNIT_EULER_FACTORS.md",
               "FINITE_INVERSE_EXPANSION_AND_CRITICAL_MOMENT_TRANSFER.md",
               "verify_critical_moment_transfer.py",
               "UNIT_BLOCK_DETECTION_AND_SUPPRESSED_AXES.md",
               "sources/friedlander_iwaniec_2005.pdf",
               "sources/nguyen_dang_2607_16695v1.pdf"]
    report["source_sha256"] = {
        name: sha256((ROOT/name).read_bytes()).hexdigest() for name in sources}
    (ROOT/"riesz_counts_checks.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    finite = report["actual_finite_order_one_continuous_extremum"]
    print(json.dumps({"exact_Beta_controls": len(beta),
                      "actual_continuous_intervals": finite["all_norm_intervals"],
                      "actual_internal_critical_points":
                          finite["isolated_internal_critical_points"],
                      "finite_B1_squared_approx_enclosure":
                          [float(Q(x)) for x in finite["finite_B_squared_exact_enclosure"]],
                      "actual_CM_endpoint_blocks": 2,
                      "required_small_p_dependence_proved": False,
                      "full_FLT_proved": False}))


if __name__ == "__main__":
    main()

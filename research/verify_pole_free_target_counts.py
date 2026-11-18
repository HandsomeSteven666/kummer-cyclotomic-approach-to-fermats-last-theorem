"""Residue-free target count energy, effective tail and actual finite coefficients.

No small global target energy estimate or full FLT is asserted.
"""
from hashlib import sha256
from math import comb
from pathlib import Path
import json

from flint import arb, acb, ctx, fmpz_poly
from verify_critical_moment_transfer import explicit_R, parameters
from verify_unramified_target_fields import actual_target_coefficients

ROOT = Path(__file__).resolve().parent


def finite(value):
    assert value.is_finite(), str(value)
    return value


def effective_tail_constants(p):
    ctx.prec = 256
    sigma = arb(3)/5
    delta = 1/(2*arb(p).log())
    m, _ = parameters(p)
    assert 0 < delta < arb(1)/5 and delta <= arb(1)/m
    h = (p-1)//2
    d = h*(1+2*delta)+1
    gap = p-d-1
    assert gap > 0
    Rdelta = explicit_R(p)+4*arb(p-1)/(p-2)*(1/(m*delta)).log()
    Z = 2*Rdelta-(1-arb(p)**(-1-delta)).log()
    logA = (1+delta).zeta().log()+Z
    logG = arb(p+1).lgamma()+(1-delta).lgamma()-(p+1-delta).lgamma()
    J0 = p*(1+delta)/delta*logG.exp()*(p+3)**d
    J1 = ((1+(1+delta)/p)*arb(p+1).gamma()*(1+arb(3)/p)**d
          *arb(p)**(d-p+1)/gap)
    logC = (logA+(arb(1)/2+delta)*(p-2)*arb(p).log()
            +3*h-arb.pi().log()+(J0+J1).log())
    B = (2*sigma).gamma()*arb(2*p+1).gamma()/(2*p+1+2*sigma).gamma()
    exponent = 2*(sigma+delta)
    logH = (2*logC-exponent.log()-B.log())/exponent
    # Integer power-of-two cutoff: interval ceiling must be unique.
    rounded = (logH/arb(2).log()).ceil().unique_fmpz()
    assert rounded is not None
    K = max(1, int(rounded))
    assert exponent*K*arb(2).log() >= 2*logC-exponent.log()-B.log()
    gamma_controls = []
    for t in (0, 1, p, p*p):
        s = acb(-delta, t)
        real_ratio = abs(acb(arb.pi())**(s-arb(1)/2)*
                         ((1-s)/2).gamma()/(s/2).gamma())
        complex_ratio = abs(acb(2*arb.pi())**(2*s-1)*
                            (1-s).gamma()/s.gamma())
        finite(real_ratio)
        finite(complex_ratio)
        assert real_ratio < 3+t
        assert complex_ratio < arb(3).exp()*(3+arb(t))**(1+2*delta)
        gamma_controls.append({"t": t, "actual_real_Gamma_ratio": str(real_ratio),
                               "actual_complex_Gamma_ratio": str(complex_ratio),
                               "claimed_uniform_majorants_verified": True})
    return {
        "p": p, "delta": str(delta), "left_line_growth_exponent": str(d),
        "absolute_integral_convergence_gap": str(gap),
        "log_uniform_count_defect_tail_constant": str(logC),
        "log_minimum_tail_one_cutoff": str(logH),
        "rigorous_tail_one_cutoff_power_of_two": int(K),
        "log_H_over_p_log_p": str(logH/(p*arb(p).log())),
        "normalized_tail_at_100000_log_upper":
            str(2*logC-exponent.log()-B.log()-exponent*arb(100000).log()),
        "independent_archimedean_ratio_controls": gamma_controls,
        "actual_target_existence_assumed_for_field_interpretation": True,
        "global_energy_smallness_inferred": False,
    }


def derivative_kernel_checks():
    ctx.prec = 256
    checks = []
    for k in (1, 2, 13, 37):
        # K_k(x) = (1-x)^(k-1)((k+1)x-1).
        c = [-(j+1)*(-1)**j*comb(k, j) for j in range(k+1)]
        poly = fmpz_poly(c)
        for s in (acb(arb(3)/5), acb(arb(3)/5, 2), acb(arb(7)/5, 1)):
            # x=exp(-v) avoids an oscillatory branch endpoint at x=0.
            # The omitted v>=512 tail has a uniform coefficient-sum majorant.
            value = acb.integral(
                lambda z, analytic: (-s*z).exp()*poly((-z).exp()),
                0, 512, rel_tol=1e-55, abs_tol=1e-60)
            tail = sum(abs(x) for x in c)*(-512*s.real).exp()/s.real
            value += acb(arb(0, tail), arb(0, tail))
            beta = s.gamma()*acb(k+1).gamma()/(s+k+1).gamma()
            finite(value)
            assert value.overlaps((s-1)*beta)
            checks.append({"k": k, "s": str(s),
                           "independent_kernel_Mellin_integral": str(value),
                           "multiplier_identity_verified": True})
    # Exact nonnegative density model: smoothing leaves its exponent a.
    model = []
    for p in (13, 37, 631):
        a = 1-arb(1)/p
        k = p
        coefficient = (a-1)*arb(k)*(
            (a+1).gamma()*arb(k).gamma()/(a+k+1).gamma())
        assert coefficient < 0 and a > arb(3)/5
        model.append({"p": p, "density_error_exponent": str(a),
                      "smoothed_defect_leading_coefficient": str(coefficient),
                      "not_an_actual_number_field_count": True})
    return checks, model


def actual_field_coefficients(H):
    free, evidence = actual_target_coefficients(H)
    full = free[:]
    for n in range(37, H+1, 37):
        full[n] += full[n//37]
    b = [0]*(H+1)
    for n in range(1, H+1):
        if full[n]:
            for m in range(n, H+1, n):
                b[m] += full[n]
    assert all(x >= 0 for x in b)
    return b, evidence


def finite_defect_energy(b, k=37):
    """Exactly integrate each polynomial cell, with rigorous Arb power endpoints."""
    ctx.prec = 384
    H = len(b)-1
    u = arb(6)/5
    B = u.gamma()*arb(2*k+1).gamma()/(2*k+1+u).gamma()
    moments = [0]*(k+1)
    choose = [-(j+1)*(-1)**j*comb(k, j) for j in range(k+1)]
    total = arb(0)
    points, cells = [], []
    independent_cells = {1, 37, 149, 599, 1000, 5329, 10000, 32783, 99999}
    for n in range(1, H):
        if b[n]:
            power = b[n]
            for j in range(k+1):
                moments[j] += power
                power *= n
        c = [choose[j]*moments[j] for j in range(k+1)]
        square = fmpz_poly(c)**2
        r = arb(n)/(n+1)
        rp = r**u
        ip = arb(n)**(-u)
        step = arb(1)/n
        cell = arb(0)
        for j, coefficient in enumerate(square.coeffs()):
            cell += arb(coefficient)*ip*(1-rp)/(u+j)
            rp *= r
            ip *= step
        finite(cell)
        assert cell >= 0, (n, str(cell))
        total += cell
        if n in independent_cells:
            poly = fmpz_poly(c)
            # Reversed variable z=1/Y; the interval has no counting jump inside.
            direct = acb.integral(
                lambda z, analytic: poly(z)**2*z**(u-1),
                acb(arb(1)/(n+1)), acb(arb(1)/n),
                rel_tol=1e-55, abs_tol=1e-65).real
            finite(direct)
            assert cell.overlaps(direct), (n, str(cell), str(direct))
            # Independent direct count at a midpoint, no power-sum evaluation.
            Y = arb(n)+arb(1)/2
            count_value = sum((b[m]*(1-arb(m)/Y)**(k-1)*(
                (k+1)*arb(m)/Y-1) for m in range(1, n+1) if b[m]), arb(0))
            assert count_value.overlaps(poly(1/Y))
            cells.append({"interval_left": n, "energy_interval": str(cell),
                          "independent_quadrature_agrees": True,
                          "direct_actual_count_derivative_agrees": True})
        upper = n+1
        if upper in (100, 1000, 10000, H):
            points.append({"H": upper, "actual_unscaled_finite_defect_energy": str(total),
                           "actual_normalized_finite_defect_energy": str(total/B),
                           "full_infinite_energy_inferred": False})
        if upper % 10000 == 0:
            print(json.dumps({"integrated_through": upper,
                              "actual_normalized_finite_defect_energy": (total/B).str(20)}),
                  flush=True)
    finite(total)
    return points, cells


def main():
    checks, models = derivative_kernel_checks()
    constants = [effective_tail_constants(p) for p in (13, 37, 631, 89209)]
    coefficients, actual = actual_field_coefficients(100000)
    points, cells = finite_defect_energy(coefficients)
    sources = [
        "POLE_FREE_TARGET_COUNTS_AND_EFFECTIVE_TAIL.md",
        "verify_pole_free_target_counts.py",
        "UNRAMIFIED_TARGET_FIELDS_AND_POLE_CONTROL.md",
        "verify_unramified_target_fields.py",
        "unramified_target_field_checks.json",
        "FINITE_INVERSE_EXPANSION_AND_CRITICAL_MOMENT_TRANSFER.md",
        "verify_critical_moment_transfer.py",
        "LINEAR_REGULAR_UNIT_BLOCKS_AND_TARGET_MASS.md",
    ]
    external = ["pelizzari_2610_32012v1.pdf", "fehnker_2604_19681v1.pdf"]
    report = {
        "kernel_Mellin_checks": checks, "absolute_count_error_models": models,
        "effective_tail_and_finite_cutoff_controls": constants,
        "actual_p37_field_coefficient_evidence": actual,
        "actual_p37_finite_pole_free_energies": points,
        "independent_polynomial_cell_integrals": cells,
        "proved_in_companion_manuscript": {
            "unknown_residue_eliminated_exactly": True,
            "weighted_Sobolev_energy_identity": True,
            "inverse_bound_independent_of_p_and_smoothing_order": True,
            "explicit_tail_requires_no_actual_residue_value": True,
            "finite_cutoff_log_H_at_most_five_thirds_p_log_p_plus_O_p": True,
        },
        "short_finite_energy_used_as_global_bound": False,
        "actual_residue_value_or_critical_strip_zeros_computed": False,
        "required_uniform_target_energy_smallness_proved": False,
        "general_odd_state_and_all_first_case_closed": False,
        "new_continuous_exponent_range": False,
        "full_FLT_proved": False,
        "source_sha256": {name: sha256((ROOT/name).read_bytes()).hexdigest()
                          for name in sources},
        "external_pdf_sha256": {name: sha256((ROOT/"sources"/name).read_bytes()).hexdigest()
                               for name in external},
    }
    (ROOT/"pole_free_target_count_checks.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({"finite_norm_limit": len(coefficients)-1,
                      "independent_cells": len(cells),
                      "normalized_finite_energy": arb(
                          points[-1]["actual_normalized_finite_defect_energy"]).str(20),
                      "tail_one_cutoff_powers_of_two": {
                          str(row["p"]): row["rigorous_tail_one_cutoff_power_of_two"]
                          for row in constants},
                      "full_FLT_proved": False}),
          flush=True)


if __name__ == "__main__":
    main()

"""Effective multiplier tails, fresh sieve energy cutoffs, and actual retained primes.

No original functional equation is assigned to a sieved function.
Pointwise Riesz sums and finite coefficient prefixes are not continued L-values.
"""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import json

from flint import arb, acb, ctx
from sympy import primerange, primitive_root

from verify_projected_ideal_counts import (
    profile_at, independent_cyclotomic_profile,
)
from verify_second_case_sparse_dilation_seed import circular_symbols


ROOT = Path(__file__).resolve().parent


def ar(value):
    value = Q(value)
    return arb(value.numerator)/value.denominator


def ceil_upper(value):
    result = value.upper().ceil().unique_fmpz()
    assert result is not None
    return int(result)


def integer_ceiling_cube_root(value):
    lo, hi = 0, 1 << ((value.bit_length()+2)//3)
    while lo+1 < hi:
        mid = (lo+hi)//2
        if mid**3 >= value:
            hi = mid
        else:
            lo = mid
    assert (hi-1)**3 < value <= hi**3
    return hi


def explicit_cutoff(p, X, r=Q(11, 20)):
    n, h, k = p-1, (p-1)//2, p
    r, sigma = ar(r), arb(3)/5
    delta, d = sigma-r, h*(2-r)
    logq = (2*p-3)*arb(p).log()  # uniform maximum, not an actual conductor claim
    zeta = (2*r).zeta()
    W = (arb(X)**(1-r)/(1-r)
         + n*(zeta-1)/(2*(1-arb(2)**(-r))) + h*zeta.log())
    # The beta-integral bracket has a small term and a factorial term.
    logfactorial = arb(k+1).lgamma()
    logbracket = (logfactorial-arb.pi().log()-(k-d).log()
                  + ((k-d)*(-logfactorial).exp()/r).log1p())
    logC = (arb(2).log()+n*arb(2).zeta().log()+(2-r)*logq/2
            + W+3*h+d*arb(4).log()+logbracket)
    logH_threshold = ((arb(2)/delta).log()+2*logC)/(2*delta)
    exponent = max(6, ceil_upper(logH_threshold/arb(2).log()))
    tail1_log = 2*logC-delta.log()-2*delta*exponent*arb(2).log()
    tail2_log = -sigma.log()-2*sigma*exponent*arb(2).log()
    assert tail1_log < -arb(2).log()
    assert tail1_log.exp()+tail2_log.exp() < 1
    # Epsilon=e^-1 in (6), rounded up to a dyadic truncation length.
    multiplier_bits = ceil_upper((W+1)/(delta*arb(2).log()))
    assert W-delta*multiplier_bits*arb(2).log() < -1
    u = 2*sigma
    diagonal = (2*n*u*arb(X)**(1-u)
                /((u-1)*(arb(X)/p).log()*(1-arb(X)**(-u))))
    return {
        "p": p, "rational_prime_sieve_cutoff": X,
        "shift_line": str(r), "log_weighted_multiplier_l1_upper": str(W),
        "uniform_max_log_conductor": str(logq),
        "log_Riesz_growth_constant_upper": str(logC),
        "energy_cutoff_H_is_two_to_integer_power": exponent,
        "log_energy_cutoff_H": str(exponent*arb(2).log()),
        "remaining_energy_upper": str(tail1_log.exp()+tail2_log.exp()),
        "multiplier_M_is_two_to_integer_power": multiplier_bits,
        "multiplier_tail_absolute_error_upper": str(
            (W-delta*multiplier_bits*arb(2).log()).exp()),
        "log_coefficient_diagonal_square_sum_upper": str(diagonal),
        "actual_complete_energy_small_inferred": False,
    }


def poisson_boundary_controls():
    """Independent quadrature + analytic tails test both Poisson normalizations."""
    rows = []
    for r in (Q(11, 20), Q(7, 12), Q(59, 100)):
        theta, R = arb.pi()*(ar(r)+1)/3, arb(64)

        def integrand(z, analytic, moment=False):
            kernel = acb(theta.sin())/(
                6*((z*acb.pi()/3).cosh()-theta.cos()))
            return z*kernel if moment else kernel

        kwargs = dict(rel_tol=1e-55, abs_tol=1e-60)
        mass_prefix = 2*acb.integral(integrand, 0, R, **kwargs).real
        moment_prefix = 2*acb.integral(
            lambda z, analytic: integrand(z, analytic, True), 0, R, **kwargs).real
        a = arb.pi()/3
        mass_tail = 2*(-a*R).exp()/(3*a)
        moment_tail = 2*(-a*R).exp()*(R/a+1/(a*a))/3
        exact_mass = (2-ar(r))/3
        assert mass_prefix.lower() < exact_mass.upper()
        assert exact_mass.lower() < (mass_prefix+mass_tail).upper()
        assert moment_prefix+moment_tail < 6/(arb.pi()*arb.pi())
        assert 6/(arb.pi()*arb.pi()) < 1
        rows.append({"r": str(r), "integrated_mass_prefix": str(mass_prefix),
                     "rigorous_mass_tail_upper": str(mass_tail),
                     "theoretical_complete_mass": str(exact_mass),
                     "first_absolute_moment_upper": str(moment_prefix+moment_tail)})
    # Gamma recurrence is checked away from the pole t=0; that case is continuity.
    gamma = []
    for t in (Q(1, 8), Q(1), Q(7, 2), Q(20)):
        s = acb(-1, ar(t))
        ratio = (1-s).gamma()/s.gamma()
        actual = ratio*ratio.conjugate()
        expected = ar(t)**2*(1+ar(t)**2)**2
        assert actual.real.overlaps(expected) and actual.imag.contains(0)
        gamma.append({"t": str(t), "squared_Gamma_ratio": str(actual.real),
                      "exact_t_squared_one_plus_t_squared_squared": str(expected)})
    return {"strip_Poisson_controls": rows, "Gamma_recurrence_controls": gamma}


def exponent_constraints():
    rows = []
    for sigma in (Q(11, 20), Q(3, 5), Q(5, 8), Q(13, 20), Q(199, 300)):
        for kappa in (Q(1, 4), Q(1, 3), Q(3, 8), Q(49, 100)):
            alpha = (1-kappa)/(2*sigma-1)
            infimum = alpha*(1-sigma)
            assert infimum > 1-kappa > kappa
            rows.append({"sigma": str(sigma), "target_kappa": str(kappa),
                         "smallest_diagonal_envelope_alpha": str(alpha),
                         "multiplier_envelope_exponent_infimum": str(infimum)})
    assert Q(4)*(1-Q(11, 20)) == Q(9, 5)
    assert Q(10, 3)*(1-Q(11, 20)) == Q(3, 2)
    return rows


def hypothetical_zero_energy_controls():
    """Check (21)'s normalization; these are not claimed actual Hecke zeros."""
    p, k, sigma, b = 37, 37, Q(3, 5), Q(5, 8)
    rho = acb(ar(b), 2)
    beta = acb(1)
    for j in range(k+1):
        beta /= rho+j
    beta *= arb(k+1).gamma()
    beta_square = (beta*beta.conjugate()).real
    delta, rows = ar(b-sigma), []
    previous = None
    for exponent in (4, 8, 16):
        X = p**exponent
        lower = 2*delta*beta_square*arb(X)**(2*delta)
        if previous is not None:
            assert lower > previous
        previous = lower
        rows.append({"X": X, "conditional_energy_lower_at_hypothetical_zero": str(lower)})
    return {"hypothetical_zero": "5/8+2i", "claimed_actual_zero": False,
            "rows": rows, "complete_energy_can_be_inferred_from_finite_zero_prefix": False}


def actual_first_retained_primes():
    p, n, k = 37, 36, 37
    X, Y = p**4, 2*p**4
    records, invisible, axes = [], [], Counter()
    weighted = Counter()
    diagonal_sum = arb(0)
    cached_profiles = {}
    for ell in primerange(X+1, Y+1):
        ell = int(ell)
        if ell % p != 1:
            continue
        xi = pow(int(primitive_root(ell)), (ell-1)//p, ell)
        assert pow(xi, p, ell) == 1 and xi != 1
        D2, D4 = [v[1] for v in circular_symbols(p, ell, xi, [-2, -4])]
        orbit = Counter((D2*t % p, D4*pow(t, 3, p) % p)
                        for t in range(1, p))
        key = tuple(sorted(orbit.items()))
        if key not in cached_profiles:
            cached_profiles[key] = profile_at(orbit, p)
        square, mean, _, _, _ = cached_profiles[key]
        diagonal_sum += ar(square)*arb(ell)**(-arb(6)/5)
        weight = (Y-ell)**k
        for point, count in orbit.items():
            weighted[point] += weight*count
        axes[(D2 == 0, D4 == 0)] += 1
        row = [ell, xi, D2, D4]
        records.append(row)
        if D2 == D4 == 0:
            assert square == n*n and mean == n
            invisible.append(row)
    square, mean, variance, axis_mean, total = profile_at(weighted, p)
    independent = independent_cyclotomic_profile(weighted, p)
    assert independent[0] == square and independent[1] == mean
    denom = Y**k
    square, mean, variance = square/denom**2, mean/denom, variance/denom**2
    assert square == mean*mean+variance and variance >= 0
    N, sigma = len(records), arb(3)/5
    # Full prefix bound valid separately for every actual character.
    prefix_energy_upper = (ar(Q(n*N, 2**k))**2
                           *arb(X)**(-2*sigma)/(2*sigma))
    beta = (arb(6)/5).gamma()*arb(2*k+1).gamma()/(arb(2*k+1)+arb(6)/5).gamma()
    diagonal_prefix = beta*diagonal_sum
    assert Y < (X+1)**2 and records and square > 0
    return {
        "p": p, "X": X, "Y": Y, "Riesz_order": k,
        "actual_retained_split_rational_primes": N,
        "first_retained_prime_record_ell_xi_D2_D4": records[0],
        "last_retained_prime_record_ell_xi_D2_D4": records[-1],
        "actual_common_zero_Artin_prime_records": invisible,
        "coordinate_zero_pattern_counts": {
            str(key): value for key, value in sorted(axes.items())},
        "all_prime_symbol_records_sha256": sha256(
            json.dumps(records, separators=(",", ":")).encode()).hexdigest(),
        "exact_weighted_Artin_profile_cyclotomic_check": True,
        "weighted_Artin_profile_total_integer": str(total),
        "Riesz_nonbaseline_family_mean_interval": str(ar(mean)),
        "Riesz_nonbaseline_family_mean_square_interval": str(ar(square)),
        "Riesz_nonbaseline_family_variance_interval": str(ar(variance)),
        "per_character_energy_through_Y_upper": str(prefix_energy_upper),
        "complete_beta_weight_times_prime_diagonal_prefix_mean": str(diagonal_prefix),
        "all_nonconstant_coefficients_through_X_zero": True,
        "actual_Riesz_point_or_prefix_is_continued_L_value": False,
        "prefix_used_to_infer_complete_energy_or_zero_freeness": False,
    }


def main():
    ctx.prec = 256
    poisson = poisson_boundary_controls()
    constraints = exponent_constraints()
    cutoffs = []
    for p in (13, 37, 631, 89209):
        for X in (p**4, integer_ceiling_cube_root(p**10)):
            cutoffs.append(explicit_cutoff(p, X))
    actual = actual_first_retained_primes()
    report = {
        "explicit_uniform_sieved_energy_cutoffs": cutoffs,
        "independent_analytic_normalization_controls": poisson,
        "absolute_envelope_parameter_constraints": constraints,
        "conditional_zero_forced_energy_normalization": hypothetical_zero_energy_controls(),
        "actual_first_retained_A_family_prime_coefficients": actual,
        "proved_in_companion_manuscript": {
            "explicit_weighted_absolute_multiplier_norm": True,
            "explicit_absolute_multiplier_truncation_tail": True,
            "own_effective_finite_energy_certificate_for_sieved_functions": True,
            "optimized_cutoff_log_exponent_four_thirds_plus_epsilon": True,
            "absolute_envelope_parameter_restriction_not_actual_lower_bound": True,
            "actual_right_zero_would_force_growing_energy_and_positive_distinct_norm_term": True,
        },
        "old_Hecke_FE_or_energy_cutoff_assigned_to_sieved_function": False,
        "actual_minimal_multiplier_length_lower_bound_claimed": False,
        "required_actual_sieved_full_energy_or_log_mass_bound_proved": False,
        "actual_continued_Hecke_values_or_zeros_computed": False,
        "new_continuous_exponent_range": False, "full_FLT_proved": False,
    }
    sources = [
        "EULER_SIEVE_MULTIPLIERS_AND_EFFECTIVE_ENERGY.md",
        "verify_euler_sieve_effective_energy.py",
        "DIAGONAL_BOUNDS_AND_INVISIBLE_PRIME_FACTORS.md",
        "verify_diagonal_visibility.py", "diagonal_visibility_checks.json",
        "MELLIN_UNITARITY_AND_FINITE_RIESZ_ENERGY.md",
        "verify_mellin_riesz_energy.py", "mellin_riesz_energy_checks.json",
        "verify_projected_ideal_counts.py",
        "verify_second_case_sparse_dilation_seed.py",
        "STRIP_LOGARITHMIC_MASS_AND_UNIT_EULER_FACTORS.md",
    ]
    report["source_sha256"] = {
        name: sha256((ROOT/name).read_bytes()).hexdigest() for name in sources}
    (ROOT/"euler_sieve_effective_energy_checks.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({
        "certified_uniform_energy_cutoffs": len(cutoffs),
        "actual_retained_split_primes": actual["actual_retained_split_rational_primes"],
        "actual_common_zero_Artin_primes": len(actual["actual_common_zero_Artin_prime_records"]),
        "actual_Riesz_point_mean_square":
            actual["Riesz_nonbaseline_family_mean_square_interval"],
        "full_FLT_proved": False,
    }))


if __name__ == "__main__":
    main()

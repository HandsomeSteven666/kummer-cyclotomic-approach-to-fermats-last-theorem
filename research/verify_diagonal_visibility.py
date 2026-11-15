"""Uniform coefficient-diagonal bounds and actual invisible local factors.

All energy experiments are finite primitive ideal integrals. Complete L-values
and the missing uniform full-energy bound are not computed or asserted.
"""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from math import comb, isqrt
from pathlib import Path
import json

from flint import arb, ctx, fmpz_poly
from sympy import divisors, factorint, primerange

from verify_primitive_riesz_energy import actual_conjugate_factorizations
from verify_projected_ideal_counts import profile_at


ROOT = Path(__file__).resolve().parent


def ar(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator


def conjugate_poly(poly, p):
    coeffs = [0]*p
    for i in range(poly.degree()+1):
        coeffs[(-i) % p] += int(poly[i])
    return fmpz_poly(coeffs)


def norm_poly(poly, p):
    return poly*conjugate_poly(poly, p)


def trace_fiber_SOS_controls():
    models = [(13, 1, [(3, 2), (7, 1)]),
              (13, 3, [(1, 1), (7, 3)]),
              (37, 1, [(31, 3), (3, 2)]),
              (37, 3, [(31, 2), (1, 5)]),
              (71, 5, [(7, 4), (35, 1)]),
              (71, 7, [(5, 3), (35, 2)])]
    rows = []
    for p, chosen, other in models:
        n, phi = p-1, fmpz_poly([1]*p)
        phases = {t: sum(c*pow(t, r, p) for r, c in other) % p
                  for t in range(1, p)}
        fibers = {}
        for t in range(1, p):
            fibers.setdefault(pow(t, chosen, p), []).append(t)
        d = len(next(iter(fibers.values())))
        assert all(len(v) == d for v in fibers.values())
        total_phase = fmpz_poly([sum(e == j for e in phases.values())
                                 for j in range(p)])
        direct = fmpz_poly([])
        for a in range(1, p):
            hist = [0]*p
            for t, e in phases.items():
                hist[(e+a*pow(t, chosen, p)) % p] += 1
            direct += norm_poly(fmpz_poly(hist), p)
        fiber_norms, pair_SOS, pairs = fmpz_poly([]), fmpz_poly([]), 0
        for ts in fibers.values():
            hist = [0]*p
            for t in ts:
                hist[phases[t]] += 1
            fiber_norms += norm_poly(fmpz_poly(hist), p)
            for i, t in enumerate(ts):
                for s in ts[i+1:]:
                    diff = [0]*p
                    diff[phases[t]] += 1
                    diff[phases[s]] -= 1
                    pair_SOS += norm_poly(fmpz_poly(diff), p)
                    pairs += 1
        total_norm = norm_poly(total_phase, p)
        assert direct % phi == (p*fiber_norms-total_norm) % phi
        assert (fmpz_poly([p*d*n])-direct) % phi == (p*pair_SOS+total_norm) % phi
        rows.append({"p": p, "chosen_unit_action": chosen,
                     "fiber_size": d, "raw_character_coefficients": n,
                     "exact_nonnegative_square_pairs": pairs,
                     "exact_Phi_p_orthogonality_and_SOS_identity": True,
                     "other_high_weight_is_an_actual_class_certificate": False})
    assert 36**2 > 7*37
    return {"fiber_models": rows,
            "zero_Artin_trace_negative_control": {
                "p": 37, "actual_prime": 21017, "mean_trace_square": 1296,
                "incorrect_good_bound": 259,
                "good_visibility_hypothesis_is_necessary": True}}


def local_majorant_controls():
    count = 0
    for g in range(1, 65):
        for e in range(31):
            assert comb(g+e-1, e)**2 <= comb(g*g+e-1, e)
            count += 1
        # Check finite diagonal against the positive double-series bound
        # at an exact square rational argument.
        r = Q(1, 20)
        partial = sum(Q(comb(g+e-1, e)**2)*r**(2*e) for e in range(41))
        assert partial <= (1-r)**(-2*g)
    ctx.prec = 192
    exponent_rows = []
    for p in (13, 37, 631, 89209):
        tau = len(divisors(p-1))
        explicit = (34*arb(p)**(arb(2)/3)+4*tau*arb(p)**(arb(2)/5)
                    +4*tau*(arb(12)/5).zeta()*arb(p)**(-arb(2)/5))
        assert explicit > 0
        exponent_rows.append({"p": p, "tau_p_minus_one": tau,
                              "explicit_global_log_square_coefficient_majorant":
                                  str(explicit),
                              "uniform_asymptotic_exponent": "2/3+eta",
                              "required_one_third_budget_proved": False})
    return {"exact_local_composition_injection_checks": count,
            "global_explicit_bound_controls": exponent_rows,
            "visible_fully_split_geometric_exponent": "-1/5",
            "single_ideal_self_pair_energy_exponent": "-7/5+eta"}


def actual_primitive_pair_decomposition():
    ctx.prec = 256
    full, primitive, factorization = actual_conjugate_factorizations()
    norm_data = {}
    for m, C in primitive.items():
        if m == 1:
            continue
        coefficient_square, mean, variance, axis, ideal_count = profile_at(C)
        norm_data[m] = (coefficient_square, ideal_count)
    good_primes = {m for m in full if m > 1 and len(factorint(m)) == 1
                   and list(factorint(m).values()) == [1]
                   and m % 37 == 1 and full[m][0, 0] != 36}
    bad_norms = []
    good_norms = set()
    for m in norm_data:
        if all(ell in good_primes for ell in factorint(m)):
            good_norms.add(m)
        else:
            bad_norms.append(m)
    assert bad_norms == [21017] or sorted(bad_norms) == [21017]
    assert norm_data[21017] == (Q(1296), 36)
    old_path = ROOT/"primitive_riesz_energy_checks.json"
    old = json.loads(old_path.read_text(encoding="utf-8"))
    for name, digest in old["source_sha256"].items():
        assert sha256((ROOT/name).read_bytes()).hexdigest() == digest, name
    old_rows = {r["k"]: r["primitive"]
                for r in old["actual_full_and_primitive_Riesz_energies"]["energy_comparisons"]}
    out = []
    H, u = 100000, arb(6)/5
    for k in (1, 2, 37):
        individual, diagonal, good, exceptional = (arb(0) for _ in range(4))
        for m, (square, number) in norm_data.items():
            z = 1-arb(m)/H
            weight = arb(m)**(-u)*z.beta_lower(2*k+1, u)
            individual += number*weight
            term = ar(square)*weight
            diagonal += term
            if m in good_norms:
                good += term
            else:
                exceptional += term
        oldrow = old_rows[k]
        complete = arb(oldrow["full_finite_Riesz_energy_interval"])
        assert diagonal.overlaps(arb(oldrow["norm_diagonal_energy_interval"]))
        assert diagonal.overlaps(good+exceptional)
        assert individual > 0 and exceptional > 0
        out.append({"k": k, "finite_Y_range": [38, H],
                    "individual_ideal_self_pair_energy": str(individual),
                    "rational_norm_diagonal_energy": str(diagonal),
                    "distinct_ideals_same_norm_energy": str(diagonal-individual),
                    "distinct_rational_norm_energy": str(complete-diagonal),
                    "visible_prime_supported_norm_diagonal": str(good),
                    "primitive_zero_prime_norm_diagonal": str(exceptional),
                    "is_the_complete_infinite_energy": False})
    # A genuine complete bound for the individual self-pair part at p=37.
    p, k = 37, 37
    operator = next(x for x in old["complete_operator_constant_Euler_bounds"]
                    if x["p"] == p)
    logZupper = arb(operator["log_Z_complete_upper_interval"])
    beta = u.gamma()*arb(2*k+1).gamma()/(u+2*k+1).gamma()
    ideal_self_global_upper = beta*((2*logZupper).exp()-1)
    assert arb(out[-1]["individual_ideal_self_pair_energy"]) < ideal_self_global_upper
    return {"fresh_ideal_factorization": factorization,
            "primitive_nonbaseline_rational_norms": len(norm_data),
            "nonvisible_supported_rational_norms_in_finite_data": bad_norms,
            "finite_pair_type_decompositions": out,
            "complete_p37_individual_self_pair_energy_upper":
                str(ideal_self_global_upper),
            "full_H_remaining_correlations_bounded": False}


def deterministic_mersenne_local_factors():
    ctx.prec = 256
    u, sigma = arb(6)/5, arb(3)/5
    rows = []
    for r in (5, 7, 13, 17, 31):
        p = 2**r-1
        trial = [int(q) for q in primerange(2, isqrt(p)+1)]
        assert all(p % q for q in trial)
        assert pow(2, r, p) == 1
        assert all(pow(2, d, p) != 1 for d in range(1, r))
        assert r % 2 and 1 % r != 0 and 3 % r != 0
        n, h, Qnorm = p-1, (p-1)//2, p+1
        assert h % r == 0
        b = h//r
        v = arb(b)*arb(Qnorm)**(-sigma)
        e = max(1, int(float(v)/2))
        coefficient = sum(comb(b, j)*comb(b+e-j-1, e-j)
                          for j in range(min(b, e)+1))
        assert coefficient >= comb(b+e-1, e)
        log_local_term = 2*arb(coefficient).log()-u*e*arb(Qnorm).log()
        log_beta = u.lgamma()+arb(2*p+1).lgamma()-(arb(2*p+1)+u).lgamma()
        # beta times one nonconstant local coefficient is a true lower bound
        # for the global rational-norm diagonal, no prime distribution used.
        normalized_log_lower = (log_beta+log_local_term).exp().log1p()
        if v >= 4:
            # Exact series lower bound from e=floor(v/2), checked without
            # rounding-sensitive assumptions about a floating-point floor.
            assert ar(e) <= v/2 and v/2 < ar(e+1)
            basic = arb(2).log()*v/2-u*arb(2*p+1).log()-(8*u).log()
            assert normalized_log_lower >= basic
        rows.append({"p": p, "r": r, "deterministic_trial_primes": len(trial),
                     "residue_degree_of_two": r, "primitive_local_exponent": b,
                     "norm_base": Qnorm,
                     "common_primitive_local_factor": "((1+Q^-s)/(1-Q^-s))^b",
                     "selected_local_power": e, "exact_norm_coefficient": str(coefficient),
                     "b_times_Q_minus_sigma_interval": str(v),
                     "log_one_plus_global_norm_diagonal_lower_interval":
                         str(normalized_log_lower),
                     "local_factor_depends_on_dense_A_character": False,
                     "Mersenne_prime_infinitude_assumed": False})
    return rows


def zero_preserving_sieve_controls():
    ctx.prec = 192
    rows = []
    u = arb(6)/5
    for p in (13, 37, 631, 89209):
        X = p**4
        # The rigorous BT tail includes all large split primes, regardless
        # of their actual Artin vector or target coefficients.
        bound = (2*(p-1)*u*arb(X)**(1-u)
                 /((u-1)*(arb(X)/p).log()*(1-arb(X)**(-u))))
        simple = 5*arb(p)**(arb(1)/5)/arb(p).log()
        assert bound < simple
        assert Q(1, 5) < Q(1, 3)
        anchor = 2*(arb(2).zeta())/p
        assert anchor < 1
        rows.append({"p": p, "rational_prime_cutoff": X,
                     "log_norm_diagonal_square_sum_upper": str(bound),
                     "simple_five_p_one_fifth_over_log_p_upper": str(simple),
                     "right_half_plane_log_anchor_upper": str(anchor),
                     "right_strip_coarse_bound_allowed": "C*p^5*log(p*(3+abs(t)))",
                     "diagonal_asymptotic_budget_exponent": "1/5",
                     "actual_sieved_full_energy_bound_inferred": False})
    # All previously enumerated p=37 coefficients are below p^4.
    # Their vanishing after the universal sieve is automatic and hence
    # must not be used as a test of analytically continued zero-freeness.
    assert 100000 < 37**4
    return {"uniform_large_prime_diagonal_controls": rows,
            "universal_sieve_nonconstant_coefficients_through_100000_at_p37": 0,
            "zero_free_conclusion_from_this_finite_vanishing": False,
            "old_Hecke_FE_assigned_to_sieved_function": False,
            "old_explicit_energy_cutoff_assigned_to_sieved_function": False}


def main():
    local = local_majorant_controls()
    trace = trace_fiber_SOS_controls()
    arithmetic = actual_primitive_pair_decomposition()
    mersenne = deterministic_mersenne_local_factors()
    sieve = zero_preserving_sieve_controls()
    report = {
        "local_coefficient_majorant_controls": local,
        "finite_Fourier_trace_SOS_controls": trace,
        "actual_primitive_energy_pair_types": arithmetic,
        "genuine_invisible_Mersenne_local_factor_controls": mersenne,
        "zero_preserving_Euler_sieve_controls": sieve,
        "proved_in_companion_manuscript": {
            "complete_individual_ideal_self_pair_energy_decays_uniformly": True,
            "complete_norm_diagonal_log_upper_O_p_two_thirds_plus_eta": True,
            "visible_fully_split_geometric_diagonal_log_O_p_minus_one_fifth": True,
            "right_half_plane_zeros_preserved_by_Euler_sieve": True,
            "sieved_norm_diagonal_log_within_p_one_fifth_budget": True,
            "zero_count_transferred_to_actual_sieved_log_mass": True,
            "invisible_common_primitive_local_factors_retained": True,
            "canonical_integrated_distinct_norm_limit_defined": True},
        "different_primes_assumed_statistically_independent": False,
        "Mersenne_prime_infinitude_assumed": False,
        "required_invisible_and_distinct_norm_energy_bound_proved": False,
        "required_actual_sieved_positive_log_mass_bound_proved": False,
        "actual_detection_Hecke_values_or_zeros_computed": False,
        "new_continuous_exponent_range": False,
        "full_FLT_proved": False}
    sources = ["DIAGONAL_BOUNDS_AND_INVISIBLE_PRIME_FACTORS.md",
               "verify_diagonal_visibility.py",
               "PRIMITIVE_RIESZ_ENERGY_NEAR_IDENTITY.md",
               "primitive_riesz_energy_checks.json", "verify_primitive_riesz_energy.py",
               "MELLIN_UNITARITY_AND_FINITE_RIESZ_ENERGY.md",
               "mellin_riesz_energy_checks.json", "verify_mellin_riesz_energy.py",
               "verify_projected_ideal_counts.py",
               "PRIMITIVE_IDEAL_FACTORIZATION_AND_UNIT_TWIST_SIEVE.md",
               "KUMMER_TWIST_DENSITY_AND_CUBIC_DETECTOR_BRIDGE.md",
               "FINITE_INVERSE_EXPANSION_AND_CRITICAL_MOMENT_TRANSFER.md",
               "UNIT_BLOCK_DETECTION_AND_SUPPRESSED_AXES.md"]
    report["source_sha256"] = {
        name: sha256((ROOT/name).read_bytes()).hexdigest() for name in sources}
    (ROOT/"diagonal_visibility_checks.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({"exact_local_majorants":
                      local["exact_local_composition_injection_checks"],
                      "exact_trace_SOS_models": len(trace["fiber_models"]),
                      "actual_primitive_ideals":
                          arithmetic["fresh_ideal_factorization"]["primitive_ideals"],
                      "bad_prime_norms_in_finite_data":
                          arithmetic["nonvisible_supported_rational_norms_in_finite_data"],
                      "largest_verified_Mersenne_prime": mersenne[-1]["p"],
                      "local_norm_diagonal_log_lower":
                          mersenne[-1]["log_one_plus_global_norm_diagonal_lower_interval"],
                      "full_FLT_proved": False}))


if __name__ == "__main__":
    main()

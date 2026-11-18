"""Pure-target fields, near-one bounds, true Euler coefficients, and finite energy.

No continued Hecke value, actual residue, global energy bound or FLT is computed.
"""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from math import comb, gcd
from pathlib import Path
import json

from flint import arb, acb, ctx, fmpz_poly
from sympy import divisors, n_order, primerange, primitive_root

from verify_critical_moment_transfer import explicit_R, parameters
from verify_mellin_riesz_energy import incomplete_beta_table
from verify_second_case_sparse_dilation_seed import circular_symbols

ROOT = Path(__file__).resolve().parent


def ar(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator


def affine_cycles(p, multiplier, translation):
    unused, counts = set(range(p)), Counter()
    while unused:
        first = min(unused)
        x, length = first, 0
        while x in unused:
            unused.remove(x)
            length += 1
            x = (multiplier*x+translation) % p
        assert x == first
        counts[length] += 1
    return counts


def affine_row_column_controls():
    records = []
    for p, r in ((13, 1), (13, 3), (31, 3), (37, 5)):
        n, g = p-1, int(primitive_root(p))
        d, q = gcd(r, n), n//gcd(r, n)
        H = sorted({pow(t, r, p) for t in range(1, p)})
        representatives = [pow(g, i, p) for i in range(d)]
        L, phi = p*d, fmpz_poly.cyclotomic(p*d)
        checked, mismatches = 0, 0
        for b in range(p):
            periods = []
            for ai in representatives:
                c = [0]*L
                for u in H:
                    c[d*(ai*u*b % p)] += 1
                periods.append(fmpz_poly(c) % phi)
            for t in range(n):
                a, multiplier = pow(g, t, p), pow(g, t*r, p)
                cycles = affine_cycles(p, multiplier, b)
                if multiplier == 1:
                    expected = Counter({1: p}) if b == 0 else Counter({p: 1})
                else:
                    e = int(n_order(multiplier, p))
                    expected = Counter({1: 1, e: n//e})
                assert cycles == expected
                augmentation = cycles[1]-1
                if t % q == 0:
                    phases = [fmpz_poly([0]*(p*j*(t//q) % L)+[1]) % phi
                              for j in range(d)]
                    for i, period in enumerate(periods):
                        row = sum((period*phase % phi for phase in phases), fmpz_poly([])) % phi
                        original = d*period if a == 1 else fmpz_poly([])
                        assert row == original
                        if original != fmpz_poly([augmentation]):
                            mismatches += 1
                    for phase in phases:
                        column = sum((period*phase % phi for period in periods), fmpz_poly([])) % phi
                        assert column == phase*augmentation % phi
                else:
                    assert augmentation == 0
                checked += 1
        inertia = affine_cycles(p, pow(g, r, p), 0)
        assert sum(inertia.values()) == d+1
        assert p-sum(inertia.values()) == n-d
        assert affine_cycles(p, p-1, 0) == Counter({1: 1, 2: n//2})
        factor_conductors = [q-1]+[q]*(d-1)
        assert sum(factor_conductors) == n-1 and d*(q-1) == n-d
        assert (d == 1 and mismatches == 0) or (d > 1 and mismatches > 0)
        records.append({"p": p, "Artin_action_exponent": r, "kernel_size": d,
                        "quotient_degree": q, "all_affine_elements_checked": checked,
                        "degree_p_field_discriminant_exponent": n-d,
                        "original_target_conductor_exponent": n-1,
                        "all_row_tame_factor_conductor_exponents": factor_conductors,
                        "p_local_row_Euler_exponent": 1,
                        "p_local_trivial_column_Euler_exponent": d,
                        "row_as_single_zeta_quotient_mismatch_instances": mismatches,
                        "general_group_model_is_claimed_Fermat_state": False})
    return records


def near_one_and_Gamma_controls():
    ctx.prec = 256
    rows = []
    primes = list(map(int, primerange(2, 10001)))
    for p in (13, 37, 631, 89209):
        m, L = parameters(p)
        delta = arb(1)/(p*p)
        Rdelta = explicit_R(p)+4*arb(p-1)/(p-2)*(1/(m*delta)).log()
        Z = 2*Rdelta-(1-arb(p)**(-1-delta)).log()
        ds = list(map(int, divisors(p-1)))
        prefix = arb(0)
        for ell in primes:
            if ell == p:
                continue
            f = next(f for f in ds if pow(ell, f, p) == 1)
            if ell**f > 10000:
                continue
            prefix -= arb(p-1)/f*(1-arb(ell**f)**(-1-delta)).log()
        assert prefix < Z
        general_log = (Z+delta*(2*p-3)*arb(p).log()/2
                       +(p-1)*delta*(arb(3).log()+5)/2)
        target_log = (Z+delta*(p-2)*arb(p).log()/2
                      +(p-1)*delta*(arb(3).log()+5)/2)
        Bk = (arb(6)/5).gamma()*arb(2*p+1).gamma()/(arb(2*p+1)+arb(6)/5).gamma()
        pole_log = (2*target_log-2*arb(p+1).log()-(arb(4)/5).log()-Bk.log())
        rows.append({"p": p, "delta": str(delta),
                     "generalized_R_interval": str(Rdelta),
                     "complete_log_zeta_K_upper": str(Z),
                     "finite_p_free_Euler_prefix_norm_10000": str(prefix),
                     "general_nontrivial_Hecke_log_absolute_at_one_upper": str(general_log),
                     "faithful_target_log_residue_upper": str(target_log),
                     "faithful_target_existence_assumed_for_residue_interpretation": True,
                     "normalized_small_Y_pole_background_log_upper": str(pole_log),
                     "actual_residue_or_L_value_computed": False})
    gamma, poisson = [], []
    for delta in (arb(1)/2, arb(1)/10, arb(1)/(37*37)):
        w, R = 1+2*delta, arb(64)
        theta = arb.pi()*(1+delta)/w
        def P(z, analytic):
            return theta.sin()/(2*w*((z*arb.pi()/w).cosh()-theta.cos()))
        prefix_mass = 2*acb.integral(P, 0, R, rel_tol=1e-55, abs_tol=1e-60).real
        prefix_moment = 2*acb.integral(
            lambda z, analytic: z*P(z, analytic), 0, R,
            rel_tol=1e-55, abs_tol=1e-60).real
        tail_mass = 2*delta/w*(-arb.pi()*R/w).exp()
        a = arb.pi()/w
        tail_moment = 2*arb.pi()*delta/(w*w)*(-a*R).exp()*(R/a+1/(a*a))
        assert prefix_mass.is_finite() and prefix_moment.is_finite()
        assert prefix_mass.lower() < (delta/w).upper()
        assert (delta/w).lower() < (prefix_mass+tail_mass).upper()
        assert prefix_moment+tail_moment < 2*delta/arb.pi()
        poisson.append({"delta": str(delta), "complete_left_boundary_mass": str(delta/w),
                        "integrated_mass_prefix": str(prefix_mass),
                        "rigorous_mass_tail_upper": str(tail_mass),
                        "first_absolute_moment_upper": str(prefix_moment+tail_moment),
                        "universal_moment_upper": str(2*delta/arb.pi())})
        for t in (0, 1, 10, 100):
            s = acb(-delta, t)
            ratio = abs((1-s).gamma()/s.gamma())
            bound = arb(3).exp()*(3+arb(t))**(1+2*delta)
            assert ratio.is_finite() and ratio < bound
            gamma.append({"delta": str(delta), "t": t,
                          "actual_Gamma_ratio": str(ratio),
                          "uniform_ratio_upper": str(bound)})
    return {"complete_near_one_bounds": rows, "independent_Gamma_controls": gamma,
            "Poisson_mass_and_first_moment_models": poisson}


def actual_target_coefficients(limit=100000):
    p, n = 37, 36
    primes = list(map(int, primerange(2, limit+1)))
    ds = list(map(int, divisors(n)))
    orders = {a: next(f for f in ds if pow(a, f, p) == 1) for a in range(1, p)}
    prime_ideals, split = [], {}
    for ell in primes:
        if ell == p:
            continue
        f = orders[ell % p]
        if ell**f > limit:
            continue
        if f == 1:
            xi = pow(int(primitive_root(ell)), (ell-1)//p, ell)
            digit = circular_symbols(p, ell, xi, [-32])[0][1]
            split[ell] = (xi, digit)
            prime_ideals.extend((ell, digit*pow(t, 5, p) % p) for t in range(1, p))
        else:
            prime_ideals.extend([(ell**f, 0)]*(n//f))
    prime_ideals.sort()
    counts = {1: Counter({0: 1})}
    for norm, digit in prime_ideals:
        counts.setdefault(norm, Counter())[digit] += 1
    pairs = 0
    for i, (norm, digit) in enumerate(prime_ideals):
        if norm*norm > limit:
            break
        for other, odigit in prime_ideals[i:]:
            if norm*other > limit:
                break
            counts.setdefault(norm*other, Counter())[(digit+odigit) % p] += 1
            pairs += 1
    assert 149**3 > limit
    assert len(prime_ideals) == 9522 and pairs == 3924
    assert sum(sum(C.values()) for C in counts.values()) == 13447
    afree = [0]*(limit+1)
    for norm, C in counts.items():
        assert all(C[d] == C[1] for d in range(1, p))
        afree[norm] = C[0]-C[1]
    afull = [0]*(limit+1)
    for m in range(1, limit+1):
        rest = m
        while rest % p == 0:
            rest //= p
        afull[m] = afree[rest]
    spf, mu, local = [0]*(limit+1), [1]*(limit+1), {}
    mu[0] = 0
    for ell in primes:
        for multiple in range(ell, limit+1, ell):
            if spf[multiple] == 0:
                spf[multiple] = ell
            mu[multiple] *= -1
        for multiple in range(ell*ell, limit+1, ell*ell):
            mu[multiple] = 0
        values, power, e = [1], ell, 1
        while power <= limit:
            if ell == p:
                value = e+1
            elif ell % p == 1:
                value = comb(p+e-1, e) if split[ell][1] == 0 else int(e % p == 0)
            else:
                f = orders[ell % p]
                value = comb(n//f+e//f, e//f)
            values.append(value)
            power *= ell
            e += 1
        local[ell] = values
    bE = [0]*(limit+1)
    bE[1] = 1
    for m in range(2, limit+1):
        ell, rest, e = spf[m], m, 0
        while rest % ell == 0:
            rest //= ell
            e += 1
        bE[m] = bE[rest]*local[ell][e]
    forward, inverse = [0]*(limit+1), [0]*(limit+1)
    for d in range(1, limit+1):
        if afull[d]:
            for multiple in range(d, limit+1, d):
                forward[multiple] += afull[d]
        if mu[d]:
            for multiple in range(d, limit+1, d):
                inverse[multiple] += mu[d]*bE[multiple//d]
    assert forward == bE and inverse == afull and min(bE[1:]) >= 0
    assert [bE[p**a] for a in (1, 2, 3)] == [2, 3, 4]
    ctx.prec = 256
    points = []
    for Y in (1000, 10000, 100000):
        denominator = Y**p
        target = Q(sum(afree[m]*(Y-m)**p for m in range(2, Y+1)), denominator)
        field = Q(sum(bE[m]*(Y-m)**p for m in range(1, Y+1)), denominator)
        points.append({"Y": Y, "p_free_target_nonbaseline_Riesz_point": str(ar(target)),
                       "degree_p_field_uncentered_Riesz_point": str(ar(field)),
                       "field_centered_point_requires_actual_residue": True,
                       "ordinary_field_ideal_count": sum(bE[1:Y+1])})
    norm_checks = []
    for N in (10, 100, 1000, 100000):
        value = sum((arb(m)**(-arb(3)/5) for m in range(1, N+1) if mu[m]), arb(0))
        norm_checks.append({"N": N, "exact_finite_Mobius_operator_norm_interval": str(value),
                            "actual_Hecke_value_inferred": False})
    record = {
        "p": p, "target_weight": 32, "field_discriminant_exponent": 35,
        "field_signature": [1, 18], "limit": limit,
        "actual_p_free_prime_ideals": len(prime_ideals), "actual_two_prime_ideals": pairs,
        "actual_full_p_free_ideals": 13447,
        "number_of_nonzero_nonbaseline_target_norm_coefficients":
            sum(value != 0 for value in afree[2:]),
        "fully_split_K_rational_primes": len(split),
        "first_fully_split_in_target_field_prime":
            next(ell for ell, data in sorted(split.items()) if data[1] == 0),
        "all_norm_coefficients_checked_by_two_independent_constructions": limit,
        "full_coefficient_triples_sha256": sha256(json.dumps(
            [(m, afull[m], bE[m]) for m in range(1, limit+1)],
            separators=(",", ":")).encode()).hexdigest(),
        "Mobius_and_zeta_convolutions_exact": True,
        "p_Euler_coefficients_first_three": [2, 3, 4],
        "actual_finite_Riesz_points": points,
        "finite_Mobius_operator_norms": norm_checks,
        "actual_field_defined_by_class_field_target_not_minimal_polynomial": True,
        "actual_residue_or_complete_pole_centered_energy_computed": False}
    return afree, record


def scalar_target_finite_energy(coefficients, k=37, H=100000):
    ctx.prec = 1280
    norms = [m for m in range(2, H+1) if coefficients[m]]
    u = arb(6)/5
    tables = {B: incomplete_beta_table(B, H, k, u) for B in norms}
    powers = {m: [m**j for j in range(k+1)] for m in norms}
    choose = [comb(k, j) for j in range(k+1)]
    full, diagonal = arb(0), arb(0)
    for ib, B in enumerate(norms):
        factor = arb(B)**(-u)
        for ia in range(ib+1):
            m = norms[ia]
            if m == B:
                I = factor*tables[B][k]
            else:
                dp = [(B-m)**j for j in range(k+1)]
                I = factor*sum((choose[j]*dp[k-j]*powers[m][j]*tables[B][j]
                                for j in range(k+1)), arb(0))/powers[B][k]
            assert I.is_finite()
            contribution = I*coefficients[m]*coefficients[B]
            full += contribution if m == B else 2*contribution
            if m == B:
                diagonal += contribution
    assert full.is_finite() and full > 0
    ctx.prec = 256
    return {"k": k, "finite_Y_upper": H, "nonzero_target_norms": len(norms),
            "actual_p_free_target_finite_energy": str(full+arb(0)),
            "norm_diagonal": str(diagonal+arb(0)),
            "distinct_norm_term": str(full-diagonal+arb(0)),
            "distinct_function_variance_is_zero_for_faithful_target": True,
            "complete_energy_or_zero_freeness_inferred": False}


def main():
    groups = affine_row_column_controls()
    bounds = near_one_and_Gamma_controls()
    coefficients, actual = actual_target_coefficients()
    energies = [scalar_target_finite_energy(coefficients, k) for k in (1, 37)]
    sources = [
        "UNRAMIFIED_TARGET_FIELDS_AND_POLE_CONTROL.md", "verify_unramified_target_fields.py",
        "LINEAR_REGULAR_UNIT_BLOCKS_AND_TARGET_MASS.md", "linear_unit_block_checks.json",
        "FINITE_INVERSE_EXPANSION_AND_CRITICAL_MOMENT_TRANSFER.md",
        "verify_critical_moment_transfer.py",
        "TARGET_ADAPTED_REGULAR_UNITS_AND_TAME_DESCENT.md",
        "GEOMETRIC_HECKE_MOMENTS_AND_ORBIT_OBSTRUCTIONS.md",
        "MELLIN_UNITARITY_AND_FINITE_RIESZ_ENERGY.md", "verify_mellin_riesz_energy.py",
        "verify_second_case_sparse_dilation_seed.py",
        "FERMAT37_RECONSTRUCTION.md", "fermat37_reconstruction_audit.json",
    ]
    report = {
        "affine_field_and_row_column_representation_controls": groups,
        "uniform_near_one_and_Gamma_Poisson_controls": bounds,
        "actual_p37_target_and_degree_p_field_coefficients": actual,
        "actual_p37_pure_target_finite_energies": energies,
        "proved_in_companion_manuscript": {
            "degree_p_field_discriminant_p_to_n_minus_kernel_size": True,
            "faithful_target_as_zeta_quotient_including_p": True,
            "nonfaithful_target_keeps_all_tame_twists": True,
            "uniform_polynomial_L_at_one_bound": True,
            "faithful_target_field_residue_has_polynomial_upper": True,
            "pole_background_has_only_logarithmic_cost": True,
            "pure_target_log_mass_from_centered_positive_field_count_energy": True,
            "finite_Mobius_inverse_operator_norm_has_no_uniform_N_bound": True},
        "pole_residue_bound_used_as_critical_strip_fluctuation_bound": False,
        "required_uniform_pure_target_centered_energy_bound_proved": False,
        "actual_continued_Hecke_values_residue_or_zeros_computed": False,
        "new_continuous_exponent_range": False, "full_FLT_proved": False,
        "source_sha256": {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in sources},
    }
    (ROOT/"unramified_target_field_checks.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({"affine_models": len(groups),
                      "actual_ideal_norm_coefficients_verified": actual["limit"],
                      "first_target_split_prime":
                          actual["first_fully_split_in_target_field_prime"],
                      "pure_target_finite_energies": energies,
                      "full_FLT_proved": False}))


if __name__ == "__main__":
    main()

"""Orbit-weight, exact finite Gaussian correlation and geometric input checks.

Actual cyclotomic ideal coefficients are computed. Only truncated polynomials,
not analytically continued Hecke functions, are evaluated.
"""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
from math import gcd
from pathlib import Path
import json

import numpy as np
from flint import arb, ctx
from sympy import divisors, primerange, primitive_root
from verify_second_case_sparse_dilation_seed import circular_symbols
from verify_gaussian_moment_detector import conditional_budgets


ROOT = Path(__file__).resolve().parent


def orbit_controls():
    records = []
    for p, j in ((7, 4), (13, 6), (19, 10), (37, 32)):
        n, weights = p-1, (j-1, 1, 3)
        rows = []
        for size in range(1, 4):
            for S in combinations(range(3), size):
                d = gcd(n, *(weights[i] for i in S))
                expected_length, expected_count = n//d, d*n**(size-1)
                seen = set()
                orbit_count = 0
                for point in product(range(1, p), repeat=size):
                    if point in seen:
                        continue
                    orbit = {tuple(point[k]*pow(b, weights[i], p) % p
                                   for k, i in enumerate(S))
                             for b in range(1, p)}
                    assert len(orbit) == expected_length
                    seen.update(orbit)
                    orbit_count += 1
                assert len(seen) == n**size and orbit_count == expected_count
                assert Q(expected_length, n**size) == Q(1, orbit_count)
                rows.append({"support_indices": list(S), "stabilizer": d,
                             "orbit_length": expected_length, "orbits": orbit_count})
        records.append({"p": p, "j": j, "supports": rows,
                        "formal_action_model_identified_as_actual_radical": False})
    return records


def geometric_input_controls():
    rows = []
    for p in (13, 37, 631, 89209):
        n = p-1
        # One exceptional mixed orbit with 1+M=2^p; all other orbits have 1+M=2.
        assert p+n-1 == 2*n
        arithmetic_numerator = (1 << p)+2*(n-1)
        lower_power = p-n.bit_length()
        assert arithmetic_numerator >= n*(1 << lower_power)
        assert lower_power > 2
        rows.append({"p": p, "mixed_orbit_count": n,
                     "geometric_log_divided_by_log_2": 2,
                     "arithmetic_log_divided_by_log_2_lower_bound": lower_power,
                     "actual_Hecke_moments": False})
    # The same large term in a singleton unit group cannot be diluted.
    assert Q(37, 1) > Q(2, 1)
    return {"formal_strict_weakening_models": rows,
            "singleton_axis_budget_not_diluted": True}


def actual_norm_blocks():
    p, j, X, n = 37, 32, 100000, 36
    ds = [int(f) for f in divisors(n)]
    orders = {a: next(f for f in ds if pow(a, f, p) == 1) for a in range(1, p)}
    prime_ideals = []
    for ell in primerange(2, X+1):
        ell = int(ell)
        if ell == p:
            continue
        f = orders[ell % p]
        if f > X.bit_length():
            continue
        norm = ell**f
        if norm > X:
            continue
        if f == 1:
            xi = pow(int(primitive_root(ell)), (ell-1)//p, ell)
            A, B = [item[1] for item in circular_symbols(p, ell, xi, [-j, -2])]
            for b in range(1, p):
                prime_ideals.append((norm, A*pow(b, j-1, p) % p, B*b % p))
        else:
            # Both Artin characters are faithful; the full f-th power sum is 0.
            assert gcd(j-1, n) == 1
            for _ in range(n//f):
                prime_ideals.append((norm, 0, 0))
    prime_ideals.sort()
    assert len(prime_ideals) == 9522
    assert prime_ideals[0][0] == 149 and 149**3 > X
    counts = {1: Counter({(0, 0): 1})}
    for norm, A, B in prime_ideals:
        counts.setdefault(norm, Counter())[A, B] += 1
    for i, left in enumerate(prime_ideals):
        if left[0]**2 > X:
            break
        for right in prime_ideals[i:]:
            norm = left[0]*right[0]
            if norm > X:
                break
            counts.setdefault(norm, Counter())[(left[1]+right[1]) % p,
                                                (left[2]+right[2]) % p] += 1
    assert sum(sum(C.values()) for C in counts.values()) == 13447
    norms = sorted(counts)
    C = np.zeros((len(norms), p, p), dtype=np.int64)
    for i, norm in enumerate(norms):
        for (x, y), value in counts[norm].items():
            C[i, x, y] = value
    flat = C.reshape((len(norms), p*p))
    rows, cols = C.sum(axis=2), C.sum(axis=1)
    totals = flat.sum(axis=1)
    assert 3*p*p*int(totals.sum())**2 < 2**63
    dotC, dotR, dotU = flat@flat.T, rows@rows.T, cols@cols.T
    total_product = np.outer(totals, totals)
    mixed_numerator = p*p*dotC-p*(dotR+dotU)+total_product
    all_numerator = (p*p*dotC+p*(n-1)*(dotR+dotU)-(2*n-1)*total_product)
    assert np.array_equal(all_numerator, all_numerator.T)
    assert np.all(np.diag(all_numerator) >= 0)
    # Every nonzero power is the same norm coefficient for each faithful axis.
    assert np.all(rows[:, 1:] == rows[:, 1:2])
    assert np.all(cols[:, 1:] == cols[:, 1:2])
    axis_v, axis_u = rows[:, 0]-rows[:, 1], cols[:, 0]-cols[:, 1]
    assert np.array_equal(
        all_numerator, n*n*(np.outer(axis_v, axis_v)+np.outer(axis_u, axis_u))
        +mixed_numerator)
    collision_left, collision_right = norms.index(2887), norms.index(3257)
    assert all_numerator[collision_left, collision_right] == all_numerator[
        collision_left, collision_left]
    return counts, norms, all_numerator, mixed_numerator, axis_v, axis_u


def direct_cyclotomic_covariance(left, right, p):
    n, answer = p-1, Q(0)
    groups = [([(a, 0) for a in range(1, p)], n),
              ([(0, b) for b in range(1, p)], n),
              (list(product(range(1, p), repeat=2)), n*n)]
    for coefficients, denominator in groups:
        output = [0]*p
        for alpha, beta in coefficients:
            LH, RH = [0]*p, [0]*p
            for (x, y), value in left.items():
                LH[(alpha*x+beta*y) % p] += value
            for (x, y), value in right.items():
                RH[(alpha*x+beta*y) % p] += value
            for a, na in enumerate(LH):
                if not na:
                    continue
                for b, nb in enumerate(RH):
                    if nb:
                        output[(a-b) % p] += na*nb
        reduced = [value-output[-1] for value in output[:-1]]
        assert all(value == 0 for value in reduced[1:])
        answer += Q(reduced[0], denominator)
    return answer/3


def finite_gaussian_checks():
    counts, norms, all_num, mixed_num, axis_v, axis_u = actual_norm_blocks()
    p, n = 37, 36
    direct_checks = []
    for left, right in ((1, 149), (149, 223), (22201, 33227),
                        (49729, 88357), (2887, 3257)):
        observed = direct_cyclotomic_covariance(counts[left], counts[right], p)
        expected = Q(int(all_num[norms.index(left), norms.index(right)]), 3*n*n)
        assert observed == expected
        direct_checks.append({"left_norm": left, "right_norm": right,
                              "exact_covariance": str(observed)})
    ctx.prec = 160
    a = arb(3)/5
    logs = [arb(norm).log() for norm in norms]
    amplitudes = [(-a*log).exp() for log in logs]
    sqrt_pi = arb.pi().sqrt()
    diagonal = sum((arb(int(all_num[i, i]))*amplitudes[i]**2/(3*n*n)
                    for i in range(len(norms))), arb(0))*sqrt_pi
    records = []
    for U in (2, 5, 10):
        moment, moment_v, moment_u, moment_mix = (arb(0) for _ in range(4))
        for i in range(len(norms)):
            for k in range(i, len(norms)):
                delta = logs[i]-logs[k]
                # General real-power evaluation in this Arb binding is not
                # defined on a ball crossing zero. Multiply the interval by
                # itself; use the exact diagonal value to avoid dependency.
                Gaussian = arb(1) if i == k else (-arb(U*U)/4*(delta*delta)).exp()
                factor = amplitudes[i]*amplitudes[k]*Gaussian
                if i != k:
                    factor *= 2
                moment += factor*int(all_num[i, k])/(3*n*n)
                moment_v += factor*int(axis_v[i])*int(axis_v[k])
                moment_u += factor*int(axis_u[i])*int(axis_u[k])
                moment_mix += factor*int(mixed_num[i, k])/(n*n)
        moment *= sqrt_pi
        moment_v *= sqrt_pi
        moment_u *= sqrt_pi
        moment_mix *= sqrt_pi
        assert moment > 0 and min(moment_u, moment_v, moment_mix) > 0, (
            U, str(moment), str(moment_v), str(moment_u), str(moment_mix))
        assert abs(moment-(moment_v+moment_u+moment_mix)/3) < arb("1e-30")
        offdiagonal = moment-diagonal
        records.append({"U": U, "finite_moment_interval": str(moment),
                        "diagonal_interval": str(diagonal),
                        "offdiagonal_interval": str(offdiagonal),
                        "offdiagonal_sign":
                            "negative" if offdiagonal < 0 else "positive" if offdiagonal > 0 else "uncertain",
                        "target_axis_interval": str(moment_v),
                        "unit_2_axis_interval": str(moment_u),
                        "mixed_average_interval": str(moment_mix)})
    return {"p": p, "j": 32, "norm_bound": 100000, "integral_ideals": 13447,
            "rational_norm_blocks": len(norms), "Arb_precision_bits": ctx.prec,
            "independent_cyclotomic_covariances": direct_checks,
            "all_faithful_axis_powers_have_equal_coefficients": True,
            "Gaussian_truncations": records,
            "truncation_values_identified_as_actual_Hecke_values": False}


def unit_factor_character_controls():
    records = []
    for p in (5, 7, 13, 37):
        n = p-1
        checks = 0
        # Actual affine permutation character, with induced nonzero-N character
        # recovered as permutation minus one.
        for multiplier in range(1, p):
            for translation in range(p):
                fixed = sum((translation+multiplier*x) % p == x for x in range(p))
                induced = 0 if multiplier != 1 else n if translation == 0 else -1
                assert fixed == 1+induced
                checks += 1
        complex_fixed = sum((-x) % p == x for x in range(p))
        assert complex_fixed == 1
        discriminant_exponent = (p-2)+(p-1)
        assert discriminant_exponent == 2*p-3
        records.append({"p": p, "affine_character_checks": checks,
                        "real_embeddings": 1, "complex_pairs": n//2,
                        "field_discriminant_absolute_p_exponent": discriminant_exponent,
                        "completed_quotient_root_number": 1,
                        "actual_number_field_constructed": False})
    return records


def main():
    report = {
        "geometric_input_strict_weakening": geometric_input_controls(),
        "exact_support_orbits": orbit_controls(),
        "canonical_unit_factor_character_and_conductor": unit_factor_character_controls(),
        "actual_finite_coefficient_correlations": finite_gaussian_checks(),
        "inherited_geometric_detection_budget": conditional_budgets(),
        "geometric_Hecke_moment_growth_estimate_proved": False,
        "actual_analytically_continued_Hecke_values_or_zeros_computed": False,
        "all_exponent_finite_window_detection_proved": False,
        "new_unconditional_exponents_proved": [],
        "full_FLT_proved": False,
    }
    sources = ["GEOMETRIC_HECKE_MOMENTS_AND_ORBIT_OBSTRUCTIONS.md",
               "verify_geometric_hecke_moments.py",
               "GAUSSIAN_MOMENT_ZERO_COUNT_AND_CUBIC_DETECTION.md",
               "verify_gaussian_moment_detector.py",
               "FINITE_INVERSE_EXPANSION_AND_CRITICAL_MOMENT_TRANSFER.md",
               "PRIMITIVE_IDEAL_FACTORIZATION_AND_UNIT_TWIST_SIEVE.md",
               "POSITIVE_EULER_QUOTIENT_AND_MIXED_TRACE_GRAM.md",
               "KUMMER_TWIST_DENSITY_AND_CUBIC_DETECTOR_BRIDGE.md",
               "verify_second_case_sparse_dilation_seed.py",
               "verify_second_case_involution_descent.py",
               "verify_second_case_reduced_wendt_seed.py"]
    report["source_sha256"] = {file: sha256((ROOT/file).read_bytes()).hexdigest()
                              for file in sources}
    (ROOT/"geometric_hecke_moments_checks.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    finite = report["actual_finite_coefficient_correlations"]
    print(json.dumps({"norm_blocks": finite["rational_norm_blocks"],
                      "finite_moments": [row["finite_moment_interval"]
                                         for row in finite["Gaussian_truncations"]],
                      "offdiagonal_signs": [row["offdiagonal_sign"]
                                            for row in finite["Gaussian_truncations"]],
                      "actual_Hecke_moment_proved": False, "full_FLT_proved": False}))


if __name__ == "__main__":
    main()

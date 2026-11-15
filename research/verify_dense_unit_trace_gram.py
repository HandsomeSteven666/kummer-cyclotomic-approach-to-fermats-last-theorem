"""Exact dense-unit Gram kernels, projectors, and actual prime occupancies.

All traces are finite cyclotomic sums. No continued Hecke values are evaluated.
"""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import gcd, isqrt
from pathlib import Path

from flint import fmpz_mat, fmpz_poly
from sympy import isprime, primerange, primitive_root

from verify_second_case_sparse_dilation_seed import circular_symbols


ROOT = Path(__file__).resolve().parent


def geometry(p, r, s):
    assert gcd(r, s) == 1
    n, dr, ds = p-1, gcd(r, p-1), gcd(s, p-1)
    assert gcd(dr, ds) == 1
    g = int(primitive_root(p))
    u = 0 if r == 1 else pow(s, -1, r)
    v = (s*u-1)//r
    assert s*u-r*v == 1
    representatives = [(0, 0)]
    labels = ["zero"]
    sizes = [1]
    for i in range(dr):
        representatives.append((pow(g, i, p), 0))
        labels.append(f"x_axis_{i}")
        sizes.append(n//dr)
    for i in range(ds):
        representatives.append((0, pow(g, i, p)))
        labels.append(f"y_axis_{i}")
        sizes.append(n//ds)
    for I in range(1, p):
        representatives.append((pow(I, u, p), pow(I, v, p)))
        labels.append(f"nonzero_{I}")
        sizes.append(n)
    point_orbit = {}
    for index, ((x, y), size) in enumerate(zip(representatives, sizes)):
        orbit = {(x*pow(t, r, p) % p, y*pow(t, s, p) % p) for t in range(1, p)}
        assert len(orbit) == size and all(point not in point_orbit for point in orbit)
        for point in orbit:
            point_orbit[point] = index
    assert len(point_orbit) == p*p

    def single(a, b, d):
        if a == b == 0:
            return n*n
        if not a or not b:
            return 0
        return n*d if pow(b*pow(a, -1, p) % p, n//d, p) == 1 else 0

    B = []
    for i, (x, y) in enumerate(representatives):
        row = []
        for j, (xx, yy) in enumerate(representatives):
            together = n*n//sizes[i] if i == j else 0
            numerator = p*p*together-p*single(x, xx, dr)-p*single(y, yy, ds)+n*n
            assert numerator % n == 0
            row.append(numerator//n)  # B = n*K.
        B.append(row)
    return {"p": p, "r": r, "s": s, "n": n, "dr": dr, "ds": ds,
            "u": u, "v": v, "representatives": representatives, "labels": labels,
            "sizes": sizes, "point_orbit": point_orbit, "B": B}


def matrix_projection_controls(model):
    p, n, dr, ds = [model[k] for k in ("p", "n", "dr", "ds")]
    B, weights = model["B"], model["sizes"]
    matrix = fmpz_mat(B)
    BW = fmpz_mat([[x*weights[j] for j, x in enumerate(row)] for row in B])
    assert BW*matrix == p*p*n*matrix
    assert matrix.rank() == n
    assert sum(B[i][i]*weights[i] for i in range(len(B))) == p*p*n*n
    scaled_mean = [n*n if x == y == 0 else -n if not x or not y else 1
                   for x, y in model["representatives"]]
    assert sum(w*m*m for w, m in zip(weights, scaled_mean)) == p*p*n*n
    covariance = fmpz_mat([[n*B[i][j]-scaled_mean[i]*scaled_mean[j]
                           for j in range(len(B))] for i in range(len(B))])
    covariance_W = fmpz_mat([[int(covariance[i, j])*weights[j]
                             for j in range(len(B))] for i in range(len(B))])
    assert covariance_W*covariance == p*p*n*n*covariance
    assert covariance.rank() == n-1
    assert all(covariance[0, j] == 0 for j in range(len(B)))
    if dr == ds == 1:
        assert all(covariance[i, j] == 0
                   for i in range(1+dr+ds) for j in range(len(B)))
    offset = len(B)-n
    generic = fmpz_mat([row[offset:] for row in B[offset:]])
    J = fmpz_mat([[1]*n for _ in range(n)])
    eye = fmpz_mat([[int(i == j) for j in range(n)] for i in range(n)])
    Er = fmpz_mat([[dr*int(pow(I*pow(JJ, -1, p) % p, n//dr, p) == 1)
                    for JJ in range(1, p)] for I in range(1, p)])
    Es = fmpz_mat([[ds*int(pow(I*pow(JJ, -1, p) % p, n//ds, p) == 1)
                    for JJ in range(1, p)] for I in range(1, p)])
    low, high = Er+Es-2*J, n*eye-Er-Es+J
    assert Er*Es == n*J
    assert low*low == n*low and high*high == n*high
    assert low*high == fmpz_mat(n, n)
    assert low*J == high*J == fmpz_mat(n, n)
    assert low.rank() == dr+ds-2
    assert high.rank() == n-dr-ds+1
    assert n*generic == J+p*low+p*p*high
    # Exhibit equality in the weighted operator bound using C=W*B*e_zero.
    C = [weights[i]*B[i][0] for i in range(len(B))]
    value = Q(sum(C[i]*B[i][j]*C[j] for i in range(len(B)) for j in range(len(B))), n)
    upper = p*p*sum(Q(c*c, w) for c, w in zip(C, weights))
    assert value == upper > 0
    return {"p_group_model": p, "exponents": [model["r"], model["s"]],
            "dr": dr, "ds": ds, "complete_frobenius_orbits": len(B),
            "complete_Gram_rank": n,
            "nonzero_orbit_spectrum": [
                {"eigenvalue": str(Q(1, n)), "multiplicity": 1},
                {"eigenvalue": str(Q(p, n)), "multiplicity": dr+ds-2},
                {"eigenvalue": str(Q(p*p, n)), "multiplicity": n-dr-ds+1}],
            "weighted_nonzero_eigenvalue": p*p,
            "weighted_sharp_operator_equality_verified": True,
            "centered_full_Gram_rank": n-1,
            "centered_zero_Frobenius_row_is_zero": True,
            "centered_nonzero_unweighted_operator_upper_bound": str(Q(p*p*max(dr, ds), n)),
            "actual_radical_spaces_for_this_model_claimed": False}


def exact_cyclotomic_controls(model):
    p, r, s, n = [model[k] for k in ("p", "r", "s", "n")]
    reps = model["representatives"]
    phi = fmpz_poly([1]*p)
    coefficients = [(pow(I, model["u"], p), pow(I, model["v"], p))
                    for I in range(1, p)]
    traces, conjugates = [], []
    for alpha, beta in coefficients:
        row, conjugate_row = [], []
        for x, y in reps:
            counts = [0]*p
            for t in range(1, p):
                counts[(alpha*x*pow(t, r, p)+beta*y*pow(t, s, p)) % p] += 1
            row.append(fmpz_poly(counts))
            conjugate_row.append(fmpz_poly([counts[-i % p] for i in range(p)]))
        traces.append(row)
        conjugates.append(conjugate_row)
    pairs = 0
    for i in range(len(reps)):
        for j in range(i, len(reps)):
            value = sum((traces[k][i]*conjugates[k][j] for k in range(n)), fmpz_poly()) % phi
            assert value.degree() <= 0 and int(value[0]) == model["B"][i][j]
            pairs += 1
    mean_checks = 0
    for i, (x, y) in enumerate(reps):
        value = sum((traces[k][i] for k in range(n)), fmpz_poly()) % phi
        mu = Q(n) if x == y == 0 else Q(-1) if not x or not y else Q(1, n)
        assert value.degree() <= 0 and int(value[0]) == n*mu
        # Character identity for zeta_M*zeta_K/(zeta_Mr*zeta_Ms).
        regular_quotient_trace = n*(p*p*int(x == y == 0)-p*int(x == 0)-p*int(y == 0)+1)
        assert regular_quotient_trace == n*n*mu
        mean_checks += 1
    return {"p_group_model": p, "exponents": [r, s],
            "exact_Phi_p_Gram_pairs_checked": pairs,
            "full_mean_and_zeta_quotient_character_checks": mean_checks,
            "floating_point_values_used": False}


def conductor_quotient_controls():
    rows = []
    for p in (13, 37, 631):
        for r, s in ((1, 3), (5, 7)):
            n, aK, cr, cs = p-1, p-2, p-r, p-s
            D_M = p*p*aK+n*cr+n*cs+n*n*cr
            D_r, D_s = p*aK+n*cr, p*aK+n*cs
            quotient = D_M+aK-D_r-D_s
            expected = n*n*(aK+cr)
            assert quotient == expected
            rows.append({"p": p, "exponents": [r, s],
                         "individual_dense_conductor_p_exponent": aK+cr,
                         "zeta_quotient_conductor_p_exponent": quotient,
                         "factor_count": n*n, "normalized_conductor_saving": False})
    return rows


def quadratic_form(B, C, n):
    return Q(sum(C[i]*B[i][j]*C[j] for i in range(len(C)) for j in range(len(C))), n)


def actual_prime_scan():
    p, limit = 37, 100000
    models = {"A": geometry(p, 1, 3), "B": geometry(p, 5, 7)}
    rows = []
    for ell in primerange(2, limit+1):
        ell = int(ell)
        if ell % p != 1:
            continue
        E = (ell-1)//p
        xi = pow(int(primitive_root(ell)), E, ell)
        values = circular_symbols(p, ell, xi, [-2, -4, -6, -8, -32])
        digits = [digit for raw, digit in values]
        row = {"ell": ell, "xi": xi, "digits_D2_D4_D6_D8_D32": digits}
        for name, (x, y) in (("A", digits[:2]), ("B", digits[2:4])):
            index = models[name]["point_orbit"][x, y]
            row[name+"_orbit_index"] = index
            row[name+"_orbit_label"] = models[name]["labels"][index]
        rows.append(row)
    reports = {}
    for name, model in models.items():
        counts = Counter(row[name+"_orbit_index"] for row in rows)
        C = [counts[i] for i in range(len(model["B"]))]
        B, weights, n = model["B"], model["sizes"], p-1
        means = [Q(n) if x == y == 0 else Q(-1) if not x or not y else Q(1, n)
                 for x, y in model["representatives"]]
        second_moment = quadratic_form(B, C, n)
        mean = sum(c*m for c, m in zip(C, means))
        variance = second_moment-mean**2
        assert variance >= 0
        variance_occupancy = max(Q(c, w) for c, w in zip(C[1:], weights[1:]))
        variance_upper = p*p*variance_occupancy*(len(rows)-C[0])
        assert variance <= variance_upper
        occupancy = max(Q(c, w) for c, w in zip(C, weights))
        upper = p*p*occupancy*len(rows)
        assert second_moment <= upper
        offset = len(C)-n
        generic_C = C[offset:]
        generic_N = sum(generic_C)
        generic_B = [row[offset:] for row in B[offset:]]
        centered = quadratic_form(generic_B, generic_C, n)-Q(generic_N, n)**2
        centered_bound = Q(p*p, n)*max(generic_C)*generic_N
        assert 0 <= centered <= centered_bound
        if model["dr"] == model["ds"] == 1:
            assert variance == centered
        reports[name] = {
            "exponents": [model["r"], model["s"]],
            "orbit_labels_and_occupancies": [[label, c, w] for label, c, w in zip(
                model["labels"], C, weights)],
            "zero_frobenius_primes": [x["ell"] for x in rows if x[name+"_orbit_index"] == 0],
            "max_weighted_occupancy": str(occupancy),
            "all_prime_trace_second_moment_for_coefficients_one": str(second_moment),
            "common_mean": str(mean), "variance_after_common_mean": str(variance),
            "variance_nonzero_weighted_occupancy_bound": str(variance_upper),
            "variance_equals_generic_centered_when_individual_actions_faithful": model["dr"] == model["ds"] == 1,
            "sharp_weighted_occupancy_upper_bound": str(upper),
            "generic_nonzero_prime_count": generic_N,
            "generic_nonzero_max_repetition": max(generic_C),
            "generic_centered_second_moment": str(centered),
            "generic_centered_occupancy_bound": str(centered_bound)}
    exceptional = next(x for x in rows if x["ell"] == 21017)
    assert exceptional["xi"] == 2389
    assert exceptional["digits_D2_D4_D6_D8_D32"] == [0, 0, 14, 7, 3]
    assert exceptional["A_orbit_index"] == 0
    assert Q((p-1)**2) > Q(p*p, p-1)
    assert isqrt(21017)**2 != 21017 and isprime(21017)
    assert next(x for x in rows if x["ell"] == 2887)["B_orbit_label"] == "nonzero_17"
    assert next(x for x in rows if x["ell"] == 3257)["B_orbit_label"] == "nonzero_30"
    return {"p": p, "rational_prime_limit": limit, "fully_split_primes": len(rows),
            "fresh_actual_symbol_rows": rows, "block_results": reports,
            "actual_common_Euler_factor_prime": exceptional,
            "actual_common_trace_value": p-1,
            "zero_column_Gram_diagonal": (p-1)**2,
            "incorrect_generic_operator_scale_for_zero_column": str(Q(p*p, p-1)),
            "prime_norm_common_column_survives_square_norm_primitive_factor": True,
            "actual_continued_Hecke_moment_inferred": False}


def main():
    cases = ((13, 1, 3), (17, 1, 3), (11, 5, 7),
             (13, 5, 7), (29, 5, 7), (71, 5, 7))
    matrix_controls, cyclotomic_controls = [], []
    for p, r, s in cases:
        model = geometry(p, r, s)
        matrix_controls.append(matrix_projection_controls(model))
        cyclotomic_controls.append(exact_cyclotomic_controls(model))
    report = {
        "complete_projection_and_spectrum_controls": matrix_controls,
        "independent_cyclotomic_trace_product_controls": cyclotomic_controls,
        "complete_dense_product_conductor_controls": conductor_quotient_controls(),
        "actual_fully_split_prime_scan": actual_prime_scan(),
        "finite_field_Weil_source_scope": {
            "url": "https://escholarship.org/content/qt3qb1v3vw/qt3qb1v3vw.pdf",
            "title": "Moment subset sums over finite fields",
            "authors": ["Tim Lai", "Alicia Marino", "Angela Robinson", "Daqing Wan"],
            "checked": "Theorem 4, polynomial additive character bound, manuscript page 6",
            "used_for_rational_prime_distribution_or_global_Hecke_moment": False},
        "full_Gram_kernel_and_weighted_operator_bound_proved_in_manuscript": True,
        "dense_character_coefficients_assumed_to_force_nonzero_Frobenius": False,
        "actual_continued_Hecke_values_or_zeros_computed": False,
        "uniform_target_plus_dense_positive_log_mass_bound_proved": False,
        "all_exponent_finite_window_detection_proved": False,
        "new_continuous_exponent_range": False,
        "full_FLT_proved": False}
    sources = ["DENSE_UNIT_TRACE_GRAM_AND_COMMON_FROBENIUS.md",
               "verify_dense_unit_trace_gram.py",
               "UNIT_BLOCK_DETECTION_AND_SUPPRESSED_AXES.md",
               "unit_block_detector_checks.json",
               "POSITIVE_EULER_QUOTIENT_AND_MIXED_TRACE_GRAM.md",
               "GEOMETRIC_HECKE_MOMENTS_AND_ORBIT_OBSTRUCTIONS.md",
               "PRIMITIVE_IDEAL_FACTORIZATION_AND_UNIT_TWIST_SIEVE.md",
               "KUMMER_TWIST_DENSITY_AND_CUBIC_DETECTOR_BRIDGE.md",
               "verify_second_case_sparse_dilation_seed.py",
               "verify_second_case_involution_descent.py"]
    report["source_sha256"] = {name: sha256((ROOT/name).read_bytes()).hexdigest()
                              for name in sources}
    (ROOT/"dense_unit_trace_gram_checks.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    scan = report["actual_fully_split_prime_scan"]
    print(json.dumps({"exact_cyclotomic_Gram_pairs": sum(
        x["exact_Phi_p_Gram_pairs_checked"] for x in cyclotomic_controls),
        "full_projection_cases": len(matrix_controls),
        "actual_fully_split_primes": scan["fully_split_primes"],
        "zero_Frobenius_A": scan["block_results"]["A"]["zero_frobenius_primes"],
        "zero_Frobenius_B": scan["block_results"]["B"]["zero_frobenius_primes"],
        "full_FLT_proved": False}))


if __name__ == "__main__":
    main()

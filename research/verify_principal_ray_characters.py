"""Principal ray coordinates, exact finite Gauss transforms and genuine ideals.

Primality is certified recursively by the complete-factor Lucas criterion.
Finite-ring models are separate from actual cyclotomic ideal calculations.
The missing uniform norm-shell cancellation is not asserted.
"""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import comb, factorial, gcd, prod
from pathlib import Path
from random import Random
import json

from flint import fmpz_poly
from sympy import bernoulli, factorint

from verify_second_case_sparse_dilation_seed import circular_symbols

ROOT = Path(__file__).resolve().parent


def multiply(a, b, p, n):
    out = [0]*n
    for i, x in enumerate(a):
        if not x:
            continue
        for j, y in enumerate(b[:n-i]):
            out[i+j] = (out[i+j]+x*y) % p
    return out


def log_series(a, p):
    """Log of a unit, normalized by its constant coefficient."""
    n = len(a)
    assert a[0] % p
    v = [x*pow(a[0], -1, p) % p for x in a]
    out = [0]*n
    for j in range(1, n):
        out[j] = (v[j]-pow(j, -1, p)*sum(
            i*out[i]*v[j-i] for i in range(1, j))) % p
    return out


def exp_series(a, p):
    n = len(a)
    assert a[0] == 0
    out = [1]+[0]*(n-1)
    for j in range(1, n):
        out[j] = pow(j, -1, p)*sum(
            i*a[i]*out[j-i] for i in range(1, j+1)) % p
    return out


def compose(a, b, p):
    n, out = len(a), [0]*len(a)
    for coefficient in reversed(a):
        out = multiply(out, b, p, n)
        out[0] = (out[0]+coefficient) % p
    return out


def reduce_cyclic(coeffs, p):
    out = [0]*p
    for i, x in enumerate(coeffs):
        out[i % p] = (out[i % p]+x) % p
    return [(out[i]-out[-1]) % p for i in range(p-1)]


def multiply_zeta(a, b, p):
    out = [0]*(2*p-3)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return reduce_cyclic(out, p)


def galois_zeta(a, r, p):
    out = [0]*p
    for i, x in enumerate(a):
        out[i*r % p] += x
    return reduce_cyclic(out, p)


def log_coordinates(coeffs, p):
    """Independent moment substitution: zeta^i = exp(i*z)."""
    n = p-1
    alpha = [sum(x*pow(i, j, p) for i, x in enumerate(coeffs))
             *pow(factorial(j), -1, p) % p for j in range(n)]
    return log_series(alpha, p)


def lift_log_coordinates(c, p):
    n = p-1
    z_of_T = [0]+[(-1)**(r+1)*pow(r, -1, p) % p for r in range(1, n)]
    T_coeffs = compose(exp_series(c, p), z_of_T, p)
    zeta_coeffs = [sum(T_coeffs[i]*comb(i, j)*(-1)**(i-j)
                       for i in range(j, n)) % p for j in range(n)]
    return [x if x <= (p-1)//2 else x-p for x in zeta_coeffs]


def exact_log_controls():
    random = Random(44017)
    checked, unit_checked = 0, 0
    for p in (13, 37, 59):
        n = p-1
        for _ in range(8):
            a = [random.randrange(p) for _ in range(n)]
            b = [random.randrange(p) for _ in range(n)]
            if sum(a) % p == 0:
                a[0] += 1
            if sum(b) % p == 0:
                b[0] += 1
            la, lb = log_coordinates(a, p), log_coordinates(b, p)
            assert log_coordinates(multiply_zeta(a, b, p), p) == [
                (x+y) % p for x, y in zip(la, lb)]
            r = random.randrange(1, p)
            assert log_coordinates(galois_zeta(a, r, p), p) == [
                x*pow(r, j, p) % p for j, x in enumerate(la)]
            recovered = lift_log_coordinates(la, p)
            assert log_coordinates(recovered, p) == la
            checked += 1
        # Genuine real circular units: zeta^((1-b)/2)*(1+...+zeta^(b-1)).
        for b in range(2, p):
            r = (1-b)*pow(2, -1, p) % p
            coeffs = [0]*p
            for i in range(b):
                coeffs[(r+i) % p] += 1
            logs = log_coordinates(reduce_cyclic(coeffs, p), p)
            assert all(logs[j] == 0 for j in range(3, p-1, 2))
            unit_checked += 1
    return {"independent_log_homomorphism_Galois_and_inverse_models": checked,
            "genuine_real_circular_units_with_zero_higher_odd_coordinates": unit_checked}


def lucas_certificate(n, certificates):
    n = int(n)
    if str(n) in certificates:
        return
    if n == 2:
        certificates["2"] = {"prime": 2, "base_case": True}
        return
    assert n > 2 and n % 2
    factors = {int(q): int(e) for q, e in factorint(n-1).items()}
    assert prod(q**e for q, e in factors.items()) == n-1
    witnesses = {}
    for q in factors:
        lucas_certificate(q, certificates)
        a = 2
        while a < n:
            if pow(a, n-1, n) == 1 and gcd(pow(a, (n-1)//q, n)-1, n) == 1:
                witnesses[str(q)] = a
                break
            a += 1
        assert str(q) in witnesses, n
    certificates[str(n)] = {"prime": n, "full_n_minus_one_factors": factors,
                            "Lucas_witness_by_prime_factor": witnesses}


def verify_lucas_certificates(certificates):
    proven = {2}
    for key in sorted(certificates, key=int):
        n, record = int(key), certificates[key]
        if n == 2:
            assert record["base_case"]
            continue
        factors = {int(q): e for q, e in record["full_n_minus_one_factors"].items()}
        assert set(factors) <= proven
        assert prod(q**e for q, e in factors.items()) == n-1
        for q in factors:
            a = record["Lucas_witness_by_prime_factor"][str(q)]
            assert pow(a, n-1, n) == 1
            assert gcd(pow(a, (n-1)//q, n)-1, n) == 1
        proven.add(n)
    return len(proven)


def principal_examples(certificates):
    cases = ((13, 2), (13, 3), (13, 4), (13, 15), (13, 16), (13, 28),
             (37, 2), (37, 3), (37, 4), (59, 2))
    records, gamma = [], {}
    for p, a in cases:
        lucas_certificate(p, certificates)
        N = (a**p+1)//(a+1)
        assert N == int(fmpz_poly([a, 1]).resultant(fmpz_poly([1]*p)))
        assert N % p
        factors = {int(q): int(e) for q, e in factorint(N).items()}
        assert prod(q**e for q, e in factors.items()) == N
        ks = list(range(2, p-1, 2))
        D, conjugate = [0]*len(ks), [0]*len(ks)
        local = []
        for ell, e in factors.items():
            lucas_certificate(ell, certificates)
            xi = -a % ell
            assert ell % p == 1 and xi != 1 and pow(xi, p, ell) == 1
            digits = [v[1] for v in circular_symbols(p, ell, xi, [-k for k in ks])]
            cdigits = [v[1] for v in circular_symbols(
                p, ell, pow(xi, -1, ell), [-k for k in ks])]
            assert cdigits == [-v % p for v in digits]
            D = [(x+e*y) % p for x, y in zip(D, digits)]
            conjugate = [(x+e*y) % p for x, y in zip(conjugate, cdigits)]
            local.append({"ell": ell, "exponent": e, "zeta_residue": xi,
                          "weight_order": ks, "actual_unit_symbols": digits})
        logs = log_coordinates([a, 1], p)
        gp = gamma.setdefault(p, {})
        for k, d in zip(ks, D):
            coordinate = logs[p-k]
            B = bernoulli(k)
            regular = int(B.p) % p != 0
            if coordinate:
                candidate = d*pow(coordinate, -1, p) % p
                if k in gp:
                    assert candidate == gp[k]
                gp[k] = candidate
                if regular:
                    assert candidate != 0
            else:
                assert d == 0
        assert conjugate == [-v % p for v in D]
        galois_checks = []
        if a == 2:
            for r in (2, 3, 5):
                transported = [0]*len(ks)
                for ell, e in factors.items():
                    xi_r = pow(-a % ell, pow(r, -1, p), ell)
                    digits_r = [v[1] for v in circular_symbols(
                        p, ell, xi_r, [-k for k in ks])]
                    transported = [(x+e*y) % p for x, y in zip(transported, digits_r)]
                expected = [value*pow(r, 1-k, p) % p for k, value in zip(ks, D)]
                assert transported == expected
                galois_checks.append({"r": r, "actual_transported_symbols": transported})
        records.append({"p": p, "a": a, "principal_norm": str(N),
                        "complete_norm_factors": factors,
                        "weight_order": ks, "principal_actual_symbols": D,
                        "conjugate_actual_symbols": conjugate,
                        "log_coordinates_p_minus_k": [logs[p-k] for k in ks],
                        "independent_actual_Galois_symbol_transports": galois_checks,
                        "prime_ideal_records": local,
                        "primitive_and_conjugate_coprime_from_exact_difference": True,
                        "all_unramified_targets_zero_by_principality": True})
    for row in records:
        for k, d, l in zip(row["weight_order"], row["principal_actual_symbols"],
                           row["log_coordinates_p_minus_k"]):
            if k in gamma[row["p"]]:
                assert d == gamma[row["p"]][k]*l % row["p"]
    pairs = ((2, 15), (2, 28), (3, 16))
    rows13 = {r["a"]: r for r in records if r["p"] == 13}
    for a, b in pairs:
        assert rows13[a]["principal_actual_symbols"] == rows13[b]["principal_actual_symbols"]
    return records, gamma, {"p": 13, "independent_complete_factorization_period_pairs": pairs}


def bounded_global_lifts(gamma):
    rows = []
    for p in (13, 37, 59):
        ks = (2, 4, 6, 8)
        assert all(gamma[p].get(k, 0) != 0 for k in ks)
        for w in ((1, 0, 0, 0), (0, 1, 0, 0), (1, 1, 1, 1), (3, 5, 7, 11)):
            c = [0]*(p-1)
            for k, value in zip(ks, w):
                c[p-k] = value*pow(gamma[p][k], -1, p) % p
            lift = lift_log_coordinates(c, p)
            assert log_coordinates(lift, p) == c
            N = int(fmpz_poly(lift).resultant(fmpz_poly([1]*p)))
            bound = ((p-1)**2//2)**(p-1)
            assert 0 < N <= bound and N % p
            rows.append({"p": p, "weights": ks, "requested_unit_vector": w,
                         "centered_integral_zeta_coefficients": lift,
                         "exact_principal_norm": str(N), "uniform_norm_upper": str(bound),
                         "verified_by_log_coordinates_and_calibrated_character_theorem": True,
                         "full_prime_factorization_of_this_lift_claimed": False})
    return rows


def norm_poly(a, p):
    conjugate = [0]*p
    for i in range(a.degree()+1):
        conjugate[-i % p] += int(a[i])
    return a*fmpz_poly(conjugate)


def finite_gauss_controls():
    rows = []
    for p, f in ((3, 2), (5, 3), (5, 4), (7, 3)):
        ring = list(product(range(p), repeat=f))
        units = [x for x in ring if x[0]]
        phases = {x: log_series(x, p)[-1] for x in units}
        phi, transforms = fmpz_poly([1]*p), {}
        for y in ring:
            hist = [0]*p
            for x in units:
                e = (phases[x]+sum(y[i]*x[f-1-i] for i in range(f))) % p
                hist[e] += 1
            transforms[y] = fmpz_poly(hist) % phi
        one = (1,)+(0,)*(f-1)
        tau = transforms[one]
        assert norm_poly(tau, p) % phi == fmpz_poly([p**f])
        for y in ring:
            if not y[0]:
                assert transforms[y] == 0
            else:
                shift = fmpz_poly([0]*(-phases[y] % p)+[1])
                assert transforms[y] == tau*shift % phi
        period_fibers = 0
        for prefix in product(range(p), repeat=f-1):
            if not prefix[0]:
                continue
            hist = Counter(phases[prefix+(a,)] for a in range(p))
            assert hist == Counter({a: 1 for a in range(p)})
            period_fibers += 1
        rows.append({"p": p, "conductor_length": f, "ring_cardinality": p**f,
                     "exact_Gauss_squared_absolute_value": p**f,
                     "all_additive_Fourier_arguments_checked": len(ring),
                     "last_coordinate_complete_cancellation_fibers": period_fibers,
                     "finite_ring_model_is_claimed_actual_Fermat_state": False})
    return rows


def actual_composite_detector(certificates):
    p, ks = 37, (2, 4, 6, 8, 32)
    records = []
    for ell, xi in ((21017, 2389), (32783, 20857)):
        lucas_certificate(ell, certificates)
        assert pow(xi, p, ell) == 1 and xi != 1
        D = [v[1] for v in circular_symbols(p, ell, xi, [-k for k in ks])]
        records.append({"ell": ell, "zeta_residue": xi, "Artin_digits": D})
    left, right = [r["Artin_digits"] for r in records]
    total = [(a+b) % p for a, b in zip(left, right)]
    def event(x):
        return x[-1] != 0 and any(x[:2]) and any(x[2:4])
    assert left == [0, 0, 14, 7, 3] and right == [19, 1, 11, 15, 0]
    assert not event(left) and not event(right) and event(total)
    return {"p": p, "weight_order": ks, "actual_prime_ideals": records,
            "product_ideal_norm": 21017*32783, "product_Artin_digits": total,
            "prime_factor_event_values": [False, False], "product_event_value": True,
            "primitive_from_distinct_rational_prime_support": True,
            "prime_detector_inferred_from_composite_detector": False}


def main():
    log = exact_log_controls()
    certificates = {}
    actual, gamma, periods = principal_examples(certificates)
    lifts = bounded_global_lifts(gamma)
    gauss = finite_gauss_controls()
    composite = actual_composite_detector(certificates)
    certified_primes = verify_lucas_certificates(certificates)
    sources = [
        "PRINCIPAL_RAY_CHARACTERS_AND_IDEAL_CLASS_COUNTS.md",
        "verify_principal_ray_characters.py",
        "RIESZ_CORRELATION_KERNEL_AND_LOCAL_ARTIN_COUNTS.md",
        "local_artin_energy_checks.json",
        "verify_second_case_sparse_dilation_seed.py",
        "KUMMER_TWIST_DENSITY_AND_CUBIC_DETECTOR_BRIDGE.md",
        "REAL_KUMMER_ROOT_NUMBERS_AND_ANALYTIC_CENTERING.md",
        "PRIMITIVE_RIESZ_ENERGY_NEAR_IDENTITY.md",
        "FERMAT37_RECONSTRUCTION.md",
        "fermat37_reconstruction_audit.json",
    ]
    report = {
        "exact_truncated_log_coordinates": log,
        "actual_principal_ideal_norms_and_symbols": actual,
        "calibrated_character_constants": gamma,
        "actual_principal_residue_period_checks": periods,
        "bounded_global_integral_lifts": lifts,
        "exact_finite_Gauss_transform_controls": gauss,
        "actual_composite_detector_does_not_force_prime_detector": composite,
        "recursive_complete_factor_Lucas_prime_certificates": certificates,
        "number_of_primes_with_verified_recursive_certificates": certified_primes,
        "source_review": {
            "url": "https://www.mathi.uni-heidelberg.de/~otmar/papervenjakob/explizitreciprocityLaw.pdf",
            "title": "Explicit reciprocity laws in Iwasawa theory",
            "author": "Otmar Venjakob", "source_date": "2024-02-03",
            "sections_checked": ["3.1", "4.1", "4.2", "7.1.1"],
            "page9_Hilbert_formulas_visually_inspected": True,
            "pdf_sha256": "cf1a700d890b254e68d439a2ee573b0c98259be4dc08d7d2f02dbe78d525634e",
            "universal_Hilbert_sign_or_Bernoulli_normalization_used_without_proof": False,
        },
        "proved_in_companion_manuscript": {
            "principal_ray_characters_are_single_truncated_log_coordinates": True,
            "arbitrary_regular_unit_Artin_vectors_have_bounded_global_principal_lifts": True,
            "primitive_version_preserves_unit_vector_and_zero_unramified_target": True,
            "exact_complete_generator_period_cancellation": True,
            "finite_Gauss_norm_and_true_conductor_scale": True,
            "local_count_expansion_retains_all_ideal_classes_and_unit_quotients": True,
        },
        "universal_explicit_Bernoulli_formula_for_gamma_claimed": False,
        "norm_shell_cancellation_deduced_from_complete_periods": False,
        "required_uniform_actual_local_count_estimate_proved": False,
        "new_continuous_exponent_range": False, "full_FLT_proved": False,
        "source_sha256": {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in sources},
    }
    (ROOT/"principal_ray_character_checks.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({"actual_principal_ideals": len(actual),
                      "bounded_global_lifts": len(lifts),
                      "exact_Gauss_models": len(gauss),
                      "recursively_certified_primes": certified_primes,
                      "p37_gamma_2_4": [gamma[37][2], gamma[37][4]],
                      "actual_product_detector": composite["product_Artin_digits"],
                      "full_FLT_proved": False}))


if __name__ == "__main__":
    main()

"""Primitive ideal factorization and exact unit-sector Hecke averages.

Actual ideals of Q(zeta_37) are enumerated through norm 100000. This is
not a prime-distribution or zero-density proof.
"""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from math import gcd, isqrt
from pathlib import Path
import json

from sympy import divisors, primerange, primitive_root, totient
from verify_second_case_sparse_dilation_seed import circular_symbols


ROOT = Path(__file__).resolve().parent


def exact_average(C, p):
    n = p-1
    rows = [sum(C[x, y] for y in range(p)) for x in range(p)]
    cols = [sum(C[x, y] for x in range(p)) for y in range(p)]
    total = sum(rows)
    centered_scaled = [p*p*C[x, y]-p*rows[x]-p*cols[y]+total
                       for x in range(p) for y in range(p)]
    projection = Q(sum(a*a for a in centered_scaled), p*p*n*n)
    kernel = Q(p*p*sum(a*a for a in C.values())
               -p*sum(a*a for a in rows)-p*sum(a*a for a in cols)+total*total, n*n)
    assert kernel == projection
    # Independently compute character products in Z[zeta_p].
    product_histogram = [0]*p
    for alpha in range(1, p):
        for beta in range(1, p):
            hist = [0]*p
            for (x, y), value in C.items():
                hist[(alpha*x+beta*y) % p] += value
            for a in range(p):
                for b in range(p):
                    product_histogram[(a-b) % p] += hist[a]*hist[b]
    reduced = [a-product_histogram[-1] for a in product_histogram[:-1]]
    assert all(a == 0 for a in reduced[1:])
    assert Q(reduced[0], n*n) == projection
    return projection


def formal_ideal_averages():
    records = []
    for p in (5, 7):
        C = Counter({(x, y): ((3*x*x+2*x*y-y+4) % 9)-4
                     for x in range(p) for y in range(p)})
        observed = exact_average(C, p)
        # A common Artin class containing H ideals has normalized energy H^2.
        H = 17
        assert exact_average(Counter({(0, 0): H}), p) == H*H
        records.append({"p": p, "signed_class_histogram_mean_square": str(observed),
                        "common_norm_ideal_lower_bound_checked": H})
    return records


def local_primitive_factors():
    checks = 0
    for p in (5, 7, 13):
        # Coefficients in Z[C_p], all possible split-prime character values.
        for A in range(p):
            full = []
            for m in range(11):
                hist = [0]*p
                for i in range(m+1):
                    hist[(A*(2*i-m)) % p] += 1
                full.append(hist)
            for m in range(11):
                primitive = [full[m][i]-(full[m-2][i] if m >= 2 else 0)
                             for i in range(p)]
                expected = [0]*p
                if m == 0:
                    expected[0] = 1
                else:
                    expected[(A*m) % p] += 1
                    expected[(-A*m) % p] += 1
                assert primitive == expected
                checks += 1
        inert = [int(m % 2 == 0) for m in range(11)]
        assert [inert[m]-(inert[m-2] if m >= 2 else 0) for m in range(11)] == [1]+[0]*10

    def mobius_pair(e, f):
        return (-1)**(e+f) if e <= 1 and f <= 1 else 0

    for e in range(9):
        for f in range(9):
            value = sum(mobius_pair(e-k, f-k) for k in range(min(e, f)+1))
            expected = 1 if e == f == 0 else 2 if e == f else -1 if abs(e-f) == 1 else 0
            assert value == expected
    # This explicitly prevents replacing the primitive inverse by a restricted mu.
    assert sum(mobius_pair(1-k, 1-k) for k in range(2)) == 2
    return {"split_local_group_ring_coefficients_checked": checks,
            "local_degree_checked_through": 10, "inverse_exponent_pairs_checked": 81,
            "primitive_inverse_supported_only_on_primitive_ideals": False,
            "common_factor_exponent_in_detector_quotient": (36+36-36-36)}


def zeta_factor_bounds():
    records = []
    for p in (7, 13, 37, 67, 631, 89209):
        h = (p-1)//2
        ds = [int(f) for f in divisors(h)]
        # Rational upper bound for B_p(2): zeta(2f)<=1+1/(2f-1).
        # Replacing p^(-2f) by p^(-16) for f>8 safely bounds tiny tails
        # without constructing or serializing enormous exact denominators.
        bound = sum(Q(int(totient(f)), f)*
                    (Q(1, (p-1)**2)+Q(1, p**(2*min(f, 8)))*(1+Q(1, 2*f-1)))
                    for f in ds)*Q(2*h, 1-Q(1, (p-1)**2))
        coarse = Q(2*h*len(ds), 1-Q(1, (p-1)**2))*(Q(1, (p-1)**2)+Q(2, p*p))
        assert 0 < bound <= coarse
        # Complete Euler prefix over real-subfield prime ideals of norm <=1000.
        prefix = Q(1)
        prime_ideals = 0
        for ell in primerange(2, 1001):
            ell = int(ell)
            if ell == p:
                continue
            f = next(f for f in ds if pow(ell, f, p) in (1, p-1))
            assert (pow(ell, f, p) in (1, p-1))
            # Avoid constructing huge integer powers that cannot enter the prefix.
            if f > (1000).bit_length():
                continue
            q = ell**f
            assert q >= p-1
            if q > 1000:
                continue
            prefix *= Q(q*q, q*q-1)**(h//f)
            prime_ideals += h//f
        assert bound < 1
        # exp(bound)<=1/(1-bound); no floating-point logarithms are needed.
        assert 1 <= prefix <= 1/(1-bound)
        records.append({"p": p, "u": 2, "B_rational_upper": str(bound),
                        "large_f_tail_upper_exponent_cap": 8,
                        "coarse_B_rational_upper": str(coarse),
                        "complete_Euler_prefix_norm": 1000,
                        "prefix_prime_ideals": prime_ideals,
                        "prefix_between_1_and_1_over_1_minus_B": True})
    return records


def actual_ideal_enumeration():
    p, j, X, n = 37, 32, 100000, 36
    assert gcd(j-1, n) == 1  # both actual Artin actions are faithful
    ds = [int(f) for f in divisors(n)]
    orders = {a: next(f for f in ds if pow(a, f, p) == 1) for a in range(1, p)}
    prime_ideals = []
    split_samples = []
    for ell in primerange(2, X+1):
        ell = int(ell)
        if ell == p:
            continue
        f = orders[ell % p]
        if f > X.bit_length():
            continue
        q = ell**f
        if q > X:
            continue
        if f == 1:
            xi = pow(int(primitive_root(ell)), (ell-1)//p, ell)
            A, B = [v[1] for v in circular_symbols(p, ell, xi, [-j, -2])]
            split_samples.append({"ell": ell, "xi": xi, "D_j": A, "D_2": B})
            for b in range(1, p):
                prime_ideals.append((q, A*pow(b, j-1, p) % p, B*b % p,
                                     ell, b, f))
        else:
            # A nontrivial Delta element has zero power sum in both faithful
            # coordinates; hence its f-th power has Artin vector (0,0).
            assert f == 2  # exhaustive norm bound: only ell=73 occurs here
            for label in range(n//f):
                prime_ideals.append((q, 0, 0, ell, label, f))
    prime_ideals.sort()
    assert len(split_samples) == 264 and len(prime_ideals) == 9522
    assert prime_ideals[0][0] == 149 and 149**3 > X
    lookup = {(row[3], row[4]): i for i, row in enumerate(prime_ideals)}
    conjugate = {i: lookup[row[3], (-row[4] % p) if row[-1] == 1 else row[4]]
                 for i, row in enumerate(prime_ideals)}
    assert all(conjugate[conjugate[i]] == i for i in conjugate)

    ideals = [((), 1, 0, 0)]
    for i, row in enumerate(prime_ideals):
        ideals.append(((i,), row[0], row[1], row[2]))
    for i, left in enumerate(prime_ideals):
        if left[0]**2 > X:
            break
        for k in range(i, len(prime_ideals)):
            right = prime_ideals[k]
            norm = left[0]*right[0]
            if norm > X:
                break
            ideals.append(((i, k), norm, (left[1]+right[1]) % p,
                           (left[2]+right[2]) % p))
    assert len(ideals) == 13447
    all_keys = {row[0] for row in ideals}
    full_hist, primitive_hist, mu_hist, norm_hist = (Counter() for _ in range(4))
    full_by_norm, primitive_by_norm, norm_by_norm = (Counter() for _ in range(3))
    primitive_count = 0
    factorization_checks = 0
    for key, norm, x, y in ideals:
        counts = Counter(key)
        extracted = Counter()
        for i in key:
            partner = conjugate[i]
            if partner == i:
                extracted[i] = counts[i]
            else:
                m = min(counts[i], counts[partner])
                if m:
                    extracted[i] = extracted[partner] = m
        remainder = counts-extracted
        primitive_key = tuple(sorted(remainder.elements()))
        norm_key = tuple(sorted(extracted.elements()))
        assert primitive_key in all_keys and norm_key in all_keys
        norm_factor = 1
        fx = fy = 0
        for i in norm_key:
            norm_factor *= prime_ideals[i][0]
            fx += prime_ideals[i][1]
            fy += prime_ideals[i][2]
        assert fx % p == fy % p == 0
        assert isqrt(norm_factor)**2 == norm_factor
        primitive_norm = 1
        for i in primitive_key:
            primitive_norm *= prime_ideals[i][0]
            assert conjugate[i] != i and conjugate[i] not in primitive_key
        assert norm_factor*primitive_norm == norm
        factorization_checks += 1

        full_hist[x, y] += 1
        full_by_norm[norm, x, y] += 1
        mu = (-1)**len(key) if len(set(key)) == len(key) else 0
        mu_hist[x, y] += mu
        if not norm_key:
            primitive_count += 1
            primitive_hist[x, y] += 1
            primitive_by_norm[norm, x, y] += 1
        if not primitive_key:
            norm_hist[norm] += 1
            norm_by_norm[norm] += 1
            assert mu != 0
    assert primitive_count == 13393
    assert dict(norm_hist) == {1: 1, 5329: 18, 22201: 18, 49729: 18}
    first_nontrivial_norm_factor = min(q for q in norm_hist if q > 1)
    assert first_nontrivial_norm_factor >= (p-1)**2
    assert {k: v for k, v in full_by_norm.items() if k[0] < first_nontrivial_norm_factor} == {
        k: v for k, v in primitive_by_norm.items() if k[0] < first_nontrivial_norm_factor}
    assert full_hist[0, 0] == 55 and primitive_hist[0, 0] == 1
    assert max(full_hist.values()) == 55 and max(primitive_hist.values()) == 17
    convolution = Counter()
    for norm_factor, multiplicity in norm_by_norm.items():
        for (norm, x, y), count in primitive_by_norm.items():
            if norm_factor*norm <= X:
                convolution[norm_factor*norm, x, y] += multiplicity*count
    assert convolution == full_by_norm
    energies = {}
    for label, C in (("all_ideals", full_hist), ("primitive_ideals", primitive_hist),
                     ("Mobius_weighted_ideals", mu_hist)):
        energies[label] = str(exact_average(C, p))
    assert exact_average(Counter({(0, 0): 55}), p) == 55**2
    return {"p": p, "j": j, "norm_bound": X, "smallest_prime_ideal_norm": 149,
            "prime_ideals": len(prime_ideals), "all_integral_ideals": len(ideals),
            "primitive_integral_ideals": primitive_count,
            "unique_factorizations_checked": factorization_checks,
            "complete_norm_and_Artin_coefficient_convolution_checked": True,
            "first_nontrivial_extended_ideal_norm": first_nontrivial_norm_factor,
            "original_primitive_coefficients_agree_below_first_extended_norm": True,
            "nontrivial_extended_ideal_norm_counts":
                {str(q): a for q, a in norm_hist.items() if q != 1},
            "Artin_zero_class_before_after": [full_hist[0, 0], primitive_hist[0, 0]],
            "max_Artin_class_occupancy_before_after":
                [max(full_hist.values()), max(primitive_hist.values())],
            "exact_cyclotomic_mean_squares": energies,
            "first_split_prime_symbol_samples": split_samples[:4],
            "nonfullysplit_prime_ideal_coordinates":
                "Forced zero by both faithful Artin actions; no extension field constructed.",
            "bound_used_as_algebraic_descent_prime_window": False}


def recent_scope_and_budget():
    # Isolate the reported algebraic boundary using rational squaring only.
    lo = Q(873381966613207519929, 10**21)
    hi = lo+Q(1, 10**21)
    assert 777-852*lo > 0 and 777-852*hi > 0
    assert (777-852*lo)**2 > 1081 > (777-852*hi)**2
    assert Q(2, 3) < lo < hi < Q(7, 8)
    # Exact height-exponent excess over the missing A=7/3 target.
    sigma, tau, A = Q(4, 5), Q(1, 100), Q(7, 3)
    height_models = []
    for p in (37, 631, 89209):
        supplied_height_only = tau*(1+Q(p-1)*(1-sigma)/(3-2*sigma))
        target_total_power = A*(1+tau)*(1-sigma)
        height_models.append({"p": p, "sigma": str(sigma), "tau": str(tau),
                              "height_only_p_exponent": str(supplied_height_only),
                              "target_total_p_exponent": str(target_total_power)})
    assert Q(height_models[-1]["height_only_p_exponent"]) > Q(
        height_models[-1]["target_total_p_exponent"])
    return {"fixed_order_large_sieve": {
                "url": "https://arxiv.org/html/2610.04045v1",
                "checked_parts": ["Theorem 1.1", "introductory footnote fixing m,K,S",
                                  "Section 2.3", "Corollary 1.5"],
                "uniform_varying_p_unit_sector_density_inferred": False,
                "height_exponent_comparisons": height_models},
            "reported_new_zero_free_boundary": {
                "url": "https://hexagonmath.org/pdf/2611.00082v1",
                "landing_page": "https://hexagonmath.org/2611.00082v1",
                "formula": "(777-sqrt(1081))/852",
                "rational_interval": [str(lo), str(hi)],
                "greater_than_two_thirds": True,
                "whole_preprint_reproved_or_Lean_build_run": False}}


def main():
    report = {
        "formal_exact_ideal_averages": formal_ideal_averages(),
        "primitive_local_factors_and_inverse": local_primitive_factors(),
        "uniform_zeta_factor_rational_controls": zeta_factor_bounds(),
        "actual_complete_ideal_family": actual_ideal_enumeration(),
        "recent_primary_source_scope": recent_scope_and_budget(),
        "uniform_small_primitive_occupancy_bound_proved": False,
        "weighted_Hecke_zero_density_proved": False,
        "all_exponent_finite_window_detection_proved": False,
        "new_unconditional_exponents_proved": [],
        "full_FLT_proved": False,
    }
    sources = ["PRIMITIVE_IDEAL_FACTORIZATION_AND_UNIT_TWIST_SIEVE.md",
               "verify_primitive_ideal_unit_sieve.py",
               "POSITIVE_EULER_QUOTIENT_AND_MIXED_TRACE_GRAM.md",
               "KUMMER_TWIST_DENSITY_AND_CUBIC_DETECTOR_BRIDGE.md",
               "AUXILIARY_CHARACTER_COVERAGE.md",
               "ODD_RESIDUE_GENERAL_IDEAL_DESCENT.md",
               "verify_second_case_sparse_dilation_seed.py",
               "verify_second_case_involution_descent.py",
               "verify_second_case_reduced_wendt_seed.py"]
    report["source_sha256"] = {file: sha256((ROOT/file).read_bytes()).hexdigest()
                              for file in sources}
    (ROOT/"primitive_ideal_unit_sieve_checks.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    actual = report["actual_complete_ideal_family"]
    print(json.dumps({"all_integral_ideals": actual["all_integral_ideals"],
                      "primitive_ideals": actual["primitive_integral_ideals"],
                      "Artin_zero_class_before_after": actual["Artin_zero_class_before_after"],
                      "max_occupancy_before_after": actual["max_Artin_class_occupancy_before_after"],
                      "weighted_Hecke_zero_density_proved": False,
                      "full_FLT_proved": False}))


if __name__ == "__main__":
    main()

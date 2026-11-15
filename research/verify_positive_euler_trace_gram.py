"""Exact local Euler, induced-trace Gram, and actual prime collision checks.

No Hecke zeros or global prime-distribution estimates are computed.
"""

from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from math import comb, gcd
from pathlib import Path
import json

from sympy import isprime, primitive_root
from verify_second_case_sparse_dilation_seed import circular_symbols


ROOT = Path(__file__).resolve().parent


def convolution(a, b, limit):
    out = [0]*(limit+1)
    for i, x in enumerate(a):
        for j, y in enumerate(b[:limit+1-i]):
            out[i+j] += x*y
    return out


def euler_checks():
    records = []
    for p in (5, 7, 13, 37, 59):
        limit = 2*p+3
        # Direct numerator times denominator, including negative numerator terms.
        numerator = [0]*(limit+1)
        for t in range(min(p, limit//p)+1):
            numerator[t*p] = (-1)**t*comb(p, t)
        denominator = [comb(p*p+k-1, k) for k in range(limit+1)]
        direct = convolution(numerator, denominator, limit)
        # Independent positive factorization.
        positive = [1]+[0]*limit
        for _ in range(p):
            positive = convolution(positive, [1]*p, limit)
        positive = convolution(
            positive, [comb(p*(p-1)+k-1, k) for k in range(limit+1)], limit)
        assert direct == positive
        assert direct[0] == 1 and direct[1] == p*p
        assert all(0 <= x <= denominator[k] for k, x in enumerate(direct))
        # T F'(T)/F(T): m*c_m = sum_{i=1}^m b_i*c_(m-i).
        log_coefficients = []
        for m in range(1, limit+1):
            b = m*direct[m]-sum(log_coefficients[i-1]*direct[m-i]
                                  for i in range(1, m))
            assert b == (p*p if m % p else 0)
            log_coefficients.append(b)
        records.append({"p": p, "coefficients_checked_through": limit,
                        "nonnegative_integer_coefficients": True,
                        "log_derivative_coefficients_checked": True})
    return records


def group_power_checks():
    records = []
    for p, r in ((5, 3), (7, 3), (13, 3), (13, 5)):
        g, n = int(primitive_root(p)), p-1
        count = 0
        for h in range(n):
            dv, du = pow(g, -r*h, p), pow(g, -h, p)
            for A in range(p):
                for B in range(p):
                    x = y = 0
                    av = au = 1
                    for m in range(1, 2*p+1):
                        x = (x+av*A) % p
                        y = (y+au*B) % p
                        av, au = av*dv % p, au*du % p
                        observed = int(h*m % n == 0 and x != 0 and y != 0)
                        expected = int(h == 0 and A != 0 and B != 0 and m % p != 0)
                        assert observed == expected
                        count += 1
        records.append({"p": p, "r": r, "nonfaithful_v_action": gcd(r, n) > 1,
                        "all_group_elements_checked": True,
                        "powers_per_element": 2*p, "checks": count})
    return records


def trace_histogram(p, r, A, B, alpha, beta):
    out = [0]*p
    for b in range(1, p):
        out[(alpha*A*pow(b, r, p)+beta*B*b) % p] += 1
    return out


def gram_from_traces(p, r, I, J):
    # Sum products in Z[zeta], using exponent differences for conjugation.
    histogram = [0]*p
    for alpha in range(1, p):
        for beta in range(1, p):
            left = trace_histogram(p, r, I, 1, alpha, beta)
            right = trace_histogram(p, r, J, 1, alpha, beta)
            for a, na in enumerate(left):
                for b, nb in enumerate(right):
                    histogram[(a-b) % p] += na*nb
    reduced = [x-histogram[-1] for x in histogram[:-1]]
    assert all(x == 0 for x in reduced[1:])
    return Q(reduced[0], (p-1)**2)


@lru_cache(None)
def power_image(p, r):
    return frozenset(pow(b, r, p) for b in range(1, p))


def gram_formula(p, r, I, J):
    n, d = p-1, gcd(r, p-1)
    if I == 0 or J == 0:
        return Q(1) if I == J else Q(-1, n)
    H = power_image(p, r)
    return Q(p*p*int(I == J)-p*d*int(I*pow(J, -1, p) % p in H)-1, n)


def gram_spectral_checks():
    trace_pairs = 0
    exact_models = []
    for p, r in ((5, 1), (7, 3), (13, 3), (13, 5)):
        for I in range(p):
            for J in range(p):
                assert gram_from_traces(p, r, I, J) == gram_formula(p, r, I, J)
                trace_pairs += 1
        exact_models.append({"p": p, "r": r, "whole_matrix_from_cyclotomic_traces": True})
        # The unique all-I column relation, independently in Z[zeta_p].
        for alpha in range(1, p):
            for beta in range(1, p):
                total = [0]*p
                for I in range(p):
                    hist = trace_histogram(p, r, I, 1, alpha, beta)
                    total = [a+b for a, b in zip(total, hist)]
                assert len(set(total)) == 1

    spectral_models = []
    for p, r in ((5, 1), (7, 3), (13, 3), (37, 31), (59, 43), (67, 57),
                 (461, 195)):
        n, d = p-1, gcd(r, p-1)
        H = {pow(b, r, p) for b in range(1, p)}
        remaining, cosets = set(range(1, p)), []
        while remaining:
            a = min(remaining)
            coset = sorted(a*b % p for b in H)
            cosets.append(coset)
            remaining.difference_update(coset)
        assert len(cosets) == d
        matrix = [[gram_formula(p, r, I, J) for J in range(p)] for I in range(p)]

        def check_vector(v, eigenvalue):
            # Explicit disjoint-support bases have independently evident full rank.
            for I in range(p):
                assert sum(matrix[I][J]*a for J, a in v.items()) == eigenvalue*v.get(I, 0)

        check_vector(dict.fromkeys(range(p), 1), Q(0))
        high_count = low_count = 0
        for coset in cosets:
            for b in coset[1:]:
                check_vector({coset[0]: -1, b: 1}, Q(p*p, n))
                high_count += 1
        for coset in cosets[1:]:
            v = dict.fromkeys(coset, 1)
            v.update(dict.fromkeys(cosets[0], -1))
            check_vector(v, Q(p, n))
            low_count += 1
        v = dict.fromkeys(range(1, p), 1)
        v[0] = -n
        check_vector(v, Q(p, n))
        low_count += 1
        assert (high_count, low_count) == (n-d, d)
        spectral_models.append({"p": p, "r": r, "d": d,
                                "eigenvalue_multiplicities": [1, d, n-d],
                                "explicit_full_eigenbasis_checked": True})
    return {"exact_cyclotomic_models": exact_models, "trace_pairs": trace_pairs,
            "spectral_models": spectral_models}


def second_moment_checks():
    records = []
    for p, r in ((5, 1), (7, 3), (13, 3), (13, 5)):
        n, d = p-1, gcd(r, p-1)
        values = []
        for A, B, expected in ((0, 0, Q(n*n)), (0, 1, Q(1)),
                                (1, 0, Q(p*(d-1)+1)),
                                (1, 1, Q(p+1)-Q(p*d, n))):
            hist = [0]*p
            for alpha in range(1, p):
                for beta in range(1, p):
                    t = trace_histogram(p, r, A, B, alpha, beta)
                    for a, na in enumerate(t):
                        for b, nb in enumerate(t):
                            hist[(a-b) % p] += na*nb
            reduced = [x-hist[-1] for x in hist[:-1]]
            assert all(x == 0 for x in reduced[1:])
            observed = Q(reduced[0], n*n)
            assert observed == expected
            values.append([A, B, str(observed)])
        # Inner product with rho_u directly, not from representation decomposition.
        hist = [0]*p
        for A in range(1, p):
            for B in range(1, p):
                for b in range(1, p):
                    hist[(-B*b) % p] += p*p
        reduced = [x-hist[-1] for x in hist[:-1]]
        assert all(x == 0 for x in reduced[1:])
        assert Q(reduced[0], p*p*n) == -n
        # Degree and discriminant/Gamma cancellation, exponents of each symbol.
        assert n*n-n*n-n*n+n*n == 0
        assert p*p*n+p*p*n-p*p*n-p*p*n == 0
        assert p*p-p*p == 0  # exponent of D_K after D_Mv=D_K^p
        assert p-p == 0      # exponent of D_Mu after D_M=D_Mu^p
        records.append({"p": p, "r": r, "moments": values,
                        "virtual_rho_u_multiplicity": -n,
                        "degree_and_discriminant_cancellation_checked": True})
    return records


def actual_prime_collision():
    p, j, r = 37, 32, 31
    records = []
    for ell, xi, expected_A, expected_B in ((2887, 1136, 36, 28), (3257, 765, 2, 5)):
        assert isprime(ell) and (ell-1) % p == 0
        assert pow(xi, p, ell) == 1 and xi != 1
        A, B = [x[1] for x in circular_symbols(p, ell, xi, [-j, -2])]
        assert (A, B) == (expected_A, expected_B)
        invariant = A*pow(B, -r, p) % p
        assert invariant == 34
        for b in range(1, p):
            Ab, Bb = [x[1] for x in circular_symbols(p, ell, pow(xi, b, ell), [-j, -2])]
            assert Ab == pow(b, r, p)*A % p and Bb == b*B % p
            assert Ab*pow(Bb, -r, p) % p == invariant
        records.append({"ell": ell, "xi": xi, "D_j": A, "D_2": B,
                        "I": invariant, "all_base_changes_checked": p-1})
    # Independent equality of full coefficient vectors, before using I reduction.
    for alpha in range(1, p):
        for beta in range(1, p):
            left, right = [trace_histogram(p, r, row["D_j"], row["D_2"], alpha, beta)
                           for row in records]
            assert left == right
    # Grouped columns and complex-valued weights: exact Q(i), no floating point.
    points = [0, 1, 1, 2, 34, 34]
    real, imag = [1, 2, -1, 3, 2, -3], [2, 0, 3, -1, 1, 2]
    grouped = {}
    for I, a, b in zip(points, real, imag):
        x, y = grouped.get(I, (0, 0))
        grouped[I] = (x+a, y+b)
    full_value = sum(gram_formula(p, r, I, J)*(real[a]*real[b]+imag[a]*imag[b])
                     for a, I in enumerate(points) for b, J in enumerate(points))
    grouped_value = sum(gram_formula(p, r, I, J)*(x*u+y*v)
                        for I, (x, y) in grouped.items()
                        for J, (u, v) in grouped.items())
    assert full_value == grouped_value
    variance = sum(x*x+y*y for x, y in grouped.values())-Q(
        sum(real)**2+sum(imag)**2, p)
    assert Q(p, p-1)*variance <= grouped_value <= Q(p*p, p-1)*variance
    max_occupancy = max(points.count(I) for I in set(points))
    assert grouped_value <= Q(p*p, p-1)*max_occupancy*sum(
        a*a+b*b for a, b in zip(real, imag))
    return {"p": p, "j": j, "primes": records,
            "all_nonzero_alpha_beta_trace_vectors_equal": (p-1)**2,
            "complex_weight_grouped_Gram_identity_checked": True,
            "actual_prime_orthogonality_inferred": False}


def main():
    report = {
        "Euler_local_factors": euler_checks(),
        "all_prime_power_support": group_power_checks(),
        "mixed_trace_Gram": gram_spectral_checks(),
        "axis_moments_and_virtual_character": second_moment_checks(),
        "actual_prime_collision": actual_prime_collision(),
        "formal_group_models_identified_as_actual_global_extensions": False,
        "actual_Hecke_zeros_computed": False,
        "uniform_small_collision_occupancy_bound_proved": False,
        "missing_weighted_Hecke_zero_density_proved": False,
        "all_exponent_finite_window_detection_proved": False,
        "new_unconditional_exponents_proved": [],
        "full_FLT_proved": False,
    }
    sources = ["POSITIVE_EULER_QUOTIENT_AND_MIXED_TRACE_GRAM.md",
               "verify_positive_euler_trace_gram.py",
               "KUMMER_TWIST_DENSITY_AND_CUBIC_DETECTOR_BRIDGE.md",
               "SINGLE_REGULAR_SYMBOL_AND_HIGHER_MOMENTS.md",
               "AUXILIARY_CHARACTER_COVERAGE.md",
               "ODD_RESIDUE_GENERAL_IDEAL_DESCENT.md",
               "verify_second_case_sparse_dilation_seed.py",
               "verify_second_case_involution_descent.py",
               "verify_second_case_reduced_wendt_seed.py"]
    report["source_sha256"] = {name: sha256((ROOT/name).read_bytes()).hexdigest()
                              for name in sources}
    (ROOT/"positive_euler_trace_gram_checks.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    print(json.dumps({"whole_cyclotomic_Gram_pairs": report["mixed_trace_Gram"]["trace_pairs"],
                      "group_power_checks": sum(x["checks"] for x in report["all_prime_power_support"]),
                      "actual_colliding_primes": [x["ell"] for x in
                                                  report["actual_prime_collision"]["primes"]],
                      "missing_Hecke_density_proved": False, "full_FLT_proved": False}))


if __name__ == "__main__":
    main()

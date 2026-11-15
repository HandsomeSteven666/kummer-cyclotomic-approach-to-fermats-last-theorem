"""Target kernels, high regular units, tame conductor arithmetic, actual symbols.

The companion manuscript supplies the general proofs. Finite scans do not prove
all-prime finite-window detection or compute analytically continued L-functions.
"""

from collections import Counter
from hashlib import sha256
import json
from math import factorial, gcd, isqrt
from pathlib import Path

from flint import fmpz_mod_poly_ctx
from sympy import divisors, factorint, isprime, n_order, primerange, primitive_root

from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_sparse_dilation_seed import circular_symbols


ROOT = Path(__file__).resolve().parent


def optimal_kernel(d, q):
    if d % q:
        return d
    d_factors = factorint(d)
    removed = min(int(ell)**(int(d_factors[ell])-int(v)+1)
                  for ell, v in factorint(q).items())
    return d//removed


def choose(p, J, j):
    n = p-1
    d, q = gcd(n, j-1), int(n_order(2, p))
    e = optimal_kernel(d, q)
    a = n//e
    pair_sums = {(x+y) % n for x in J for y in J}
    candidates = []
    for m in range(1, a, 2):
        k = p-m*e
        if not 2 <= k <= p-3:
            continue
        if 2*k % n in pair_sums or pow(2, k, p) == 2:
            continue
        assert k not in J and gcd(d, k-1) == e
        candidates.append((m, k))
        break
    bound = 4*len(J)*(len(J)+1)+7
    if a > bound:
        assert candidates
        # Check the actual guaranteed interval, independently of m=1.
        guaranteed = [m for m in range(3, bound+1, 2)
                      if 2*(p-m*e) % n not in pair_sums
                      and pow(2, p-m*e, p) != 2]
        assert guaranteed and all(2 <= p-m*e <= p-3 for m in guaranteed)
    return {"j": j, "d": d, "q": q, "e": e, "a": a,
            "sufficient_bound_M": bound, "a_exceeds_bound": a > bound,
            "selected": list(candidates[0]) if candidates else None}


def all_kernel_models():
    model_count = character_count = 0
    for p in primerange(7, 1001):
        n, q = p-1, int(n_order(2, p))
        for d in divisors(n):
            d = int(d)
            if d % 2 == 0:
                continue
            e = optimal_kernel(d, q)
            assert e == max(int(z) for z in divisors(d) if int(z) % q)
            # Include the complete even character group, including weight 0.
            observed = []
            for k in range(0, n, 2):
                if pow(2, k, p) != 2:
                    observed.append(gcd(d, k-1))
                    assert observed[-1] <= e
                    character_count += 1
            assert max(observed) == e
            model_count += 1
    return {"primes_up_to": 1000, "odd_target_kernel_models": model_count,
            "all_nonblind_even_characters_checked": character_count,
            "kernel_optimum_algebraic_only": True}


def divided_bernoulli_at_quadratic_index(p):
    inverse_factorials = [1]*(p-1)
    for k in range(p-2, 0, -1):
        inverse_factorials[k-1] = k*inverse_factorials[k] % p
    ring = fmpz_mod_poly_ctx(p)
    series = ring(inverse_factorials[1:]).inverse_series_trunc(p-2)
    k = (p+1)//2
    return int(series[k])*factorial(k-1) % p


def reduced_form_class_number(p):
    count = 0
    for a in range(1, isqrt(p//3)+1):
        for b in range(-a, a+1):
            if (b*b+p) % (4*a):
                continue
            c = (b*b+p)//(4*a)
            if c < a or gcd(a, gcd(abs(b), c)) != 1:
                continue
            if (abs(b) == a or a == c) and b < 0:
                continue
            count += 1
    return count


def quadratic_checks(p):
    half, k = (p-1)//2, (p+1)//2
    legendre_sum = sum(b*(1 if pow(b, half, p) == 1 else -1)
                       for b in range(1, p))
    assert legendre_sum < 0 and legendre_sum % p == 0
    H = -legendre_sum//p
    assert H == reduced_form_class_number(p)
    assert 0 < H < p
    assert divided_bernoulli_at_quadratic_index(p) == -H % p
    assert gcd(p-1, k-1) == half and p-k == half
    blind = p % 8 == 7
    assert pow(2, k, p) == (2 if blind else p-2)
    if not blind:
        coefficient = (pow(2, k, p)-2) % p
        assert coefficient*(coefficient+1) % p == 12 % p != 0
        assert coefficient*(coefficient**2-1) % p == -60 % p != 0
    return {"p": p, "k": k, "class_number": H,
            "single_symbol_blind": blind}


def fresh_census():
    prime_count = spectrum_count = target_count = 0
    guaranteed = selected = forced = 0
    failures, rows, quadratic = [], [], []
    selected_m = Counter()
    for p in primerange(7, 10001):
        prime_count += 1
        J = bernoulli_indices(p)
        if p % 4 == 3:
            quad = quadratic_checks(p)
            assert quad["k"] not in J
            quadratic.append(quad)
        if not J:
            continue
        spectrum_count += 1
        for j in J:
            target_count += 1
            data = choose(p, J, j)
            guaranteed += data["a_exceeds_bound"]
            forced += data["e"] != data["d"]
            if data["selected"]:
                selected += 1
                selected_m[data["selected"][0]] += 1
            else:
                failures.append([p, j])
            rows.append({"p": p, "J": J, **data})
    return {"range": [7, 10000], "primes": prime_count,
            "irregular_spectra": spectrum_count, "targets": target_count,
            "targets_under_proved_sufficient_bound": guaranteed,
            "targets_with_selected_square_separated_unit": selected,
            "targets_with_forced_kernel_reduction": forced,
            "selected_m_histogram": dict(sorted(selected_m.items())),
            "finite_selection_failures": failures, "all_target_rows": rows,
            "quadratic_class_number_checks": len(quadratic),
            "quadratic_nonblind_branch": sum(not x["single_symbol_blind"] for x in quadratic),
            "quadratic_blind_branch": sum(x["single_symbol_blind"] for x in quadratic),
            "maximum_quadratic_class_number": max(x["class_number"] for x in quadratic),
            "quadratic_rows": quadratic}


def actual_examples():
    examples = []
    for p, j, ell, xi in (
        (37, 32, 149, 16), (67, 58, 269, 16),
        (631, 80, 6311, 1200), (631, 226, 6311, 1200),
        (89209, 44606, 238747370431, 69856619807),
    ):
        assert isprime(p) and isprime(ell)
        J = bernoulli_indices(p)
        data = choose(p, J, j)
        m, k = data["selected"]
        assert j in J and k not in J
        assert xi != 1 and pow(xi, p, ell) == 1
        assert (ell-1) % p == 0
        E = (ell-1)//p
        assert 108*E < p*p
        values = circular_symbols(p, ell, xi, [-j, -k])
        assert all(symbol != 1 and digit != 0 for symbol, digit in values)
        e, a, n = data["e"], data["a"], p-1
        assert e*(a+m) == n+e*m
        assert (a-1)+(e-1)*a == n-1
        assert 2*k % n not in {(x+y) % n for x in J for y in J}
        examples.append({"p": p, "full_fresh_J": J, **data,
            "ell": ell, "xi": xi, "auxiliary_E": E,
            "raw_symbols_and_digits": [list(x) for x in values],
            "unit_multiplier_2_to_k": pow(2, k, p),
            "K_local_conductor_exponent": m*e+1,
            "subfield_local_conductor_exponent": m+1,
            "subfield_induced_degree": a,
            "each_subfield_induced_conductor_p_exponent": a+m,
            "number_of_tame_twists": e,
            "K_induced_conductor_p_exponent": n+e*m,
            "fixed_unit_2_K_conductor_p_exponent": 2*p-3,
            "new_full_FLT_exponent_claim": False})
    obstruction = next(x for x in examples if x["p"] == 631 and x["j"] == 226)
    assert obstruction["d"] == obstruction["q"] == 45
    assert obstruction["e"] == 15 and obstruction["a"] == 42
    assert obstruction["each_subfield_induced_conductor_p_exponent"] == 43
    assert obstruction["K_induced_conductor_p_exponent"] == 645
    for k in range(2, 630, 2):
        if (k-1) % 45 == 0:
            assert pow(2, k, 631) == 2
    return examples


def tame_twist_euler_models():
    """Compare complete det(1-T Frobenius), not just its first trace."""
    rows = []
    for p, j, k, e in ((7, 4, 4, 3), (11, 6, 6, 5),
                       (13, 4, 10, 3), (19, 4, 16, 3), (31, 16, 16, 15)):
        n, a = p-1, (p-1)//e
        assert gcd(n, gcd(j-1, k-1)) % e == 0
        # An exact coefficient field containing both needed roots of unity.
        coefficient_prime = p*e+1
        while not isprime(coefficient_prime):
            coefficient_prime += p*e
        generator = int(primitive_root(coefficient_prime))
        root = pow(generator, (coefficient_prime-1)//(p*e), coefficient_prime)
        zeta, tame_root = pow(root, e, coefficient_prime), pow(root, p, coefficient_prime)
        g = int(primitive_root(p))
        ring = fmpz_mod_poly_ctx(coefficient_prime)

        def euler_polynomial(size, twist, t, x, y, alpha, beta):
            result = ring([1])
            seen = set()
            for start in range(size):
                if start in seen:
                    continue
                b, coefficient, length = start, 1, 0
                while b not in seen:
                    seen.add(b)
                    c = (b+t) % size
                    power = (alpha*x*pow(g, (j-1)*c, p)
                             + beta*y*pow(g, (k-1)*c, p)) % p
                    value = pow(zeta, power, coefficient_prime)
                    if size == a:
                        wrap = (b+t-c)//a
                        value = value*pow(tame_root, twist*wrap, coefficient_prime)
                    coefficient = coefficient*value % coefficient_prime
                    length += 1
                    b = c
                assert b == start
                result *= ring([1]+[0]*(length-1)+[-coefficient])
            return result

        checked = missing_twist_controls = 0
        for t in range(n):
            for x, y in ((0, 0), (1, 0), (0, 1), (1, 1), (2, p-1)):
                for alpha, beta in ((1, 0), (0, 1), (1, 1)):
                    full = euler_polynomial(n, 0, t, x, y, alpha, beta)
                    product = ring([1])
                    for twist in range(e):
                        product *= euler_polynomial(a, twist, t, x, y, alpha, beta)
                    assert full == product
                    if full != euler_polynomial(a, 0, t, x, y, alpha, beta):
                        missing_twist_controls += 1
                    checked += 1
        assert missing_twist_controls > 0
        rows.append({"p_group_model": p, "j": j, "k": k, "e": e, "a": a,
                     "coefficient_field_prime": coefficient_prime,
                     "all_frobenius_multipliers_tested": n,
                     "complete_Euler_polynomial_equalities": checked,
                     "omitting_tame_twists_detected": missing_twist_controls,
                     "actual_number_field_existence_claimed": False})
    return rows


def main():
    census = fresh_census()
    report = {
        "finite_group_kernel_controls": all_kernel_models(),
        "fresh_census": census,
        "actual_adapted_units_and_conductors": actual_examples(),
        "complete_local_Euler_factorization_models": tame_twist_euler_models(),
        "general_theorem_in_companion_manuscript": True,
        "target_unramified_line_existence_inferred_from_J_alone": False,
        "factorization_tame_twists_dropped": False,
        "factorization_gives_free_inverse_e_log_mass_gain": False,
        "uniform_actual_Hecke_positive_log_mass_bound_proved": False,
        "all_exponent_finite_window_detection_proved": False,
        "new_unconditional_exponents_proved": [],
        "full_FLT_proved": False,
    }
    sources = ["TARGET_ADAPTED_REGULAR_UNITS_AND_TAME_DESCENT.md",
               "verify_target_adapted_units.py",
               "SINGLE_REGULAR_SYMBOL_AND_HIGHER_MOMENTS.md",
               "STRIP_LOGARITHMIC_MASS_AND_UNIT_EULER_FACTORS.md",
               "KUMMER_TWIST_DENSITY_AND_CUBIC_DETECTOR_BRIDGE.md",
               "SECOND_CASE_ACTION_KERNEL_DETECTION.md",
               "AUXILIARY_CHARACTER_COVERAGE.md",
               "verify_second_case_involution_descent.py",
               "verify_second_case_sparse_dilation_seed.py"]
    report["source_sha256"] = {name: sha256((ROOT/name).read_bytes()).hexdigest()
                              for name in sources}
    (ROOT/"target_adapted_unit_checks.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    print(json.dumps({key: census[key] for key in (
        "primes", "irregular_spectra", "targets",
        "targets_under_proved_sufficient_bound",
        "targets_with_selected_square_separated_unit",
        "targets_with_forced_kernel_reduction", "selected_m_histogram",
        "finite_selection_failures", "quadratic_class_number_checks",
        "quadratic_nonblind_branch", "quadratic_blind_branch",
        "maximum_quadratic_class_number")}, ensure_ascii=False))
    print(json.dumps({"all_kernel_models": report["finite_group_kernel_controls"],
                      "actual_examples": len(report["actual_adapted_units_and_conductors"]),
                      "full_FLT_proved": False}, ensure_ascii=False))


if __name__ == "__main__":
    main()

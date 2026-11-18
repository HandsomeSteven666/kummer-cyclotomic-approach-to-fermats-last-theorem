"""Primitive odd character blocks: exact norms and aggregate p-class lengths.

No computation here proves FLT or that all low-order blocks vanish.
"""
from hashlib import sha256
from itertools import product
from math import gcd, isqrt
from pathlib import Path
import json

from flint import arb, ctx, fmpz_mat, fmpz_poly
from sympy import Symbol, cyclotomic_poly, factorint, primerange, primitive_root

from verify_second_case_involution_descent import bernoulli_indices

ROOT = Path(__file__).resolve().parent
ORDERS = (2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 36, 42)
Z = Symbol("Z")


def phi_polynomial(a):
    poly = cyclotomic_poly(a, Z).as_poly()
    return fmpz_poly([int(poly.nth(i)) for i in range(poly.degree()+1)])


PHI = {a: phi_polynomial(a) for a in ORDERS}


def valuation(n, p):
    n = abs(int(n))
    assert n
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def norm_by_matrix(poly, modulus):
    r = modulus.degree()
    X = fmpz_poly([0, 1])
    columns = [list(poly*X**j % modulus) for j in range(r)]
    rows = [[int(col[i]) if i < len(col) else 0 for col in columns]
            for i in range(r)]
    return int(fmpz_mat(rows).det())


def period_data(p, a):
    assert (p-1) % a == 0
    d = (p-1)//a
    assert d > 1 and d % 2
    assert all(p % q for q in range(2, isqrt(p)+1))
    g = int(primitive_root(p))
    assert all(pow(g, (p-1)//int(q), p) != 1 for q in factorint(p-1))
    sums, x = [0]*a, 1
    for j in range(p-1):
        sums[j % a] += x
        x = x*g % p
    assert x == 1
    assert sum(sums) == p*(p-1)//2
    assert all(s % p == 0 for s in sums)
    assert all(sums[j]+sums[j+a//2] == d*p for j in range(a//2))
    raw = [2*(sums[j]//p)-d for j in range(a//2)]
    B = fmpz_poly(raw) % PHI[a]
    N = int(PHI[a].resultant(B))
    assert N and norm_by_matrix(B, PHI[a]) == N
    eps = int(a & (a-1) == 0)
    two_power = PHI[a].degree()-eps
    assert N % 2**two_power == 0
    T = N//2**two_power
    if eps:
        assert T % 2
    else:
        assert all(int(c) % 2 == 0 for c in B)
    length = valuation(N, p)
    bound = 0 if a == 2 else PHI[a].degree()//2
    assert length <= bound
    # The proved strict real bound is checked exactly on this integer output.
    assert abs(T) < p**(bound+1)

    precision, modulus = 5, p**5
    teich_g = pow(g, p**(precision-1), modulus)
    assert pow(teich_g, p-1, modulus) == 1
    z = pow(teich_g, d, modulus)
    evaluations = []
    for r in range(1, a):
        if gcd(r, a) != 1:
            continue
        zr = pow(z, r, modulus)
        assert int(PHI[a](zr)) % modulus == 0
        value = int(B(zr)) % modulus
        assert value != 0, (p, a, r)
        v = valuation(value, p)
        evaluations.append({"r": r, "bernoulli_index": 1+d*r,
                            "value_mod_p_fifth": value, "valuation": v})
    assert sum(v["valuation"] for v in evaluations) == length
    zero_indices = sorted(v["bernoulli_index"] for v in evaluations
                          if v["valuation"])
    assert len(zero_indices) <= length
    return {"p": p, "a": a, "kernel_order_d": d,
            "primitive_root": g, "period_sums": sums,
            "bernoulli_coefficients": list(map(int, B)),
            "integer_norm": N, "normalization_power_of_two": two_power,
            "normalized_integer_norm": T, "aggregate_p_class_length": length,
            "proved_uniform_length_bound": bound,
            "all_primitive_p_adic_embeddings": evaluations,
            "zero_embedding_indices": zero_indices,
            "class_group_factors_individually_identified_claimed": False}


def analytic_constants():
    ctx.prec = 256
    out = []
    for r in (2, 4, 6, 8, 10, 12):
        C = 2*(arb(r)/(2*arb.pi()))**r*arb(2-r).exp()
        assert C < 1
        out.append({"phi": r, "maximum_constant": str(C),
                    "strictly_below_one": True})
    # Endpoint r=12 plus convexity proves every r in [2,12].
    assert 2*6**12*10**22 < 31**12*27**10
    failed_extension = 2*(arb(16)/(2*arb.pi()))**16*arb(-14).exp()
    assert failed_extension > 1
    quadratic = arb(2)/arb.pi()
    assert quadratic < 1
    return {"even_phi_constants": out,
            "quadratic_constant": str(quadratic),
            "proof_uses_all_t_not_a_finite_grid": True,
            "phi_sixteen_same_half_length_budget_fails": str(failed_extension),
            "actual_phi_sixteen_class_counterexample_claimed": False}


def exhaustive_small_phi_orders():
    choices = []
    for q in primerange(2, 14):
        factors = [(1, 1)]
        power, phi = q, q-1
        while phi <= 12:
            factors.append((power, phi))
            power *= q
            phi *= q
        choices.append(factors)
    found = []
    checked = 0
    for combination in product(*choices):
        a = phi = 1
        for power, component_phi in combination:
            a *= power
            phi *= component_phi
        checked += 1
        if a % 2 == 0 and phi <= 12:
            found.append(a)
    assert tuple(sorted(found)) == ORDERS
    return {"prime_power_combinations_checked": checked,
            "all_even_orders_with_phi_at_most_twelve": sorted(found),
            "prime_factor_bound_q_minus_one_at_most_twelve": True}


def small_all_blocks():
    rows, regular_count, prime_count = [], 0, 0
    counts = {str(a): 0 for a in ORDERS}
    for p in primerange(5, 10001):
        prime_count += 1
        J = bernoulli_indices(p)
        regular_count += not J
        for a in ORDERS:
            if (p-1) % a or (p-1)//a <= 1 or ((p-1)//a) % 2 == 0:
                continue
            row = period_data(p, a)
            allowed = sorted(j for j in J if (p-1)//gcd(j-1, p-1) == a)
            assert row["zero_embedding_indices"] == allowed, (p, a)
            row["fresh_full_J"] = J
            row["independent_Bernoulli_zero_crosscheck"] = True
            rows.append(row)
            counts[str(a)] += 1
    return {"prime_count_5_to_10000": prime_count,
            "regular_primes": regular_count,
            "applicable_block_counts": counts,
            "all_exact_block_records": rows,
            "nonzero_blocks": [{"p": r["p"], "a": r["a"],
                                "length": r["aggregate_p_class_length"],
                                "indices": r["zero_embedding_indices"]}
                               for r in rows if r["aggregate_p_class_length"]]}


def selected_nonzero_blocks():
    p631 = period_data(631, 14)
    assert p631["bernoulli_coefficients"] == [-4, -8, 2, -8, -10, -4]
    assert p631["integer_norm"] == 64*379*631
    assert p631["aggregate_p_class_length"] == 1
    assert p631["zero_embedding_indices"] == [226]
    assert bernoulli_indices(631) == [80, 226]

    octic = period_data(3664249, 8)
    old = json.loads((ROOT/"second_case_exact_order_checks.json").read_text(
        encoding="utf-8"))
    prior = old["octic_subfield"]
    assert octic["period_sums"] == prior["coset_sums"]
    assert octic["bernoulli_coefficients"] == prior["bernoulli_coefficients"]
    assert octic["integer_norm"]//8 == prior["relative_class_number"]
    assert octic["integer_norm"] == 8*59417*3664249
    assert octic["aggregate_p_class_length"] == 1
    assert octic["zero_embedding_indices"] == [1374094]
    octic["prior_finite_descent_repeated_as_new_coverage"] = False
    return [p631, octic]


def full_field_exception_controls():
    # In the full cyclotomic field, the root-of-unity factor carries p.
    # B_1,chi may have p in its denominator; never call this a class length.
    numerator = fmpz_poly([-2, -4])
    N_numerator = int(PHI[6].resultant(numerator))
    assert N_numerator == 28
    assert valuation(N_numerator, 7)-PHI[6].degree() == -1
    full_field_rows = []
    for p in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 43):
        J = bernoulli_indices(p)
        assert J == ([32] if p == 37 else [])
        full_field_rows.append({"p": p, "full_J": J,
                                "proper_subfield_theorem_applied": False})
    return {"p": 7, "a": 6, "d": 1,
            "B_numerator_coefficients": [-2, -4], "B_denominator": 7,
            "norm_numerator": 4, "norm_denominator": 7,
            "nonintegral_norm_control_retained": True,
            "negative_class_length_claimed": False,
            "full_field_small_exceptions_checked": full_field_rows,
            "all_full_field_exceptions_regular_claimed": False}


def main():
    constants = analytic_constants()
    order_audit = exhaustive_small_phi_orders()
    small = small_all_blocks()
    selected = selected_nonzero_blocks()
    exceptions = full_field_exception_controls()
    sources = [
        "PRIMITIVE_CHARACTER_BLOCKS_AND_CLASS_GROUP_LENGTHS.md",
        "verify_primitive_character_blocks.py",
        "SECOND_CASE_ACTION_KERNEL_DETECTION.md",
        "SECOND_CASE_SUBFIELD_RAY_AND_IDEAL.md",
        "SECOND_CASE_EXACT_ORDER_DETECTION.md",
        "second_case_exact_order_checks.json",
        "verify_second_case_involution_descent.py",
        "FIRST_CASE_SHORT_SUPPORT_AND_GEOMETRIC_SPECTRA.md",
        "TARGET_ADAPTED_REGULAR_UNITS_AND_TAME_DESCENT.md",
    ]
    report = {"analytic_uniform_constants": constants,
              "exhaustive_order_classification": order_audit,
              "all_small_primitive_blocks": small,
              "selected_actual_nonzero_blocks": selected,
              "full_field_exception_control": exceptions,
              "proved_in_companion_manuscript": {
                  "proper_field_Bernoulli_integrality": True,
                  "aggregate_class_length_equals_norm_valuation": True,
                  "normalized_Bernoulli_norm_is_integral": True,
                  "uniform_lengths_for_phi_at_most_twelve": True,
                  "complete_irregular_index_quotas": True,
                  "arbitrary_character_multiplicities_allowed": True},
              "GRH_assumed_for_new_block_bounds": False,
              "Vandiver_assumed_for_new_block_bounds": False,
              "all_low_order_blocks_vanish_claimed": False,
              "all_high_order_targets_controlled": False,
              "new_unconditional_continuous_exponent_range": False,
              "full_FLT_proved": False,
              "source_sha256": {name: sha256((ROOT/name).read_bytes()).hexdigest()
                                for name in sources}}
    (ROOT/"primitive_character_block_checks.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({"all_applicable_blocks":
                          len(small["all_exact_block_records"]),
                      "prime_count": small["prime_count_5_to_10000"],
                      "nonzero_small_blocks": small["nonzero_blocks"],
                      "selected_lengths": [[r["p"], r["a"],
                                             r["aggregate_p_class_length"]]
                                           for r in selected],
                      "full_field_failure_control_retained": True,
                      "full_FLT_proved": False}))


if __name__ == "__main__":
    main()

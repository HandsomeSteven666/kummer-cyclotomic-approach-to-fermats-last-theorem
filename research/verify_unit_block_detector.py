"""Unit-block projection and uniform coarse removal of sparse unit subfamilies.

No actual continued Hecke values or unknown logarithmic mass bound are computed.
"""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
import json
from math import comb, factorial
from pathlib import Path

from sympy import bernoulli, isprime, primerange

from teichmuller_depth_scan import primitive_root
from verify_gaussian_moment_detector import conditional_budgets
from verify_second_case_sparse_dilation_seed import circular_symbols
from verify_split_auxiliary_two_moments import replay as replay_unit_index


ROOT = Path(__file__).resolve().parent


def all_subsets(values):
    return [s for k in range(len(values)+1) for s in combinations(values, k)]


def exact_block_fourier():
    rows = []
    for p, mA, mB in ((3, 2, 2), (5, 1, 2), (7, 1, 1)):
        dims = (1, mA, mB)
        cuts = (0, 1, 1+mA, 1+mA+mB)
        dimension = sum(dims)
        n, sizes = p-1, [p**d-1 for d in dims]
        vectors = list(product(range(p), repeat=dimension))

        def active_blocks(vector):
            return [any(vector[cuts[i]:cuts[i+1]]) for i in range(3)]

        good = [x for x in vectors if all(active_blocks(x))]
        assert len(good) == sizes[0]*sizes[1]*sizes[2]
        for a in vectors:
            coefficients = [0]*p
            for x in good:
                exponent = -sum(u*v for u, v in zip(a, x)) % p
                coefficients[exponent] += 1
            reduced = [v-coefficients[-1] for v in coefficients[:-1]]
            expected = 1
            for active, size in zip(active_blocks(a), sizes):
                expected *= -1 if active else size
            assert reduced == [expected]+[0]*(p-2)
        density = Q(sizes[1]*sizes[2], p**dimension)
        projection_checks = 0
        for zero_flags in product((False, True), repeat=3):
            sums = [size if zero else -1 for size, zero in zip(sizes, zero_flags)]
            projection = Q(0)
            for S in all_subsets((0, 1, 2)):
                trace = Q(n)
                for i in S:
                    trace *= Q(sums[i], sizes[i])
                projection += (-1)**len(S)*trace
            assert density*projection == int(not any(zero_flags))
            projection_checks += 1
        group_masses = {S: Q(0) for S in all_subsets((0, 1, 2))[1:]}
        for a in vectors:
            active = tuple(i for i, flag in enumerate(active_blocks(a)) if flag)
            if not active:
                continue
            denominator = 1
            for i in active:
                denominator *= sizes[i]
            group_masses[active] += Q(1, denominator)
        assert all(value == 1 for value in group_masses.values())
        assert sum(group_masses.values()) == 7
        wrong_scalar_weights = [Q(size, n) for size in sizes]
        assert all(value == 1 if d == 1 else value > 1
                   for value, d in zip(wrong_scalar_weights, dims))
        rows.append({"p_group_model": p, "block_dimensions": dims,
                     "complete_Fourier_coefficients_checked": len(vectors),
                     "good_N_elements": len(good), "density_in_full_group": str(density),
                     "zero_flag_projection_checks": projection_checks,
                     "nonempty_support_groups": 7,
                     "positive_coefficient_total_weight": 7,
                     "wrong_scalar_denominator_block_weights": [str(x) for x in wrong_scalar_weights],
                     "actual_Kummer_field_existence_claimed": False})
    return rows


def local_pair_controls():
    count = pairs = 0
    for p in primerange(13, 158):
        weights = (2, 4, 6, 8)
        assert all(int(bernoulli(k).p) % p != 0 and int(bernoulli(k).q) % p != 0
                   for k in weights)
        assert len({pow(2, k, p) for k in weights}) == 4
        for k in (2, 4):
            for l in (6, 8):
                a, b = (pow(2, k, p)-2) % p, (pow(2, l, p)-2) % p
                assert a != b
                solutions = []
                for delta in range(p):
                    for epsilon in range(p-delta):
                        count += 1
                        if (delta-a*epsilon) % p == (delta-b*epsilon) % p == 0:
                            solutions.append([delta, epsilon])
                assert solutions == [[0, 0]]
                pairs += 1
    assert (pow(2, 6, 31)-2) % 31 == 0
    assert (pow(2, 8, 127)-2) % 127 == 0
    return {"cross_block_pairs": pairs, "position_count_pairs_checked": count,
            "individual_degenerate_coefficients_retained": [[31, 6], [127, 8]],
            "irregular_set_sparsity_or_sumset_condition_used": False}


def mass_and_orbit_controls():
    rows = []
    support_map = {"A": (1, 3), "B": (5, 7),
                   "0A": (7, 1, 3), "0B": (7, 5, 7),
                   "AB": (1, 3, 5, 7), "0AB": (7, 1, 3, 5, 7)}
    for p in (5, 7, 13):
        n, block_size = p-1, p*p-1
        epsilon = Q(2, p+1)
        sparse = 8*epsilon-2*epsilon**2
        dense = 4*(1-epsilon)+2*(1-epsilon)**2
        assert 1+dense+sparse == 7
        assert sparse < Q(16, p+1)
        g = primitive_root(p)
        orbit_rows = []
        for name, exponents in support_map.items():
            dimension = len(exponents)
            seen, orbits = set(), 0
            multipliers = [pow(g, r, p) for r in exponents]
            for start in product(range(1, p), repeat=dimension):
                if start in seen:
                    continue
                vector, orbit = start, set()
                for _ in range(n):
                    assert vector not in orbit
                    orbit.add(vector)
                    vector = tuple(x*y % p for x, y in zip(vector, multipliers))
                assert vector == start and len(orbit) == n
                seen.update(orbit)
                orbits += 1
            assert len(seen) == n**dimension and orbits == n**(dimension-1)
            denominator = (n if "0" in name else 1)*block_size**sum(c in name for c in "AB")
            orbit_weight = Q(n, denominator)
            mass = orbits*orbit_weight
            expected_mass = (1-epsilon)**sum(c in name for c in "AB")
            assert mass == expected_mass
            orbit_rows.append({"active_blocks": name, "all_dense_coefficients": len(seen),
                               "orbits": orbits, "orbit_length": n,
                               "inherited_weight_per_orbit": str(orbit_weight)})
        rows.append({"p_group_model": p, "sparse_weight": str(sparse),
                     "dense_weight": str(dense), "target_weight": 1,
                     "all_nonempty_groups_total_weight": 7, "orbit_rows": orbit_rows})
    # A fixed canonical unit and all its nonzero powers occupy one axis
    # in the A-only group; the target+same-unit family has the same weight.
    for p in primerange(13, 1000):
        n, size = p-1, p*p-1
        assert Q(n, size) == Q(1, p+1)
        assert Q(n*n, n*size) == Q(1, p+1)
    return rows


def bernoulli_growth_controls():
    records = []
    for k in range(2, 81, 2):
        B = bernoulli(k)
        numerator, denominator = abs(int(B.p)), int(B.q)
        assert factorial(k+1) % denominator == 0
        assert abs(Q(int(B.p), denominator)) < factorial(k)
        assert numerator < (k+1)**(2*k+1)
        records.append({"k": k, "numerator_abs": numerator, "denominator": denominator})
    finite = []
    for p in (13, 37, 631, 2003, 4001, 89209):
        m = 1
        while True:
            candidate = m+1
            weights = list(range(2, 4*candidate+1, 2))
            if weights[-1] > p-3:
                break
            if any(abs(int(bernoulli(k).p)) >= p for k in weights):
                break
            if len({pow(2, k, p) for k in weights}) != len(weights):
                break
            m = candidate
        A, B = list(range(2, 2*m+1, 2)), list(range(2*m+2, 4*m+1, 2))
        assert all(abs(int(bernoulli(k).p)) < p for k in A+B)
        assert len({pow(2, k, p) for k in A+B}) == 2*m
        finite.append({"p": p, "m_found_by_explicit_sufficient_checks": m,
                       "A_weights": A, "B_weights": B})
    # Exact proportions; no actual L-values enter these formulas.
    proportions = []
    for p, m, r in ((13, 2, 1), (631, 4, 1), (89209, 4, 1), (631, 8, 2)):
        value = Q(sum(comb(m, j)*(p-1)**j for j in range(1, min(r, m)+1)),
                  p**m-1)
        bound = Q(2*r*m**r*p**r, p**m)
        assert value <= bound
        proportions.append({"p": p, "m": m, "support_at_most": r,
                            "exact_fraction": str(value), "proven_elementary_bound": str(bound)})
    for T in (2, 3, 10, 100):
        L = T+3
        absolute_first_moment = Q(L*L+4*L+8, 2*L+4)
        assert absolute_first_moment <= T+5
    return {"exact_Bernoulli_bound_checks": records,
            "finite_admissible_regular_blocks": finite,
            "finite_support_proportion_checks": proportions,
            "actual_Hecke_mass_inferred_from_finite_arithmetic": False}


def load_checked_report(name):
    raw = (ROOT/name).read_bytes()
    data = json.loads(raw)
    for source, digest in data["source_sha256"].items():
        assert sha256((ROOT/source).read_bytes()).hexdigest() == digest, source
    return data, sha256(raw).hexdigest()


def actual_symbols_and_replayed_example():
    previous, previous_digest = load_checked_report("integer_annihilator_localization_checks.json")
    old631 = next(x for x in previous["actual_weighted_localization_certificates"] if x["p"] == 631)
    assert old631["full_fresh_J"] == [80, 226] and 631-3 not in old631["full_fresh_J"]
    classes = old631["full_R_plus_class_certificate"]
    assert classes["relative_class_number_p_valuation"] == 2
    witness_file = ROOT/"split_auxiliary_unit_index_witnesses.json"
    witnesses = json.loads(witness_file.read_text(encoding="utf-8"))
    witness631 = next(x for x in witnesses if x["p"] == 631)
    index = replay_unit_index([witness631])
    assert index["full_unit_ranks"] == [314]
    rows = []
    for p, ell, xi, J in ((631, 918737, 579630, [80, 226]),
                         (631, 6311, 1200, [80, 226]),
                         (2003, 4007, 25, [60, 600]),
                         (4001, 24007, 10534, [534]),
                         (89209, 892091, 1024, [44606])):
        assert isprime(p) and isprime(ell) and (ell-1) % p == 0
        assert xi != 1 and pow(xi, p, ell) == 1
        weights = [2, 4, 6, 8]+J
        symbols = circular_symbols(p, ell, xi, [-k for k in weights])
        digits = [value[1] for value in symbols]
        assert any(digits[:2]) and any(digits[2:4]) and all(digits[4:])
        pair = next((k, l) for k, d in zip((2, 4), digits[:2])
                    for l, e in zip((6, 8), digits[2:4]) if d and e)
        assert pow(2, pair[0], p) != pow(2, pair[1], p)
        rows.append({"p": p, "ell": ell, "E": (ell-1)//p, "xi": xi,
                     "weights": weights, "raw_symbols_and_digits": [list(x) for x in symbols],
                     "both_unit_blocks_nonzero": True, "chosen_cross_block_pair": pair})
    main = rows[0]
    assert [d for value, d in main["raw_symbols_and_digits"]] == [0, 439, 433, 174, 70, 611]
    assert 108*main["E"] < 631**2
    assert 108*631*main["E"]*287 >= (631-6)**3
    return {"actual_auxiliary_symbol_rows": rows,
            "p631_canonical_D2_is_zero": True,
            "p631_source_unit_index_probe": [witness631["ell"], witness631["xi"]],
            "exact_unit_index_replay": index,
            "p631_odd_space_zero_from_verified_full_unit_index": True,
            "p631_original_odd_zero_cubic_window": [108*main["E"], 631**2],
            "p631_previous_integer_relation_window_fails_here": True,
            "p631_full_R_plus_class_certificate": classes,
            "p631_both_cases_closed_relative_to_stated_foundations": True,
            "p631_first_case_uses_proved_partial_Btop_necessary_condition": True,
            "real_class_condition_used_only_in_this_recorded_branch": True,
            "inherited_certificate_file": "integer_annihilator_localization_checks.json",
            "inherited_certificate_sha256": previous_digest,
            "new_continuous_exponent_range": False}


def resolved_actual_frobenius_collision():
    p, rows = 37, []
    for ell, xi in ((2887, 1136), (3257, 765)):
        values = circular_symbols(p, ell, xi, [-2, -4, -6, -8, -32])
        b, c, d, e, target = [digit for raw, digit in values]
        assert b and d and e
        target_invariant = target*pow(b, -31, p) % p
        A_invariant = c*pow(b, -3, p) % p
        B_invariant = pow(d, 7, p)*pow(e, -5, p) % p
        trace_counts = [0]*p
        for t in range(1, p):
            trace_counts[(d*pow(t, 5, p)+e*pow(t, 7, p)) % p] += 1
        reduced_trace = [x-trace_counts[-1] for x in trace_counts[:-1]]
        rows.append({"ell": ell, "xi": xi, "weights": [2, 4, 6, 8, 32],
                     "raw_symbols_and_digits": [list(x) for x in values],
                     "target_over_D2_power31": target_invariant,
                     "D4_over_D2_power3": A_invariant,
                     "D6_power7_over_D8_power5": B_invariant,
                     "B_pair_trace_counts_before_Phi37_reduction": trace_counts,
                     "B_pair_trace_after_Phi37_reduction": reduced_trace})
    assert [x["target_over_D2_power31"] for x in rows] == [34, 34]
    assert [x["D4_over_D2_power3"] for x in rows] == [14, 14]
    assert [x["D6_power7_over_D8_power5"] for x in rows] == [17, 30]
    assert rows[0]["B_pair_trace_after_Phi37_reduction"] != rows[1]["B_pair_trace_after_Phi37_reduction"]
    first = [d for raw, d in rows[0]["raw_symbols_and_digits"]]
    second = [d for raw, d in rows[1]["raw_symbols_and_digits"]]
    multiplier = first[0]*pow(second[0], -1, p) % p
    assert multiplier == 13
    assert all(first[i]*pow(multiplier, 1-k, p) % p == second[i]
               for i, k in ((0, 2), (1, 4), (4, 32)))
    assert any(first[i]*pow(multiplier, 1-k, p) % p != second[i]
               for i, k in ((2, 6), (3, 8)))
    return {"p": p, "rows": rows, "old_target_A_matching_multiplier": multiplier,
            "old_target_A_traces_all_conjugate": True,
            "new_B_dense_actual_trace_distinguishes_pair": True,
            "used_as_general_large_sieve_or_Hecke_mass_proof": False,
            "used_as_descent_auxiliaries": False}


def main():
    report = {
        "exact_vector_block_Fourier_controls": exact_block_fourier(),
        "cross_block_local_moment_controls": local_pair_controls(),
        "exact_mass_and_dense_orbit_controls": mass_and_orbit_controls(),
        "growing_regular_block_controls": bernoulli_growth_controls(),
        "actual_symbol_and_full_index_replay": actual_symbols_and_replayed_example(),
        "resolved_actual_frobenius_collision": resolved_actual_frobenius_collision(),
        "inherited_conditional_exponent_budget": conditional_budgets(),
        "sparse_unit_subfamily_log_mass_bound_proved_in_companion_manuscript": True,
        "pure_target_group_diluted_or_removed": False,
        "dense_family_size_used_to_assert_statistical_independence": False,
        "actual_analytically_continued_Hecke_values_computed": False,
        "uniform_target_plus_dense_positive_log_mass_bound_proved": False,
        "uniform_low_cost_odd_annihilator_proved": False,
        "all_exponent_finite_window_detection_proved": False,
        "full_FLT_proved": False}
    sources = ["UNIT_BLOCK_DETECTION_AND_SUPPRESSED_AXES.md",
               "verify_unit_block_detector.py",
               "INTEGER_ANNIHILATORS_AND_WEIGHTED_LOCALIZATION.md",
               "integer_annihilator_localization_checks.json",
               "SINGLE_REGULAR_SYMBOL_AND_HIGHER_MOMENTS.md",
               "SPLIT_AUXILIARY_CUBIC_WINDOW_AND_TWO_MOMENTS.md",
               "split_auxiliary_unit_index_witnesses.json",
               "verify_split_auxiliary_two_moments.py",
               "STRIP_LOGARITHMIC_MASS_AND_UNIT_EULER_FACTORS.md",
               "GAUSSIAN_MOMENT_ZERO_COUNT_AND_CUBIC_DETECTION.md",
               "KUMMER_TWIST_DENSITY_AND_CUBIC_DETECTOR_BRIDGE.md",
               "POSITIVE_EULER_QUOTIENT_AND_MIXED_TRACE_GRAM.md",
               "verify_gaussian_moment_detector.py",
               "verify_second_case_sparse_dilation_seed.py",
               "verify_second_case_involution_descent.py",
               "teichmuller_depth_scan.py"]
    report["source_sha256"] = {name: sha256((ROOT/name).read_bytes()).hexdigest()
                              for name in sources}
    (ROOT/"unit_block_detector_checks.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    print(json.dumps({"full_Fourier_coefficients": sum(x["complete_Fourier_coefficients_checked"]
                                                      for x in report["exact_vector_block_Fourier_controls"]),
                      "position_count_checks": report["cross_block_local_moment_controls"]["position_count_pairs_checked"],
                      "positive_total_weight": 7, "fixed_unit_axis_weight": "1/(p+1)",
                      "p631_new_auxiliary": 918737, "D2": 0, "full_FLT_proved": False}))


if __name__ == "__main__":
    main()

"""One regular symbol, higher moments, and an independent exponent 89209.

The universal proofs are in SINGLE_REGULAR_SYMBOL_AND_HIGHER_MOMENTS.md.
--replay checks the entire saved circular-unit index without a Fourier search.
"""

import argparse
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
import json
from pathlib import Path

from flint import fmpz_mod_poly_ctx
from sympy import primerange

from teichmuller_depth_scan import primitive_root, transform
from verify_second_case_involution_descent import bernoulli_indices
from verify_split_auxiliary_two_moments import (
    SplitProfile, replay as replay_index, norm_and_low_controls)
from verify_second_case_sparse_dilation_seed import circular_symbols


ROOT = Path(__file__).resolve().parent
WITNESS = ROOT / "single_regular_symbol_unit_witness.json"


def sumset(E, m, n):
    result = {0}
    for _ in range(m):
        result = {(a+b) % n for a in result for b in E}
    return result


def select_weight(p, E):
    doubles = sumset(E, 2, p-1)
    for k in range(2, p-2, 2):
        if 2*k % (p-1) not in doubles and pow(2, k, p) != 2:
            assert k not in E
            a = (pow(2, k, p)-2) % p
            assert a == p-1 or a*(a+1) % p != 0
            return k
    return None


def fresh_census():
    rows = []
    primes = 0
    for p in primerange(7, 10001):
        E = bernoulli_indices(p)
        primes += 1
        if not E:
            continue
        squares, cubes = sumset(E, 2, p-1), sumset(E, 3, p-1)
        assert 4 not in squares and 6 not in cubes
        k = select_weight(p, E)
        assert k == 2 and p > 3*len(E)*(len(E)+1)+4
        rows.append({"p": p, "J": E, "4_not_in_2J": True, "6_not_in_3J": True,
                     "quadratic_selection_margin_holds": True, "selected_regular_k": k})
    assert primes == 1226 and len(rows) == 497
    assert sum(len(r["J"]) for r in rows) == 631
    return {"fresh_Bernoulli_primes": primes, "irregular_spectra": len(rows),
            "irregular_pairs": 631, "rows": rows,
            "finite_census_extrapolated_to_all_primes": False}


def selection_controls():
    tested = guaranteed = 0
    for p in (13, 17, 19, 23, 29, 31, 37, 43, 47, 59):
        weights = list(range(2, p-2, 2))
        for r in range(4):
            for E in combinations(weights, r):
                k = select_weight(p, E)
                if p > 3*r*(r+1)+4:
                    assert k is not None
                    guaranteed += 1
                tested += 1
    assert guaranteed
    return {"arbitrary_formal_spectra_tested": tested,
            "spectra_satisfying_quadratic_selection_bound": guaranteed,
            "formal_spectra_claimed_actual_Bernoulli_spectra": False}


def moment_controls():
    total = zero_mean = admissible = simultaneous = 0
    for p in (13, 17, 19):
        h, n = (p-1)//2, p-1
        g = primitive_root(p)
        root = pow(g, -2, p)
        for values in product((-1, 0, 2), repeat=h):
            total += 1
            if sum(values) % p:
                continue
            zero_mean += 1
            nd, ne = 2*values.count(-1), 2*values.count(2)
            assert (nd-2*ne) % p == 0
            # Direct power moments, independently of the character transform.
            for m in (2, 3):
                observed = 2*sum(pow(value, m, p) for value in values) % p
                assert observed == 6*ne % p
            coeff = transform([v % p for v in values], root, p)
            S = [2*r for r in range(h) if coeff[r]]
            assert 0 not in S
            E = sorted((s+2) % n for s in S)
            if 0 in E or 4 in E:
                continue
            admissible += 1
            lacks_square = 4 not in sumset(E, 2, n)
            lacks_cube = 6 not in sumset(E, 3, n)
            empty = all(v == 0 for v in values)
            if lacks_square or lacks_cube:
                assert empty
            if not empty:
                assert not lacks_square and not lacks_cube
                simultaneous += 1
    assert simultaneous
    p, E = 13, [6, 10]
    values = [(pow(b, 4, p)+pow(b, 8, p)) % p for b in range(1, p)]
    assert set(values) == {2, 12}
    assert values.count(2) == 4 and values.count(12) == 8
    assert sum(values) % p == 0 and 4 in sumset(E, 2, 12) and 6 in sumset(E, 3, 12)
    assert all((x**3-x*x-2*x) % p == 0 for x in values)
    assert all(pow(b, 2, p)*values[b-1] % p == (pow(b, 6, p)+pow(b, 10, p)) % p
               for b in range(1, p))
    # Cubic separation by itself does not help if its actual coefficient vanishes.
    k, E2 = 4, [10]
    a = (pow(2, k, 13)-2) % 13
    assert a == 1 and 3*k % 12 not in sumset(E2, 3, 12)
    assert a*(a*a-1) % 13 == 0
    quad = [pow(b, 6, 13) for b in range(1, 13)]
    assert set(quad) == {1, 12} and quad.count(1) == quad.count(12) == 6
    return {"even_ternary_functions_exhausted": total,
            "zero_mean_ternary_functions": zero_mean,
            "functions_with_formally_admissible_nontrivial_even_spectrum": admissible,
            "nonzero_admissible_functions_forcing_both_resonances": simultaneous,
            "formal_two_resonance_countercontrol": {"p": 13, "E": [6, 10],
                "k": 2, "N_delta": 8, "N_epsilon": 4},
            "formal_zero_coefficient_countercontrol": {"p": 13, "E": [10],
                "k": 4, "a": 1, "cubic_coefficient": 0},
            "formal_configurations_claimed_global_Fermat_states": False}


def sign_branch_examples():
    result = []
    for p, ell, xi, k, expected in (
            (631, 6311, 1200, 90, 544),
            (2003, 73261729, 67393997, 286, 482),
            (4001, 256128017, 215564592, 1000, 2464)):
        assert k not in bernoulli_indices(p) and pow(2, k, p) == 1
        actual = circular_symbols(p, ell, xi, [-k])[0][1]
        assert actual == expected and actual != 0
        result.append({"p": p, "ell": ell, "xi": xi, "regular_k": k,
                       "D_k": actual, "a": p-1,
                       "sumset_condition_needed_for_this_sign_branch": False})
    return result


def floor_polynomial(p, g):
    """Voronoi numerator for even weights, paired modulo (p-1)/2."""
    h = (p-1)//2
    values = []
    a, b = pow(g, -1, p), 1
    for _ in range(p-1):
        q = (g*a-b)//p
        assert 0 <= q < g and g*a == b+p*q
        values.append(q*pow(b, -1, p) % p)
        a, b = b, b*g % p
    assert b == 1
    C = fmpz_mod_poly_ctx(p)
    return C([(values[j]+values[j+h]) % p for j in range(h)])


def bernoulli_witness(p, g, E):
    C = fmpz_mod_poly_ctx(p)
    x, Q, G = C([0, 1]), floor_polynomial(p, g), C([1]*((p-1)//2))
    expected = C([1])
    for k in E:
        expected *= x-pow(g, k, p)
    d, u, v = Q.xgcd(G)
    assert d == expected and u*Q+v*G == d
    direct = {}
    for k in sorted({2, p-3, *E}):
        total = sum((g*a//p)*pow(g*a % p, k-1, p) for a in range(1, p)) % p
        assert Q(pow(g, k, p)) == total
        direct[k] = total
    return {"p": p, "g": g, "full_irregular_indices": E,
            "bezout_floor_polynomial": [int(a) for a in u],
            "bezout_geometric_sum": [int(a) for a in v],
            "gcd_polynomial": [int(a) for a in d],
            "independent_direct_floor_sums": direct,
            "power_series_inversion_used_in_this_witness": False}


def replay_all(payload):
    result = replay_index(payload["unit_index"])
    data = payload["bernoulli"]
    p, g, E = data["p"], data["g"], data["full_irregular_indices"]
    assert p == payload["unit_index"][0]["p"] and g == payload["unit_index"][0]["g"]
    C = fmpz_mod_poly_ctx(p)
    x, Q, G = C([0, 1]), floor_polynomial(p, g), C([1]*((p-1)//2))
    d = C(data["gcd_polynomial"])
    expected = C([1])
    for k in E:
        expected *= x-pow(g, k, p)
    assert d == expected and Q % d == 0 and G % d == 0
    assert C(data["bezout_floor_polynomial"])*Q+C(data["bezout_geometric_sum"])*G == d
    result["independent_full_Bernoulli_zero_set_Bezout_identities"] = 1
    result["complete_Bernoulli_zero_set"] = E
    result["power_series_inversion_used_in_replay"] = False
    return result


def exponent_89209():
    p = 89209
    E = bernoulli_indices(p)
    assert E == [44606]
    assert sumset(E, 2, p-1) == {4} and sumset(E, 3, p-1) == {44610}
    assert 6 not in sumset(E, 3, p-1)
    assert select_weight(p, E) == 4  # Alternate square-method weight; not used below.
    model = SplitProfile(p, 238747370431, 69856619807)
    assert model.e == 30*p and model.ell == 30*p*p+1
    assert 108*model.e == 289037160 < p*p == 7958245681
    assert model.D[2] == 20739 and model.D[44606] == 79059
    assert model.D[4] == 41513  # Recorded for transparency; unused by the new argument.
    probe = SplitProfile(p, 3568361, 3257929)
    witness = probe.rank_witness()
    independent_B = bernoulli_witness(p, probe.g, E)
    assert witness["unit_rank"] == 44603
    assert all(probe.D.values()) and p-3 not in E
    direct = norm_and_low_controls(model)
    assert direct["zero_coordinates_pass_odd_checks_when_p_divides_e"] == 60
    return {"p": p, "full_fresh_irregular_indices": E,
            "actual_square_resonance": [44606, 44606, 4],
            "actual_triple_sum_residue": 44610,
            "regular_k_used": 2, "moment_used": 3, "nonzero_moment_coefficient": 6,
            "ell": model.ell, "xi": model.xi, "e": model.e,
            "D2": model.D[2], "D_irregular": model.D[44606],
            "D4_recorded_but_not_used": model.D[4],
            "108e": 108*model.e, "p_squared": p*p,
            "p_divides_e": True, "unit_index_probe": [probe.ell, probe.xi],
            "unit_rank_independently_certified": 44603,
            "odd_unramified_radical_space_zero_from_verified_real_class_condition": True,
            "R_plus_dimension_from_full_unit_index_and_local_Bernoulli_formula": 1,
            "relative_class_number_order_computed_or_assumed": False,
            "independent_complete_Bernoulli_zero_set_certificate": {
                "gcd_degree": len(E),
                "direct_floor_sums": independent_B["independent_direct_floor_sums"],
                "power_series_inversion_used": False},
            "direct_local_controls": direct,
            "both_cases_closed_relative_to_stated_foundations": True,
            "previous_complete_FLT_result_for_this_exponent_imported": False}, {
                "unit_index": [witness], "bernoulli": independent_B}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--replay", action="store_true")
    args = parser.parse_args()
    if args.replay:
        print(json.dumps(replay_all(json.loads(WITNESS.read_text(encoding="utf-8"))), indent=2))
        return
    census, selection, moments = fresh_census(), selection_controls(), moment_controls()
    example, witness = exponent_89209()
    WITNESS.write_text(json.dumps(witness, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    sources = ["SINGLE_REGULAR_SYMBOL_AND_HIGHER_MOMENTS.md", "verify_single_regular_symbol.py",
        WITNESS.name, "SPLIT_AUXILIARY_CUBIC_WINDOW_AND_TWO_MOMENTS.md",
        "verify_split_auxiliary_two_moments.py", "teichmuller_depth_scan.py",
        "verify_second_case_involution_descent.py", "verify_second_case_sparse_dilation_seed.py",
        "verify_odd_residue_support_descent.py", "AUXILIARY_CHARACTER_COVERAGE.md",
        "BOUNDED_CYCLOTOMIC_PROOF_10000.md", "FIRST_CASE_PUBLISHED_FINITE_BOUNDS.md",
        "SECOND_CASE_CONJUGATE_PRIME_DESCENT.md", "SECOND_CASE_INVOLUTION_DESCENT.md"]
    report = {"general_moment_controls": moments, "uniform_weight_selection": selection,
        "fresh_small_prime_census": census, "complete_independent_exponent_89209": example,
        "actual_single_sign_branch_examples": sign_branch_examples(),
        "full_unit_index_witness_replay": replay_all(witness),
        "all_exponents_satisfy_single_symbol_moment_criterion": False,
        "adequate_detectors_in_finite_window_for_all_exponents_proved": False,
        "new_continuous_exponent_range": False, "full_FLT_proved": False,
        "source_sha256": {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in sources}}
    (ROOT/"single_regular_symbol_checks.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    print(json.dumps({"fresh_irregular_spectra": census["irregular_spectra"],
        "ternary_functions_checked": moments["even_ternary_functions_exhausted"],
        "complete_independent_exponent": 89209,
        "actual_square_resonance": example["actual_square_resonance"],
        "moment_used": 3, "unit_index_replay": report["full_unit_index_witness_replay"],
        "full_FLT_proved": False}, ensure_ascii=False))


if __name__ == "__main__":
    main()

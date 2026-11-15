"""Adaptive highest regular symbols, with a complete exponent-101 instance.

General assertions have proofs in the accompanying manuscript. Finite controls
are not a proof for all primes or a formal proof assistant certification.
"""

from collections import Counter
from hashlib import sha256
import json
from math import comb
from pathlib import Path
from random import Random

from flint import fmpz_mod_poly_ctx
from sympy import isprime, nextprime, n_order, primerange

from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_sparse_dilation_seed import circular_symbols
from verify_second_case_support_matrix import (
    check_relative_class_number,
    completed_coefficients,
)
from verify_state_product_and_cup_radical_limit import check_local_circle_characters
from verify_exponent_59_cover_descent import ideal_bookkeeping


ROOT = Path(__file__).resolve().parent


def spectral_sets(p, E, S):
    n = p-1
    E = set(E)
    A = {(a+b) % n for a in E for b in E}
    B = {(2-a-b) % n for a in E for b in E}
    D = {(S+a) % n for a in E}
    return {
        "even_plus_even": sorted(A),
        "odd_plus_odd": sorted(B),
        "highest_plus_even": sorted(D),
        "condition_I": not bool(D & (A | B)),
        "condition_II": S % n not in E and not bool(B & (A | D)),
    }


def choose_pattern(p, E, old_only=False):
    for S in range(p-3, max(E), -2):
        data = spectral_sets(p, E, S)
        if not (data["condition_I"] or (not old_only and data["condition_II"])):
            continue
        if not (pow(2, S, p)-1)*(pow(3, S, p)-1) % p:
            continue
        return {"S": S, "zero_weights": list(range(S+2, p-2, 2)), **data}
    return None


def four_row_controls():
    rng = Random(20261114101)
    checks = lower_top = high = 0
    for p in (7, 11, 17, 29, 43, 59, 101):
        for _ in range(36):
            S = rng.choice(list(range(4, p-2, 2)))
            V = [0]*(p-1)
            for j in range(0, S, 2):
                V[j] = rng.randrange(p)
            V[S] = rng.randrange(1, p)
            b, t, correction = rng.randrange(1, p), rng.randrange(1, p), rng.randrange(p)
            row = completed_coefficients(p, V, b, t, correction)
            a, q, c, z = [row[j] for j in (S+1, S, S-1, S-2)]
            h, Delta = p-1-S, S*V[S]*pow(b, S, p) % p
            beta = (S-1)*pow(2, -1, p) % p
            assert a == -correction*pow(t, h-1, p) % p
            assert q == a*t % p
            assert c == (q-Delta)*t % p
            assert z == (q+beta*Delta)*t*t % p
            assert (q*q-a*c-Delta*q) % p == 0
            if correction == 0:
                assert c*c % p == 2*pow(S-1, -1, p)*Delta*z % p
            lower_top += S < p-3
            checks += 1
            # At a high position the row is zero; no negative power is used.
            assert all(value == 0 for value in (
                -0*pow(0, h-1, p), -0*pow(0, h, p),
                (0-Delta)*0, (0+beta*Delta)*0*0,
            ))
            high += 1
    # The four rows alone permit q=Delta; this does NOT satisfy separation.
    p, S = 11, 8
    spectra = spectral_sets(p, [8], S)
    assert not spectra["condition_II"]
    assert spectra["even_plus_even"] == spectra["odd_plus_odd"] == [6]
    for b in range(1, p):
        t, correction = pow(b, 5, p), -pow(b, 8, p) % p
        Delta = pow(b, 8, p)
        a, q, c, z = pow(b, 3, p), Delta, 0, -Delta % p
        assert a == -correction*t % p and q == a*t % p
        assert c == (q-Delta)*t % p
        assert z == (q+(S-1)*pow(2, -1, p)*Delta)*t*t % p
    return {
        "independent_full_row_interpolations": checks,
        "highest_weight_strictly_below_p_minus_3": lower_top,
        "high_zero_positions_checked": high,
        "four_row_boundary_not_actual_Bernoulli_spectrum": {"p": 11, "E": [8]},
    }


def boolean_trace_controls():
    subsets = 0
    direct_fourier = 0
    for p in (7, 11, 13, 17, 19):
        n = p-1
        for mask in range(1 << n):
            m = mask.bit_count()
            mean = m*pow(n, -1, p) % p
            assert (mean == 0) == (mask == 0)
            subsets += 1
            if p <= 13:
                values = [(mask >> j) & 1 for j in range(n)]
                # Fourier coefficient at zero via field summation.
                coefficient_zero = -sum(values) % p
                assert coefficient_zero == mean
                assert all((v*v-v) % p == 0 for v in values)
                direct_fourier += 1
    return {
        "exhaustive_indicator_functions": subsets,
        "independent_function_value_Fourier_sums": direct_fourier,
        "primes": [7, 11, 13, 17, 19],
    }


def finite_selection_controls():
    rng = Random(20261114929)
    models = gap_models = multiplier_blocks = 0
    for p in primerange(7, 314):
        n, d = p-1, p-3
        order2, order3 = int(n_order(2, p)), int(n_order(3, p))
        a, b = order2//(2 if order2 % 2 == 0 else 1), order3//(2 if order3 % 2 == 0 else 1)
        assert a >= 2 and b >= 2
        for j in range(-2*n, 2*n):
            assert any(k % a and k % b for k in range(j, j+4))
            multiplier_blocks += 1
        even = list(range(2, d+1, 2))
        # Include dense initial intervals and arbitrary dispersed sets.
        sets = [even[:r] for r in range(1, min(9, len(even)+1))]
        sets += [rng.sample(even, rng.randrange(1, min(8, len(even))+1)) for _ in range(24)]
        for raw in sets:
            E = sorted(raw)
            r, M = len(E), max(E)
            bound = r*(2*r*r+1)//3
            assert bound == r*r*(r-1)//2+comb(r+2, 3)
            F1 = {(a+b-c) % n for a in E for b in E for c in E}
            F2 = {(2-a-b-c) % n for a in E for b in E for c in E}
            forbidden_candidates = []
            for S in range(M+2, d+1, 2):
                old = spectral_sets(p, E, S)["condition_I"]
                assert old == (S not in F1 | F2)
                if not old:
                    forbidden_candidates.append(S)
            assert len(forbidden_candidates) <= bound
            if d-M > 8*bound:
                selected = choose_pattern(p, E, old_only=True)
                assert selected and selected["S"] >= d-8*bound
                assert len(selected["zero_weights"]) <= 4*bound
                gap_models += 1
            models += 1
    dense = []
    for M in range(26, 76, 2):
        p = int(nextprime(4*M))
        E = list(range(12, M+1, 2))
        data = spectral_sets(p, E, p-3)
        assert 4*M < p+1 and data["condition_II"] and not data["condition_I"]
        dense.append({"p": p, "E": E})
    assert dense[0] == {"p": 107, "E": list(range(12, 27, 2))}
    explicit = spectral_sets(109, list(range(12, 27, 2)), 106)
    assert explicit["condition_II"] and not explicit["condition_I"]
    return {
        "arbitrary_spectrum_models": models,
        "models_meeting_uniform_cubic_margin": gap_models,
        "four_consecutive_multiplier_blocks": multiplier_blocks,
        "dense_formal_examples_failing_condition_I": dense,
        "formal_examples_claimed_actual_Bernoulli_spectra": False,
    }


def actual_census():
    distribution = Counter()
    rows = []
    primes_checked = old = new = low = low_multi = margin = 0
    for p in primerange(7, 10001):
        E = bernoulli_indices(p)
        primes_checked += 1
        if not E:
            continue
        selected = choose_pattern(p, E)
        assert selected is not None
        top = spectral_sets(p, E, p-3)
        old += top["condition_I"]
        new += top["condition_II"]
        if 4*max(E) < p+1:
            assert top["condition_II"]
            low += 1
            low_multi += len(E) > 1
        r = len(E)
        bound = r*(2*r*r+1)//3
        margin += p-3-max(E) > 8*bound
        z = len(selected["zero_weights"])
        distribution[z] += 1
        rows.append({"p": p, "E": E, **selected})
    assert primes_checked == 1226 and len(rows) == 497
    assert dict(distribution) == {0: 495, 1: 2}
    exceptions = [x for x in rows if x["zero_weights"]]
    assert [(x["p"], x["S"], x["zero_weights"]) for x in exceptions] == [
        (101, 96, [98]), (929, 924, [926]),
    ]
    assert (old, new, low, low_multi) == (495, 493, 101, 6)
    return {
        "fresh_Bernoulli_primes_checked": primes_checked,
        "irregular_spectra": len(rows),
        "zero_count_distribution": dict(distribution),
        "condition_I_at_top": old,
        "condition_II_at_top": new,
        "low_band_actual_spectra": low,
        "low_band_actual_multi_index_spectra": low_multi,
        "uniform_cubic_margin_spectra": margin,
        "rows": rows,
        "same_prime_Wendt_intersection_certified_for_every_row": False,
    }


def exponent_101():
    p, ell, e, xi, S = 101, 12323, 122, 4330, 96
    assert isprime(p) and isprime(ell) and ell == e*p+1 and e % p
    assert 1 < xi < ell and pow(xi, p, ell) == 1
    E = bernoulli_indices(p)
    assert E == [68]
    weights = list(range(2, p-1, 2))
    paired = circular_symbols(p, ell, xi, [-k for k in weights])
    D = dict(zip(weights, [v for _, v in paired]))
    # Direct eta Fourier computation independently checks every symbol.
    logs = {pow(xi, j, ell): j for j in range(p)}
    eta = {}
    for a in range(1, p):
        value = (pow(xi, (1-a)*pow(2, -1, p) % p, ell) *
                 (1-pow(xi, a, ell))*pow(1-xi, -1, ell)) % ell
        eta[a] = logs[pow(value, e, ell)]
    V = [-sum(eta[a]*pow(a, -k, p) for a in eta) % p for k in range(p-1)]
    for k in weights:
        assert D[k] == sum(eta[a]*pow(a, -k, p) for a in range(1, 51)) % p
        assert V[k] == -2*D[k] % p
    assert all(V[k] == 0 for k in range(1, p-1, 2))
    assert (D[68], D[96], D[98]) == (50, 28, 0)
    assert V[96] == 45 and S*V[96] % p == 78
    assert (pow(2, S, p)-1) % p == 18 and (pow(3, S, p)-1) % p == 4
    ring = fmpz_mod_poly_ctx(ell)
    X = ring([0, 1])
    A, remA = divmod(X**e-1, X+1)
    B, remB = divmod((1-X)**e-1, 2-X)
    assert remA.is_zero() and remB.is_zero()
    gcd = A.gcd(B).monic()
    assert gcd == ring([1])
    # A second route enumerates the e-th roots and removes exactly -1.
    generator = next(a for a in range(2, ell)
                     if all(pow(a, (ell-1)//q, ell) != 1 for q in (2, 61, 101)))
    mu = {pow(generator, p*j, ell) for j in range(e)}
    assert len(mu) == e
    ordinary_common = sorted(a for a in mu if (1-a) % ell in mu)
    reduced_common = [a for a in ordinary_common if a != ell-1 and (1-a) % ell != ell-1]
    assert not reduced_common
    selection = choose_pattern(p, E)
    assert selection["S"] == 96 and selection["zero_weights"] == [98]
    assert selection["condition_I"] and selection["condition_II"]
    rng = Random(10112323)
    for _ in range(24):
        b, t, correction = rng.randrange(1, p), rng.randrange(1, p), rng.randrange(p)
        row = completed_coefficients(p, V, b, t, correction)
        a, q, c, z = [row[j] for j in (97, 96, 95, 94)]
        Delta = 78*pow(b, S, p) % p
        assert a == -correction*pow(t, 3, p) % p and q == a*t % p
        assert c == (q-Delta)*t % p
        assert z == (q+98*Delta)*t*t % p  # (S-1)/2 = 98 mod 101
    local = check_local_circle_characters(p)
    assert local["zero_characters"] == [68]
    relative = check_relative_class_number(p, E)
    assert relative["irregular_sums"] == {68: 163216}
    assert relative["relative_class_number_valuation"] == 1
    T = [t for t in range(2, p)
         if (pow(t, p, p*p)+pow(1-t, p, p*p)-1) % (p*p) == 0]
    assert T == []
    return {
        "p": p, "ell": ell, "e": e, "xi": xi, "E": E, "S": S,
        "D_by_even_weight": D,
        "all_49_symbols_checked_by_direct_eta_Fourier": True,
        "V_96": 45, "Delta_coefficient": 78,
        "entry_multipliers": [18, 4],
        "reduced_Wendt_gcd_coefficients": [int(v) for v in gcd],
        "independent_root_enumeration_generator": generator,
        "ordinary_Wendt_common_roots": ordinary_common,
        "reduced_Wendt_common_roots": reduced_common,
        "support_preservation": selection,
        "actual_full_row_interpolations": 24,
        "local_circle_characters": local,
        "relative_class_number": relative,
        "even_unramified_radical_dimension": 1,
        "first_case_residual_values_checked": p-2,
        "first_case_residual_solution_set": T,
        "ideal_descent_bookkeeping": ideal_bookkeeping(),
        "both_cases_proved_relative_to_stated_standard_foundations": True,
        "preexisting_full_exponent_101_proof_used_as_input": False,
        "proof_assistant_kernel_certified": False,
    }


def main():
    rows = four_row_controls()
    trace = boolean_trace_controls()
    selection = finite_selection_controls()
    census = actual_census()
    concrete = exponent_101()
    sources = [
        "ADAPTIVE_REGULAR_SYMBOL_SUPPORT_DESCENT.md",
        "verify_adaptive_regular_symbol_descent.py",
        "SECOND_CASE_COMPLETED_SUPPORT_MATRIX.md",
        "verify_second_case_support_matrix.py",
        "HIGH_REGULAR_CHARACTER_INTEGER_ENTRY.md",
        "SECOND_CASE_TWO_GAP_VANDERMONDE_RETENTION.md",
        "SECOND_CASE_CONJUGATE_PRIME_DESCENT.md",
        "SECOND_CASE_INVOLUTION_DESCENT.md",
        "verify_second_case_involution_descent.py",
        "verify_second_case_sparse_dilation_seed.py",
        "verify_state_product_and_cup_radical_limit.py",
        "verify_exponent_59_cover_descent.py",
    ]
    report = {
        "four_rows": rows, "indicator_trace": trace,
        "finite_selection": selection, "actual_census": census,
        "complete_exponent_101_instance": concrete,
        "all_exponents_have_joint_Wendt_detection_primes": False,
        "full_FLT_proved": False, "new_continuous_exponent_range": False,
        "source_sha256": {name: sha256((ROOT/name).read_bytes()).hexdigest()
                          for name in sources},
    }
    (ROOT/"adaptive_regular_symbol_descent_checks.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    print(json.dumps({
        "full_row_interpolations": rows["independent_full_row_interpolations"]+24,
        "lower_highest_weight_models": rows["highest_weight_strictly_below_p_minus_3"],
        "indicator_functions": trace["exhaustive_indicator_functions"],
        "spectrum_selection_models": selection["arbitrary_spectrum_models"],
        "census_primes": census["fresh_Bernoulli_primes_checked"],
        "irregular_spectra": census["irregular_spectra"],
        "zero_count_distribution": census["zero_count_distribution"],
        "p101_ell": concrete["ell"],
        "p101_Wendt_gcd": concrete["reduced_Wendt_gcd_coefficients"],
        "p101_both_cases_complete_relative_to_stated_foundations": True,
        "full_FLT_proved": False,
    }, ensure_ascii=False))


if __name__ == "__main__":
    main()

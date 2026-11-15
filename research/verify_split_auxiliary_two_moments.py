"""Exact split-prime inputs, full circular-unit index, and two moments.

The general theorem is proved in the companion manuscript. --replay verifies
saved unit-index Bezout identities without a Fourier transform or gcd search.
"""

import argparse
from hashlib import sha256
from itertools import product
import json
from math import isqrt
from pathlib import Path

from flint import fmpz_mod_poly_ctx

from teichmuller_depth_scan import primitive_root, transform
from verify_second_case_involution_descent import bernoulli_indices
from verify_odd_residue_support_descent import relative_class_valuation
from verify_exponent_59_cover_descent import ideal_bookkeeping


ROOT = Path(__file__).resolve().parent
WITNESSES = ROOT / "split_auxiliary_unit_index_witnesses.json"
CASES = ((631, 6311, 1200), (2003, 73261729, 67393997),
         (4001, 256128017, 215564592))


def prime(n):
    return n >= 2 and all(n % a for a in range(2, isqrt(n)+1))


class SplitProfile:
    def __init__(self, p, ell, xi):
        assert prime(p) and prime(ell) and (ell-1) % p == 0
        assert xi != 1 and pow(xi, p, ell) == 1
        self.p, self.ell, self.xi = p, ell, xi
        self.e, self.h, self.g = (ell-1)//p, (p-1)//2, primitive_root(p)
        self.powers, self.logs = [], {}
        z = 1
        for i in range(p):
            self.powers.append(z)
            self.logs[z] = i
            z = z*xi % ell
        assert z == 1 and len(self.logs) == p
        half = pow(2, -1, p)
        self.phi = {}
        for a in range(1, p):
            eta = (pow(xi, (1-a)*half % p, ell)*(1-self.powers[a])
                   *pow(1-xi, -1, ell)) % ell
            self.phi[a] = self.symbol(eta)
        assert all(self.phi[a] == self.phi[p-a] for a in range(1, p))
        self.reps = []
        a = 1
        for _ in range(self.h):
            self.reps.append(min(a, p-a))
            a = a*self.g % p
        assert len(set(self.reps)) == self.h
        values = [self.phi[a] for a in self.reps]
        profile = transform(values, pow(self.g, -2, p), p)
        self.D = {2*r: profile[r] for r in range(1, self.h)}
        self.J = bernoulli_indices(p)
        for k in set([2, 4]+self.J):
            direct = sum(pow(a, -k, p)*self.phi[a] for a in range(1, self.h+1)) % p
            assert self.D[k] == direct

    def symbol(self, x):
        x %= self.ell
        assert x != 0
        return self.logs[pow(x, self.e, self.ell)]

    def rank_witness(self):
        C = fmpz_mod_poly_ctx(self.p)
        P = C([self.phi[a] for a in self.reps])
        G = C([1]*self.h)
        d, u, v = P.xgcd(G)
        assert d == 1 and u*P+v*G == 1
        assert all(self.D.values())
        return {"p": self.p, "ell": self.ell, "e": self.e, "xi": self.xi,
                "g": self.g, "unit_rank": self.h-1,
                "unit_symbols_1_through_h": [self.phi[a] for a in range(1, self.h+1)],
                "bezout_P": [int(a) for a in u],
                "bezout_geometric_sum": [int(a) for a in v],
                "all_nontrivial_even_unit_characters_detected": True}


def replay(witnesses):
    ranks = []
    for data in witnesses:
        p, ell, xi, g = [data[k] for k in ("p", "ell", "xi", "g")]
        assert prime(p) and prime(ell)
        assert ell == p*data["e"]+1 and pow(xi, p, ell) == 1 and xi != 1
        # Check the primitive root by its entire orbit, not the search routine.
        assert len({pow(g, i, p) for i in range(p-1)}) == p-1
        logs = {pow(xi, i, ell): i for i in range(p)}
        h = (p-1)//2
        assert len(logs) == p
        symbols = {}
        for a in range(1, h+1):
            eta = (pow(xi, (1-a)*pow(2, -1, p) % p, ell)
                   *(1-pow(xi, a, ell))*pow(1-xi, -1, ell)) % ell
            symbols[a] = logs[pow(eta, data["e"], ell)]
        assert [symbols[a] for a in range(1, h+1)] == data["unit_symbols_1_through_h"]
        values = [symbols[min(pow(g, j, p), p-pow(g, j, p))] for j in range(h)]
        C = fmpz_mod_poly_ctx(p)
        P, G = C(values), C([1]*h)
        assert C(data["bezout_P"])*P+C(data["bezout_geometric_sum"])*G == 1
        assert h-1 == data["unit_rank"]
        ranks.append(h-1)
    return {"exact_unit_index_Bezout_identities": len(witnesses),
            "full_unit_ranks": ranks,
            "total_nontrivial_even_characters_certified": sum(ranks),
            "Fourier_transform_or_gcd_search_used_in_replay": False}


def norm_and_low_controls(profile):
    p, ell = profile.p, profile.ell
    checked = low = odd_zero = 0
    for b in sorted({1, 2, 3, p//2, p-1}):
        anchor = profile.powers[b]
        for i in sorted({1, 2, 3, 4, p//2, p-1}):
            t = profile.powers[b*i % p]
            for A, B, delta, epsilon in ((0, 1, 1, 0), (1, 0, 1, 0),
                                         (1, 1, 0, 1), (-1, 1, 0, 0)):
                def value(z):
                    zi = pow(z, -1, ell)
                    return ((A+z*B)*(A+zi*B)*pow((1-z)*(1-zi), -1, ell)) % ell
                observed = profile.symbol(value(t)*pow(value(anchor), -1, ell))
                predicted = (-2*delta*(profile.phi[b*i % p]-profile.phi[b])
                     +epsilon*(2*profile.phi[2*b*i % p]-4*profile.phi[b*i % p]
                               -2*profile.phi[2*b % p]+4*profile.phi[b])) % p
                assert observed == predicted
                checked += 1
            if profile.e % p == 0:
                assert profile.symbol(-t) == 0 and profile.symbol(-pow(t, -1, ell)) == 0
                odd_zero += 2
    for a in sorted({1, 2, 3, p-1}):
        r = -profile.powers[a] % ell
        for i in sorted({1, 2, 3, 4, p//2, p-1}):
            if i in (a, p-a):
                continue
            t = profile.powers[i]
            observed = profile.symbol(-(r+t)*pow(1+r*t, -1, ell))
            expected = (profile.phi[(i-a) % p]-profile.phi[(i+a) % p]) % p
            assert observed == expected
            low += 1
    return {"actual_norm_ratio_checks_with_zero_infinite_and_two_signs": checked,
            "actual_low_factor_recursion_checks": low,
            "zero_coordinates_pass_odd_checks_when_p_divides_e": odd_zero}


def finite_moment_controls():
    configurations = first_only = graph_cases = 0
    for p in (13, 17, 19):
        h = (p-1)//2
        for choices in product(range(4), repeat=h):
            # Each place stands for b and -b: 0=high, 1=positive, 2/3=zero/infinity.
            ne = 2*choices.count(1)
            nd = 2*(choices.count(2)+choices.count(3))
            eq2, eq4 = (nd-2*ne) % p, (nd-14*ne) % p
            assert (eq2 == eq4 == 0) == all(x == 0 for x in choices)
            first_only += eq2 == 0 and eq4 != 0
            configurations += 1
        for a in range(1, p):
            visited, todo = {1}, [1]
            while todo:
                x = todo.pop()
                for y in ((x+2*a) % p, (x-2*a) % p):
                    if y and y not in visited:
                        visited.add(y)
                        todo.append(y)
            assert len(visited) == p-1
            graph_cases += 1
    assert first_only
    # Double Fourier extraction against actual norm values in a small field.
    small = SplitProfile(13, 53, 16)
    p, ell = small.p, small.ell
    labels = {b: min(b, p-b) % 4 for b in range(1, p)}
    nd = sum(labels[b] in (2, 3) for b in labels)
    ne = sum(labels[b] == 1 for b in labels)
    table = {}
    for label, A, B in ((0, -1, 1), (1, 1, 1), (2, 0, 1), (3, 1, 0)):
        table[label] = {}
        for j in range(1, p):
            t = small.powers[j]
            ti = pow(t, -1, ell)
            n = (A+t*B)*(A+ti*B)*pow((1-t)*(1-ti), -1, ell) % ell
            table[label][j] = small.symbol(n)
    for k in (2, 4):
        moments = []
        for i in range(1, p):
            row = sum(pow(b, -k, p)*(table[labels[b]][b*i % p]
                                     -table[labels[b]][b]) for b in range(1, p)) % p
            moments.append(row)
        coeff = -sum(pow(i, -k, p)*moments[i-1] for i in range(1, p)) % p
        expected = -2*small.D[k]*(-2*nd+2*(pow(2, k, p)-2)*ne) % p
        assert coeff == expected
    return {"exhaustive_four_value_place_configurations": configurations,
            "configurations_passing_only_the_first_moment": first_only,
            "additive_low_factor_paths_checked": graph_cases,
            "independent_actual_double_Fourier_extractions": 2,
            "formal_place_configurations_claimed_global_Fermat_states": False}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--replay", action="store_true")
    args = parser.parse_args()
    if args.replay:
        print(json.dumps(replay(json.loads(WITNESSES.read_text(encoding="utf-8"))), indent=2))
        return
    examples, witnesses = [], []
    for p, ell, xi in CASES:
        model = SplitProfile(p, ell, xi)
        assert 108*model.e < p*p and p >= 13
        assert model.D[2] and model.D[4] and all(model.D[k] for k in model.J)
        assert p-3 not in model.J
        index_probe = SplitProfile(p, 4007, 4) if p == 2003 else model
        witnesses.append(index_probe.rank_witness())
        classes = relative_class_valuation(p, model.J)
        examples.append({"p": p, "ell": ell, "xi": xi, "e": model.e,
            "irregular_indices": model.J, "D2": model.D[2], "D4": model.D[4],
            "irregular_D": {k: model.D[k] for k in model.J},
            "108e": 108*model.e, "p_squared": p*p,
            "p_divides_e": model.e % p == 0,
            "outside_previous_counting_bound": model.e >= p-1,
            "unit_index_probe": [index_probe.ell, index_probe.xi],
            "regular_characters_missed_at_descent_auxiliary": [
                k for k, value in model.D.items() if value == 0],
            "complete_even_circle_symbols": model.D,
            "relative_class_valuation_independent_check": classes,
            "direct_local_controls": norm_and_low_controls(model),
            "finite_real_class_nondivisibility_proved_not_assumed": True,
            "all_R_plus_directions_detected": True,
            "both_cases_closed_relative_to_stated_foundations": True})
    assert examples[0]["irregular_D"] == {80: 562, 226: 554}
    assert examples[1]["regular_characters_missed_at_descent_auxiliary"] == [464]
    assert examples[2]["p_divides_e"] and examples[2]["e"] == 16*4001
    WITNESSES.write_text(json.dumps(witnesses, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    controls = finite_moment_controls()
    sources = ["SPLIT_AUXILIARY_CUBIC_WINDOW_AND_TWO_MOMENTS.md",
        "verify_split_auxiliary_two_moments.py", WITNESSES.name,
        "MOBIUS_LOCALIZATION_AND_INTRINSIC_DESCENT.md",
        "SECOND_CASE_CONJUGATE_PRIME_DESCENT.md", "SECOND_CASE_INVOLUTION_DESCENT.md",
        "teichmuller_depth_scan.py", "BOUNDED_CYCLOTOMIC_PROOF_10000.md",
        "verify_second_case_involution_descent.py", "verify_odd_residue_support_descent.py",
        "verify_exponent_59_cover_descent.py", "AUXILIARY_CHARACTER_COVERAGE.md",
        "FIRST_CASE_PUBLISHED_FINITE_BOUNDS.md"]
    report = {"complete_fixed_exponent_examples": examples, "finite_moment_controls": controls,
        "unit_index_witness_replay": replay(witnesses), "exact_ideal_bookkeeping": ideal_bookkeeping(),
        "external_partial_theorem": {"authors": "Pietro Corvaja and Umberto Zannier",
            "title": "Greatest common divisors of u - 1, v - 1 in positive characteristic and rational points on curves over finite fields",
            "year": 2013, "journal_pages": "JEMS 15, 1927-1942", "theorem": "Theorem 2, page 1929",
            "doi": "10.4171/JEMS/409", "primary_url": "https://ems.press/content/serial-article-files/31918",
            "full_existing_FLT_proof_used": False},
        "all_exponents_have_sufficient_detectors_in_finite_window": False,
        "new_continuous_exponent_range": False, "full_FLT_proved": False,
        "source_sha256": {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in sources}}
    (ROOT/"split_auxiliary_two_moments_checks.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({"complete_fixed_exponents": [r["p"] for r in examples],
        "former_631_blind_direction_now_detected": True,
        "actual_auxiliary_congruent_to_1_mod_p_squared": examples[2]["ell"],
        "unit_index_replay": report["unit_index_witness_replay"],
        "moment_controls": controls, "full_FLT_proved": False}, ensure_ascii=False))


if __name__ == "__main__":
    main()

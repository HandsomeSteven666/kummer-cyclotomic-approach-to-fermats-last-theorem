"""Recount visibility and cubic seed windows with the saved irregular table."""

import hashlib
import json
from collections import Counter, defaultdict
from math import gcd, isqrt
from pathlib import Path

from sympy import primerange, sqrt_mod


ROOT = Path(__file__).resolve().parent
TABLE = "second_case_depth_sparse_checks.json"


def irregular_visibility():
    source = json.loads((ROOT/TABLE).read_text(encoding="utf-8"))
    assert source["bound"] == 500_000
    entries = source["residues_mod_p_squared"]
    assert len(entries) == len({(p, k) for p, k, _ in entries}) == 20_599
    rows = defaultdict(list)
    for p, k, _ in entries:
        if p % 4 == 1:
            rows[p].append(k)
    counts, degrees, examples = Counter(), Counter(), {}
    for p, indices in sorted(rows.items()):
        anti = [k for k in indices if k % 4 == 2]
        if not anti:
            continue
        counts["exponents_with_anti_weight"] += 1
        maximal = [gcd(k-1, p-1) for k in anti]
        counts["exponents_with_invisible_weight"] += 1 in maximal
        counts["exponents_with_all_weights_invisible"] += all(f == 1 for f in maximal)
        counts["exponents_with_all_weights_visible"] += all(f > 1 for f in maximal)
        for k, f in zip(anti, maximal):
            assert f % 2 and (p-1) % (4*f) == 0
            degrees[f] += 1
            if f == 1:
                continue
            fixed = [j for j in indices if j % 4 == 0 and j % f == 0]
            removed = [j for j in indices if j % 4 == 2 and j % f == 0]
            counts["visible_weights_with_possible_fixed_obstruction"] += bool(fixed)
            counts["visible_weights_with_possible_removed_obstruction"] += bool(removed)
            regular = next((b for b in range(f+1, p-2, 2*f) if b not in indices), None)
            counts["visible_weights_with_regular_circular_line"] += regular is not None
            if removed and not fixed:
                examples.setdefault("projection_improvement", [p, k, f, indices, removed])
            if fixed:
                examples.setdefault("possible_remaining_projection", [p, k, f, indices, fixed])
    assert sum(degrees.values()) == 5038 and degrees[1] == 3824
    assert counts["exponents_with_anti_weight"] == 4436
    assert counts["exponents_with_invisible_weight"] == 3442
    assert counts["exponents_with_all_weights_visible"] == 994
    assert counts["visible_weights_with_regular_circular_line"] == 1214
    assert examples["projection_improvement"] == [2441, 366, 5, [366, 1750], [1750]]
    return {"bound": source["bound"], "counts": dict(counts), "maximal_degree_counts": dict(degrees),
            "examples": examples}


def prime_sieve(limit):
    flags = bytearray(b"\1")*(limit+1)
    flags[:2] = b"\0\0"
    for n in range(2, isqrt(limit)+1):
        if flags[n]:
            flags[n*n::n] = b"\0"*((limit-n*n)//n+1)
    return flags


def cubic_windows():
    limits = (10_000, 100_000, 1_000_000)
    flags = prime_sieve(2*limits[-1])
    counts = Counter()
    results = {}
    limit_index = 0
    for p in range(2, limits[-1]+1):
        if flags[p]:
            counts["prime_exponents"] += 1
            if p > 3:
                inverse_two = pow(2, -1, p)
                roots = sorted((-1+s)*inverse_two % p for s in sqrt_mod(-3, p, all_roots=True))
                assert all((r*r+r+1) % p == 0 for r in roots)
                assert len(roots) == 2*int(p % 3 == 1)
                window_one = [r for r in roots if flags[r]]
                window_two = [ell for r in roots for ell in (r, r+p) if flags[ell]]
                if p < 300:
                    direct = [ell for ell in range(2, 2*p+1)
                              if flags[ell] and (ell*ell+ell+1) % p == 0]
                    assert sorted(window_two) == direct
                counts["C_1_has_prime"] += bool(window_one)
                counts["C_2_has_prime"] += bool(window_two)
                counts["old_cubic_fibre_window_has_prime"] += any(
                    p*p+11*p > 12*(ell*ell+ell+1) for ell in window_one
                )
                counts["C_1_roots_coprime_to_210"] += sum(gcd(r, 210) == 1 for r in roots)
        if p == limits[limit_index]:
            results[p] = dict(counts)
            limit_index += 1
            if limit_index == len(limits):
                break
    assert results[limits[-1]]["prime_exponents"] == len(list(primerange(limits[-1]+1)))
    return results


def main():
    sources = (Path(__file__).name, "SECOND_CASE_ODD_DEGREE_COVERAGE.md", TABLE)
    result = {"visibility": irregular_visibility(), "cubic_windows": cubic_windows(),
              "sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                         for name in sources}}
    (ROOT/"second_case_odd_degree_coverage_checks.json").write_text(
        json.dumps(result, indent=2, sort_keys=True)+"\n", encoding="utf-8", newline="\n"
    )
    print(result["visibility"]["counts"])
    print(result["cubic_windows"])


if __name__ == "__main__":
    main()

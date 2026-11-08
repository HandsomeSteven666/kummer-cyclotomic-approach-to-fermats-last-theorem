"""Verify parity-normalized gap matrices and a separating artificial spectrum."""

import hashlib
import json
from collections import Counter
from math import comb
from pathlib import Path

from sympy import primerange

from finite_field_cup_row_checks import rank
from first_case_translation_gap_checks import zero_runs


ROOT = Path(__file__).resolve().parent


def check(p, parameters, table, binomial, counts, label):
    rows = [table[v] for v in sorted(parameters)]
    runs = list(zero_runs(rows, p))
    representatives = [v for v in sorted(parameters) if v <= pow(v, -1, p)]
    for parity in (0, 1):
        seeds = [v for v in representatives if parity or v != p-1]
        if not seeds:
            continue
        q = len(seeds)
        normalized = []
        for v in seeds:
            inverse = pow(v, -1, p)
            factor = 2*v*pow(v+1-2*parity, -1, p) % p
            other_factor = 2*inverse*pow(inverse+1-2*parity, -1, p) % p
            row = [0]*p
            for n in range(1+int(parity == 0), p-1, 2):
                row[n] = factor*table[v][n] % p
                assert row[n] == other_factor*table[inverse][n] % p
            normalized.append(row)
        top = [j for j in range(p-2, 0, -1) if j % 2 == parity][:q]
        assert len(top) == q
        assert rank([[r[j] for j in top] for r in normalized], p) == q
        counts[f"top_matrices_{label}"] += 1
        for a, b in runs:
            assert min(top) > b
            columns = [j for j in range(b+1, p-1)
                       if j % 2 == parity and any(r[j] for r in normalized)]
            assert len(columns) >= b-a+q
            matrix = [[binomial[n][j] for n in columns] for j in range(a, b+1)]
            assert rank(matrix, p) == b-a+1
            for row in normalized:
                assert all(sum(binomial[n][j]*row[n] for n in columns) % p
                           == binomial[p-1][j] for j in range(a, b+1))
            counts[f"gap_matrices_{label}"] += 1


def synthetic():
    p = 1009
    a, b = 955, 966
    allowed = {k if k//2 % 4 in (0, 1) else p-k for k in range(2, p-2, 2)}

    def assign(j, present):
        allowed.difference_update((j, p-j))
        allowed.add(j if present else p-j)

    for j in range(a, b+1):
        assign(j, False)
    assign(a-1, True)
    even = [j for j in range(b+1, p-1) if j % 2 == 0][-13:]
    for j in range(b+1, p-1):
        assign(j, j % 2 == 1 or j in even)
    assert all((k in allowed) != (p-k in allowed) for k in range(2, p-2, 2))
    indicators = [int(j in allowed or j == 1) for j in range(p)]
    gaps = list(zero_runs([indicators], p))
    assert (a, b) in gaps
    assert all(sum(j > end for j in allowed) >= end-start+6 for start, end in gaps)
    split = [sum(j > b and j % 2 == r for j in allowed) for r in (0, 1)]
    assert split == [13, 21] and min(split) < b-a+3
    return {"p": p, "gap": [a, b], "total_count_tested_gaps": len(gaps),
            "even_above": split[0], "odd_above": split[1]}


def main():
    counts = Counter()
    for p in map(int, primerange(7, 182)):
        binomial = [[comb(n, j) % p for j in range(n+1)] for n in range(p)]
        table = {}
        for v in range(2, p):
            w = pow(1-v, -1, p)
            row = [0]*p
            for j in range(p-2, 0, -1):
                row[j] = w*(binomial[p-1][j]-sum(binomial[n][j]*row[n]
                                                  for n in range(j+1, p-1))) % p
            table[v] = row
        seen = set()
        for v in range(2, p):
            inverse = pow(v, -1, p)
            if v < inverse:
                check(p, {v, inverse}, table, binomial, counts, "pair")
            if v in seen:
                continue
            seed = [v, (1-inverse) % p, pow(1-v, -1, p)]
            orbit = set(seed + [pow(w, -1, p) for w in seed])
            seen.update(orbit)
            check(p, orbit, table, binomial, counts, f"orbit_{len(orbit)}")

    sources = ("FIRST_CASE_PARITY_GAPS.md", "FIRST_CASE_TRANSLATION_GAPS.md",
               "FIRST_CASE_PAIRED_SPECTRUM.md", "first_case_parity_gap_checks.py",
               "first_case_translation_gap_checks.py", "finite_field_cup_row_checks.py")
    report = {
        "scope": "Finite-field parity matrices and an artificial reflection spectrum.",
        "counts": dict(counts),
        "synthetic_spectrum": synthetic(),
        "full_FLT_proved": False,
        "input_sha256": {n: hashlib.sha256((ROOT/n).read_bytes()).hexdigest()
                         for n in sources},
    }
    (ROOT/"first_case_parity_gap_checks.json").write_text(
        json.dumps(report, indent=2)+"\n", encoding="utf-8")
    print(dict(counts), report["synthetic_spectrum"])


if __name__ == "__main__":
    main()

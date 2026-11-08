"""Synthetic checks of stable residuals and the common-center row argument."""

import hashlib
import json
from itertools import combinations
from math import gcd
from pathlib import Path

from finite_field_cup_row_checks import rank
from quadratic_cup_row_checks import peel


ROOT = Path(__file__).resolve().parent


def subsets(items):
    return (part for size in range(len(items)+1) for part in combinations(items, size))


def check_residuals():
    labels = (2, 4, 6, 8, 10, 12)
    modulus = 16
    pairs = tuple(combinations(labels, 2))
    possible_triples = tuple(t for t in combinations(labels, 3) if sum(t) % modulus == 2)
    free_edges = tuple(pair for pair in pairs if (2-sum(pair)) % modulus not in (0, *labels))
    initial_sets = [a for a in subsets(labels) if 1 <= len(a) <= 4]
    count = 0
    for triples in subsets(possible_triples):
        prescribed = {pair for triple in triples for pair in combinations(triple, 2)}
        for free in subsets(free_edges):
            edges = prescribed.union(free)
            neighbors = {v for edge in edges for v in edge}
            for initial in initial_sets:
                residual = set(peel(labels, initial, edges, triples)["remaining"])
                nonisolated = residual & neighbors
                internal = [set(triple) for triple in triples if set(triple) <= residual]
                assert len(internal) <= 1
                assert nonisolated == (internal[0] if internal else set())
                count += 1
    return count


def check_petals(p, center, leaves):
    labels = [center, *(v for pair in leaves for v in pair)]
    assert len(labels) == len(set(labels))
    assert all((center+sum(pair)) % (p-1) == 2 for pair in leaves)
    zero_ratios = []
    for t in range(2, (p+1)//2):
        odd = [(pow(t-1, l, p) - pow(t+1, l, p)) % p for l in labels]
        rows = []
        for i in range(1, len(labels)):
            row = [0] * len(labels)
            row[0], row[i] = odd[i], -odd[0]
            rows.append(row)
        assert all(sum(x*y for x, y in zip(row, odd)) % p == 0 for row in rows)
        if odd[0]:
            assert rank(rows, p) == len(labels)-1
            assert rank(rows + [[1] + [0]*(len(labels)-1)], p) == len(labels)
        else:
            zero_ratios.append(t)
            assert rank(rows, p) <= 1
    assert len(zero_ratios) == (gcd(center, p-1)-2)//2
    return {"p": p, "center": center, "leaves": leaves, "zero_ratios": zero_ratios}


def main():
    residuals = check_residuals()
    petals = [
        check_petals(37, 10, [(4, 24), (6, 22), (8, 20), (12, 16)]),
        check_petals(37, 6, [(8, 24), (12, 20)]),
    ]
    sources = (
        "CUP_RESIDUAL_STRUCTURE_AND_PETALS.md", "cup_residual_structure_checks.py",
        "PURE_TRIANGLE_CUP_INCIDENCE.md", "QUADRATIC_CUP_ROW_PEELING.md",
        "MIXED_DEPTH_RESIDUE_CRITERION.md", "quadratic_cup_row_checks.py",
        "finite_field_cup_row_checks.py",
    )
    report = {
        "scope": "Synthetic graphs and rows only. No actual cup values computed.",
        "residuals_checked": residuals, "petal_profiles": petals, "full_FLT_proved": False,
        "input_sha256": {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest() for name in sources},
    }
    (ROOT / "cup_residual_structure_checks.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps({"residuals_checked": residuals, "petal_profiles": petals}))


if __name__ == "__main__":
    main()

"""Check the two-column classification and synthetic extra-edge boundaries."""

import hashlib
import json
from itertools import combinations
from math import comb
from pathlib import Path

from sympy import primerange

from finite_field_cup_row_checks import rank
from pure_triangle_cup_checks import columns, minor


ROOT = Path(__file__).resolve().parent


def check_pairs():
    small = []
    large_checks = 0
    complement_checks = 0
    for p in primerange(7, 132):
        h = (p-1)//2
        witnesses = []
        for i, j in combinations(range(1, h), 2):
            witness = minor(columns(p, i, j), p)
            assert (witness is None) == ((i, j) == (1, 2))
            if h < 15 and witness is not None:
                witnesses.append({"pair": [i, j], "minor": witness})
            if h >= 15:
                large_checks += 1
        if h < 15:
            small.append({"p": p, "witnesses": witnesses, "dependent_pairs": [[1, 2]]})
        else:
            for a in range(1, 6):
                for s in range(h):
                    weight = h-a
                    direct = comb(2*weight, 2*s+1) if s < weight else 0
                    assert (direct + comb(2*a+2*s+1, 2*a)) % p == 0
                    complement_checks += 1
    return small, large_checks, complement_checks


def leaf_matrix(p, t, leaves, edges):
    matrix = [[0]*len(leaves) for _ in leaves]
    for i, j, coefficient in edges:
        weight = (2-leaves[i]-leaves[j]) % (p-1)
        assert weight != 0
        value = coefficient * (pow(t-1, weight, p)-pow(t+1, weight, p)) % p
        matrix[i][j], matrix[j][i] = value, -value
    return matrix


def check_matching():
    p, center, leaves = 37, 10, [4, 24, 6, 22]
    assert all((center+leaves[i]+leaves[i+1]) % (p-1) == 2 for i in (0, 2))
    baseline = [(0, 1, 3), (2, 3, 5)]
    good = [t for t in range(2, p-1) if pow(t-1, center, p) != pow(t+1, center, p)]
    one_edge = baseline + [(0, 2, 7)]
    two_sharing = one_edge + [(0, 3, 9)]
    for edges in (one_edge, two_sharing):
        for t in good:
            assert rank(leaf_matrix(p, t, leaves, edges), p) == 4
    t = next(t for t in good if pow(t-1, 28, p) != pow(t+1, 28, p))
    matrix = leaf_matrix(p, t, leaves, one_edge + [(1, 3, 1)])
    factor = matrix[0][1]*matrix[2][3] * pow(matrix[0][2]*matrix[1][3], -1, p) % p
    two_disjoint = one_edge + [(1, 3, factor)]
    assert factor != 0 and rank(leaf_matrix(p, t, leaves, two_disjoint), p) == 2
    return {
        "p": p, "center": center, "leaves": leaves, "good_ratio_count": len(good),
        "one_extra_edge": one_edge, "two_sharing_extra_edges": two_sharing,
        "cancellation_control": {"ratio": t, "edges": two_disjoint, "rank": 2},
    }


def main():
    small, large, complements = check_pairs()
    matching = check_matching()
    sources = (
        "CUP_PURE_ROW_AND_UNIQUE_MATCHING.md", "cup_pure_row_matching_checks.py",
        "CUP_CENTER_ZERO_RATIOS.md", "PURE_TRIANGLE_CUP_INCIDENCE.md",
        "pure_triangle_cup_checks.py", "finite_field_cup_row_checks.py",
    )
    report = {
        "scope": "Finite coefficient certificates and synthetic graph checks only.",
        "small_prime_profiles": small, "larger_pairs_checked": large,
        "complement_coefficients_checked": complements, "matching": matching,
        "full_FLT_proved": False,
        "input_sha256": {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest() for name in sources},
    }
    (ROOT / "cup_pure_row_matching_checks.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps({
        "small_pair_minors": sum(len(profile["witnesses"]) for profile in small),
        "larger_pairs_checked": large, "complement_coefficients_checked": complements,
        "matching": matching,
    }))


if __name__ == "__main__":
    main()

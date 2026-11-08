"""Finite checks of cup row rigidity and of the joint rank on synthetic graphs."""

import hashlib
import json
from itertools import combinations
from pathlib import Path


ROOT = Path(__file__).resolve().parent


def rank(rows, p):
    pivots = {}
    for row in rows:
        row = [entry % p for entry in row]
        for index in range(len(row)):
            entry = row[index]
            if not entry:
                continue
            if index in pivots:
                row = [
                    value - entry * pivot_value
                    for value, pivot_value in zip(row, pivots[index])
                ]
                row = [value % p for value in row]
            else:
                inverse = pow(entry, -1, p)
                pivots[index] = [value * inverse % p for value in row]
                break
    return len(pivots)


def homogeneous_edge(p, q, weight, a, b):
    exponent = (q - weight) % (p - 1)
    return (
        (pow(a, exponent, p) - pow(b, exponent, p))
        * (pow(b - a, weight, p) - pow(a, weight, p) - pow(b, weight, p))
    ) % p


def reflection_value(p, q, weight, a, b):
    ratio = a * pow(b, -1, p) % p
    return pow(b, q, p) * (pow(ratio, weight, p) - pow(1 - ratio, weight, p)) % p


def check_single_rows(p):
    weights = range(2, p - 1, 2)
    vertices = range(1, (p + 1) // 2)
    reflection_identities = 0
    blocks = []
    for q in range(0, p - 1, 2):
        def edge(a, b):
            return [homogeneous_edge(p, q, weight, a, b) for weight in weights]

        for a in range(1, p):
            for b in range(1, p):
                difference = (pow(a, q, p) - pow(b, q, p)) % p
                for weight, value in zip(weights, edge(a, b)):
                    forward = reflection_value(p, q, weight, a, b)
                    reverse = reflection_value(p, q, weight, b, a)
                    assert (forward - reverse - difference) % p == value
                    assert (reflection_value(p, q, weight, b - a, b) + forward) % p == 0
                    reflection_identities += 1
        odd_rows = [
            [left - right for left, right in zip(edge(a, b), edge(a, -b))]
            for a, b in combinations(vertices, 2)
        ]
        cyclic_rows = [
            [x + y + z for x, y, z in zip(edge(1, a), edge(a, b), edge(b, 1))]
            for a, b in combinations(range(2, (p + 1) // 2), 2)
        ]
        odd_rank = rank(odd_rows, p)
        joint_rank = rank(odd_rows + cyclic_rows, p)
        assert joint_rank == len(weights) - int(q in weights)
        blocks.append({"q": q, "odd_rank": odd_rank, "joint_rank": joint_rank})
    return {"p": p, "blocks": blocks, "reflection_identities": reflection_identities}


def check_graph(p, labels, deep, edges):
    vertices = range(1, (p + 1) // 2)
    slots = [(k, a) for k in deep for a in vertices if a != 1]
    coefficients = {(i, j): value for i, j, value in edges}
    coefficients.update({(j, i): -value for i, j, value in edges})
    neighbors = {k for i, j, _ in edges for k in (i, j)}

    def row(test, a, b):
        values = {}
        for k in deep:
            weight = (2 - k - test) % (p - 1)
            coefficient = coefficients.get((test, k), 0)
            assert not coefficient or weight != 0
            if not coefficient:
                continue
            entry = coefficient * (
                pow(b - a, weight, p) - pow(a, weight, p) - pow(b, weight, p)
            )
            values[k, abs(a)] = entry
            values[k, abs(b)] = -entry
        return [values.get(slot, 0) for slot in slots]

    odd_rows = []
    cyclic_rows = []
    for test in labels:
        for a, b in combinations(vertices, 2):
            odd_rows.append([x - y for x, y in zip(row(test, a, b), row(test, a, -b))])
            if a != 1:
                cyclic_rows.append([
                    x + y + z for x, y, z in zip(row(test, 1, a), row(test, a, b), row(test, b, 1))
                ])
    direct_rank = rank(odd_rows + cyclic_rows, p)
    assert direct_rank == (len(vertices) - 1) * len(neighbors.intersection(deep))
    return {
        "p": p, "labels": labels, "deep": deep, "edges": edges,
        "columns": len(slots), "odd_rank": rank(odd_rows, p), "joint_rank": direct_rank,
    }


def main():
    profiles = [check_single_rows(p) for p in (5, 7, 11, 13, 17, 19, 23, 29, 37)]
    graph_profiles = [
        check_graph(37, [26, 10, 24, 22], [26, 10, 24, 22],
                    [(26, 10, 3), (10, 24, 5), (10, 22, 7)]),
        check_graph(17, [2, 4, 6, 8, 10], [2, 4, 6, 8, 10],
                    [(2, 4, 3), (4, 6, 5), (6, 8, 7), (8, 2, 2)]),
        check_graph(17, [2, 4, 6, 8], [2, 8],
                    [(2, 4, 3), (4, 6, 5), (6, 2, 7)]),
        check_graph(11, [2, 4, 6], [2, 4, 6], []),
    ]
    assert graph_profiles[0]["odd_rank"] < graph_profiles[0]["joint_rank"]
    inputs = (
        "FINITE_FIELD_CUP_ROW_RIGIDITY.md",
        "CYCLIC_CUP_ELIMINATION_AND_ISOTROPIC_DEEP_SPACE.md",
        "JOINT_CUP_CONFIGURATION_AND_FOURIER_BLOCKS.md",
        "finite_field_cup_row_checks.py",
    )
    report = {
        "scope": "Finite checks only. Graphs are synthetic, not global cup values.",
        "single_row_profiles": profiles,
        "graph_profiles": graph_profiles,
        "input_sha256": {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest() for name in inputs},
        "full_FLT_proved": False,
    }
    (ROOT / "finite_field_cup_row_checks.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps({
        "single_row_blocks": sum(len(item["blocks"]) for item in profiles),
        "reflection_identities": sum(item["reflection_identities"] for item in profiles),
        "graph_ranks": [
            [item["odd_rank"], item["joint_rank"], item["columns"]] for item in graph_profiles
        ],
    }))


if __name__ == "__main__":
    main()

"""Exact finite checks of the vector-valued joint cup kernel theorem.

Every tensor here is synthetic. No unknown arithmetic cup value is computed.
The arithmetic spectrum census reuses the previous independently rebuilt list.
"""

from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
import random

from flint import nmod_mat


ROOT = Path(__file__).resolve().parent


def rank(rows, columns, p):
    if not rows or not columns:
        return 0
    return nmod_mat([[x % p for x in row] for row in rows], p).rank()


def null_basis(rows, columns, p):
    """Small independent Gaussian nullspace implementation."""
    a = [[x % p for x in row] for row in rows]
    pivots = []
    r = 0
    for c in range(columns):
        hit = next((i for i in range(r, len(a)) if a[i][c]), None)
        if hit is None:
            continue
        a[r], a[hit] = a[hit], a[r]
        scale = pow(a[r][c], -1, p)
        a[r] = [x * scale % p for x in a[r]]
        for i in range(len(a)):
            if i != r and a[i][c]:
                scale = a[i][c]
                a[i] = [(x - scale * y) % p for x, y in zip(a[i], a[r])]
        pivots.append(c)
        r += 1
        if r == len(a):
            break
    basis = []
    for c in range(columns):
        if c not in pivots:
            v = [0] * columns
            v[c] = 1
            for i, pivot in enumerate(pivots):
                v[pivot] = -a[i][c] % p
            assert all(sum(x * y for x, y in zip(row, v)) % p == 0 for row in rows)
            basis.append(v)
    assert len(basis) == columns - rank(rows, columns, p)
    return basis


def tensor(p, labels, edges):
    """labels lists one character per basis vector, allowing repetitions."""
    d = len(labels)
    matrices = {}
    for i, j, value in edges:
        assert i != j
        l = (2 - labels[i] - labels[j]) % (p - 1)
        assert l and l % 2 == 0
        mat = matrices.setdefault(l, [[0] * d for _ in range(d)])
        mat[i][j] = (mat[i][j] + value) % p
        mat[j][i] = (mat[j][i] - value) % p
    return matrices


def check_model(p, labels, matrices, name):
    d = len(labels)
    h = (p - 1) // 2
    vertices = list(range(1, h + 1))
    assert all(k % 2 == 0 and 0 <= k < p - 1 for k in labels)
    for l, mat in matrices.items():
        assert 0 < l < p - 1 and l % 2 == 0
        for i in range(d):
            assert not mat[i][i] % p
            for j in range(d):
                assert (mat[i][j] + mat[j][i]) % p == 0
                assert not mat[i][j] % p or (labels[i] + labels[j] + l - 2) % (p - 1) == 0

    stacked = [row for mat in matrices.values() for row in mat]
    radical = null_basis(stacked, d, p)
    zdim = len(radical)
    character_radicals = {}
    for k in sorted(set(labels)):
        indices = [i for i, value in enumerate(labels) if value == k]
        rows = [[row[i] for i in indices] for row in stacked]
        character_radicals[k] = len(indices) - rank(rows, len(indices), p)
    assert sum(character_radicals.values()) == zdim

    slots = [(i, a) for i in range(d) for a in vertices if a != 1]
    positions = {slot: index for index, slot in enumerate(slots)}
    columns = len(slots)

    def edge(test, a, b):
        row = [0] * columns
        for l, mat in matrices.items():
            g = (pow(b - a, l, p) - pow(a, l, p) - pow(b, l, p)) % p
            for i in range(d):
                coefficient = mat[test][i] * g % p
                for vertex, sign in ((abs(a), 1), (abs(b), -1)):
                    if vertex != 1:
                        index = positions[i, vertex]
                        row[index] = (row[index] + sign * coefficient) % p
        return row

    difference_rows, triangle_rows = [], []
    for test in range(d):
        for a, b in combinations(vertices, 2):
            ab, anegb = edge(test, a, b), edge(test, a, -b)
            difference_rows.append([(x - y) % p for x, y in zip(ab, anegb)])
            if a != 1:
                onea, bone = edge(test, 1, a), edge(test, b, 1)
                triangle_rows.append([(x + y + z) % p for x, y, z in zip(onea, ab, bone)])
    joint_rows = difference_rows + triangle_rows
    direct_rank = rank(joint_rows, columns, p)
    expected_rank = (h - 1) * (d - zdim)
    assert direct_rank == expected_rank

    # Explicitly verify every predicted anchored kernel generator, not just rank.
    kernel_evaluations = 0
    for v in radical:
        for a in vertices[1:]:
            active_columns = [(positions[i, a], value) for i, value in enumerate(v) if value]
            for row in joint_rows:
                assert sum(row[c] * value for c, value in active_columns) % p == 0
                kernel_evaluations += 1

    # A separate Fourier-block construction on the unanchored function space.
    fourier_ranks = []
    for m in range(0, p - 1, 2):
        def modal_edge(test, a, b):
            return [sum(
                mat[test][i]
                * (pow(a, (labels[i] - m) % (p - 1), p)
                   - pow(b, (labels[i] - m) % (p - 1), p))
                * (pow(b - a, l, p) - pow(a, l, p) - pow(b, l, p))
                for l, mat in matrices.items()
            ) % p for i in range(d)]

        rows = []
        for test in range(d):
            for a, b in combinations(vertices, 2):
                ab, anegb = modal_edge(test, a, b), modal_edge(test, a, -b)
                rows.append([(x - y) % p for x, y in zip(ab, anegb)])
                if a != 1:
                    onea, bone = modal_edge(test, 1, a), modal_edge(test, b, 1)
                    rows.append([(x + y + z) % p for x, y, z in zip(onea, ab, bone)])
        r = rank(rows, d, p)
        dim_vm = labels.count(m)
        assert r == d - zdim - dim_vm + character_radicals.get(m, 0)
        fourier_ranks.append(r)
    assert sum(fourier_ranks) == direct_rank
    return {
        "name": name, "synthetic": True, "p": p, "labels_per_basis_vector": labels,
        "unit_matrix_ranks": {str(l): rank(mat, d, p) for l, mat in matrices.items()},
        "radical_dimension": zdim, "character_radical_dimensions": character_radicals,
        "columns": columns, "difference_rank": rank(difference_rows, columns, p),
        "joint_rank": direct_rank, "predicted_rank": expected_rank,
        "fourier_ranks": fourier_ranks, "kernel_generator_row_evaluations": kernel_evaluations,
    }


def census():
    source = json.loads((ROOT / "general_root_ideal_cup_correction_checks.json").read_text(encoding="utf-8"))
    rows = source["actual_spectra"]["rows"]
    exceptions = []
    distinct_failures = []
    for row in rows:
        p, j = row["p"], row["indices"]
        assert not ({(a + b) % (p - 1) for a in j for b in j} & set(j))
        triples = [t for t in combinations_with_replacement(j, 3) if (sum(t) - 2) % (p - 1) == 0]
        distinct = [t for t in combinations(j, 3) if (sum(t) - 2) % (p - 1) == 0]
        if triples:
            exceptions.append({"p": p, "indices": j, "unordered_resonances": triples})
        if distinct:
            distinct_failures.append({"p": p, "triples": distinct})
    assert len(rows) == 497
    assert [item["p"] for item in exceptions] == [1217, 9829]
    assert not distinct_failures
    return {
        "source": "general_root_ideal_cup_correction_checks.json",
        "independent_Bernoulli_rebuild_this_run": False,
        "irregular_spectra": len(rows), "strong_even_isotropy_passes": len(rows) - len(exceptions),
        "repeated_label_exceptions": exceptions, "distinct_label_failures": distinct_failures,
    }


def main():
    rng = random.Random(20261113)
    models = []
    examples = [
        ("odd-dimensional joint detection", [4, 10, 16], [(0, 1, 1), (1, 2, 1)]),
        ("nonisolated labels with hidden radical", [4, 4, 10], [(0, 2, 1)]),
        ("self-character block removes radical", [4, 4, 10], [(0, 2, 1), (0, 1, 1)]),
    ]
    for name, labels, edges in examples:
        j = set(labels)
        assert not ({(a + b) % 36 for a in j for b in j} & j)
        assert all((a + b + c - 2) % 36 for a in j for b in j for c in j)
        model = check_model(37, labels, tensor(37, labels, edges), name)
        assert all(r < len(labels) for r in model["unit_matrix_ranks"].values())
        models.append(model)
    assert [x["radical_dimension"] for x in models] == [0, 1, 0]
    assert [x["joint_rank"] for x in models] == [51, 34, 51]

    for p in (7, 11, 13, 17, 19, 23):
        for number in range(6):
            dimension = 1 + number % 4
            labels = [rng.randrange((p - 1) // 2) * 2 for _ in range(dimension)]
            if number == 4:
                labels = [2, 2, 2]
                dimension = 3
            edges = [(i, j, rng.randrange(1, p)) for i, j in combinations(range(dimension), 2)
                     if (2 - labels[i] - labels[j]) % (p - 1) and rng.randrange(3)]
            models.append(check_model(p, labels, tensor(p, labels, edges), f"seeded tensor {p}/{number}"))

    # Weight-zero forbidden input: this pair can have no real-unit block.
    models.append(check_model(37, [4, 34], {}, "weight-zero pair is undetectable"))
    dependencies = [
        "GENERAL_JOINT_CUP_RADICAL.md", "verify_general_joint_cup_radical.py",
        "GENERAL_ROOT_IDEAL_CUP_CORRECTION.md", "FINITE_FIELD_CUP_ROW_RIGIDITY.md",
        "general_root_ideal_cup_correction_checks.json",
    ]
    report = {
        "scope": "Exact finite linear algebra and spectrum checks; synthetic tensors only.",
        "models": models, "actual_spectrum_census": census(),
        "arithmetic_cup_blocks_computed": False, "universal_common_radical_zero_proved": False,
        "new_continuous_exponent_range": False, "full_FLT_proved": False,
        "source_sha256": {name: sha256((ROOT / name).read_bytes()).hexdigest() for name in dependencies},
    }
    (ROOT / "general_joint_cup_radical_checks.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({"models": len(models), "joint_ranks_first_three": [x["joint_rank"] for x in models[:3]],
                      "fourier_blocks": sum(len(x["fourier_ranks"]) for x in models),
                      "kernel_generator_row_evaluations": sum(x["kernel_generator_row_evaluations"] for x in models),
                      "spectrum_census": report["actual_spectrum_census"]}, ensure_ascii=False))


if __name__ == "__main__":
    main()

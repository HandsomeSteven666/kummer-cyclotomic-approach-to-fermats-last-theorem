"""Exhaust the coefficients of a fixed synthetic five-direction model."""

import hashlib
import json
from itertools import combinations, product
from pathlib import Path

from sympy import Matrix, expand, symbols

from finite_field_cup_row_checks import rank


ROOT = Path(__file__).resolve().parent
P = 37
LABELS = (10, 4, 24, 6, 22)
WEIGHTS = (*LABELS, 28, 28)
COFACTOR_INDICES = [tuple(j for j in range(5) if j != i) for i in range(5)]
ROW_PAIRS = tuple(combinations(range(5), 2))


def cup_matrix(coefficients, weights):
    alpha, beta, gamma, delta = coefficients
    k, a, b, c, d, left, right = weights
    return [
        [0, alpha*b, -alpha*a, beta*d, -beta*c],
        [-alpha*b, 0, alpha*k, gamma*left, 0],
        [alpha*a, -alpha*k, 0, 0, delta*right],
        [-beta*d, -gamma*left, 0, 0, beta*k],
        [beta*c, 0, -delta*right, -beta*k, 0],
    ]


def pfaffian_vector(matrix):
    values = []
    for i, (a, b, c, d) in enumerate(COFACTOR_INDICES):
        value = matrix[a][b]*matrix[c][d] - matrix[a][c]*matrix[b][d] + matrix[a][d]*matrix[b][c]
        values.append((-1)**i * value)
    return values


def multiply(matrix, vector):
    return [sum(x*y for x, y in zip(row, vector)) % P for row in matrix]


def ratio_data(t):
    odd = [(pow(t-1, l, P) - pow(t+1, l, P)) % P for l in WEIGHTS]
    affine = [(pow(t-1, l, P) - 1 - pow(t, l, P)) % P for l in WEIGHTS]
    inverse = [pow(1-pow(t, l, P), -1, P) for l in LABELS]
    return odd, affine, inverse


def obstruction(coefficients, data):
    odd, affine, inverse = data
    matrix = cup_matrix(coefficients, odd)
    v = [entry % P for entry in pfaffian_vector(matrix)]
    assert not any(multiply(matrix, v))
    if not any(v):
        return None, True, True
    x = [a*b % P for a, b in zip(v, inverse)]
    lhs = multiply(cup_matrix(coefficients, [*x, 0, 0]), v)
    rhs = multiply(cup_matrix(coefficients, affine), v)
    for i, j in ROW_PAIRS:
        determinant = (lhs[i]*rhs[j] - lhs[j]*rhs[i]) % P
        if determinant:
            return {"rows": [i, j], "minor": determinant}, not v[0], False
    if not any(lhs) and any(rhs):
        row = next(i for i, entry in enumerate(rhs) if entry)
        return {"zero_lhs_row": row, "rhs": rhs[row]}, not v[0], False
    return None, not v[0], False


def main():
    alpha, beta, gamma, delta, *weights = symbols("alpha beta gamma delta k a b c d L N")
    symbolic = cup_matrix((alpha, beta, gamma, delta), weights)
    vector = pfaffian_vector(symbolic)
    assert all(expand(entry) == 0 for entry in Matrix(symbolic)*Matrix(vector))
    assert expand(vector[0] - (alpha*beta*weights[0]**2-gamma*delta*weights[5]*weights[6])) == 0
    remaining = []
    leaf_singular = 0
    full_singular = 0
    data2 = ratio_data(2)
    for y, z, w in product(range(1, P), repeat=3):
        coefficients = (1, y, z, w)
        witness, leaf_drop, full_drop = obstruction(coefficients, data2)
        leaf_singular += leaf_drop
        full_singular += full_drop
        if witness is None:
            remaining.append(coefficients)
    assert len(remaining) == 1
    data3 = ratio_data(3)
    final_witness = obstruction(remaining[0], data3)[0]
    assert final_witness is not None
    old_control = (3, 5, 7, 18)
    old_witness, leaf_drop, full_drop = obstruction(old_control, data2)
    assert old_witness is not None and leaf_drop and not full_drop
    matrix = cup_matrix(old_control, data2[0])
    assert rank(matrix, P) == 4 and rank([row[1:] for row in matrix[1:]], P) == 2
    sources = (
        "CUP_RANK_ONE_AVERAGED_OBSTRUCTION.md", "cup_rank_one_average_checks.py",
        "CUP_PURE_ROW_AND_UNIQUE_MATCHING.md", "finite_field_cup_row_checks.py",
    )
    report = {
        "scope": "Synthetic labels and coefficients only.",
        "p": P, "labels": LABELS, "coefficient_tuples": (P-1)**3,
        "ratio_2": {"excluded": (P-1)**3-len(remaining), "leaf_rank_drop": leaf_singular,
                    "full_rank_drop": full_singular},
        "ratio_3_final": {"coefficients": remaining[0], "certificate": final_witness},
        "previous_cancellation": {"coefficients": old_control, "certificate": old_witness},
        "full_FLT_proved": False,
        "input_sha256": {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest() for name in sources},
    }
    (ROOT / "cup_rank_one_average_checks.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps({name: report[name] for name in ("coefficient_tuples", "ratio_2", "ratio_3_final", "previous_cancellation")}))


if __name__ == "__main__":
    main()

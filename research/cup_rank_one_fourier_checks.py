"""Replay the five-label scan and independently verify its second stage."""

import hashlib
import json
import random
import shutil
import subprocess
import tempfile
from pathlib import Path

from finite_field_cup_row_checks import rank


ROOT = Path(__file__).resolve().parent
P = 37
ACTIVE = (10, 4, 24, 6, 22)
OUTSIDE = (8, 12, 28)
MODES = range(0, P-1, 2)
H = range(1, (P+1)//2)


def matrix(coefficients, field):
    beta, ac, ad, bc, bd = coefficients
    edges = ((0, 1, 1), (0, 2, -1), (0, 3, beta), (0, 4, -beta),
             (1, 2, 1), (1, 3, ac), (1, 4, ad), (2, 3, bc), (2, 4, bd),
             (3, 4, beta))
    result = [[0]*5 for _ in ACTIVE]
    for i, j, coefficient in edges:
        weight = (2-ACTIVE[i]-ACTIVE[j]) % (P-1)
        result[i][j] = coefficient*field.get(weight, 0) % P
        result[j][i] = -result[i][j] % P
    return result


def apply(rows, vector):
    return [sum(a*b for a, b in zip(row, vector)) % P for row in rows]


def null_vector(rows):
    work = [row[:] for row in rows]
    pivots = []
    for col in range(5):
        idx = len(pivots)
        pivot = next((r for r in range(idx, 5) if work[r][col]), None)
        if pivot is None:
            continue
        work[idx], work[pivot] = work[pivot], work[idx]
        inverse = pow(work[idx][col], -1, P)
        work[idx] = [x*inverse % P for x in work[idx]]
        for r in range(5):
            if r != idx:
                scale = work[r][col]
                work[r] = [(x-scale*y) % P for x, y in zip(work[r], work[idx])]
        pivots.append(col)
    if len(pivots) != 4:
        return None
    free = next(col for col in range(5) if col not in pivots)
    v = [0]*5
    v[free] = 1
    for idx, col in enumerate(pivots):
        v[col] = -work[idx][free] % P
    assert apply(rows, v) == [0]*5
    return v


def fields(t):
    labels = ACTIVE + OUTSIDE
    return (
        {l: (pow(t-1, l, P)-pow(t+1, l, P)) % P for l in labels},
        {l: (pow(t-1, l, P)-1-pow(t, l, P)) % P for l in labels},
    )


def excludes(coefficients, t):
    odd, affine = fields(t)
    v = null_vector(matrix(coefficients, odd))
    if v is None:
        return False
    mean = {l: v[i]*pow(1-pow(t, l, P), -1, P) % P for i, l in enumerate(ACTIVE)}
    lhs = apply(matrix(coefficients, mean), v)
    rhs = apply(matrix(coefficients, affine), v)
    return rank([lhs, rhs], P) > rank([lhs], P)


def run_scan():
    compiler = shutil.which("g++")
    assert compiler is not None
    with tempfile.TemporaryDirectory(prefix="cup-five-") as directory:
        executable = Path(directory)/"cup_five_graph_scan.exe"
        subprocess.run([compiler, "-std=c++17", "-O3", str(ROOT/"cup_five_graph_scan.cpp"),
                        "-o", str(executable)], check=True)
        raw = subprocess.check_output([str(executable), "--stage2"], text=True)
    lines = raw.splitlines()
    assert lines[0:2] == ["total 67469796", "ratio 2 remaining 2636"]
    assert lines[-1] == "ratio 3 remaining 0"
    survivors = [tuple(map(int, line.split()[1:])) for line in lines[2:-1]]
    assert len(survivors) == len(set(survivors)) == 2636
    assert all(not excludes(coefficients, 2) and excludes(coefficients, 3)
               for coefficients in survivors)
    return survivors


def verify_modes():
    rng = random.Random(37)
    coefficient_count = 0
    contractions = 0
    for parameters in ((5, 7, 9, 11, 18), (5, 7, 0, 0, 18), (3, 0, 0, 0, 0)):
        labels = ACTIVE + OUTSIDE
        coefficients = {
            l: {m: rng.randrange(P) if l in ACTIVE or l == m else 0 for m in MODES}
            for l in labels
        }
        z = {
            a: {l: sum(pow(a, (l-m) % (P-1), P)*coefficients[l][m] for m in MODES) % P
                for l in labels}
            for a in H
        }
        for t in range(2, (P+1)//2):
            odd, affine = fields(t)
            matrix_t = matrix(parameters, odd)
            v = null_vector(matrix_t)
            direct_odd, direct_affine = {}, {}
            for a in H:
                b = min(a*t % P, -a*t % P)
                scaled_diff = [(z[a][l]-z[b][l])*pow(a, -l, P) % P for l in ACTIVE]
                direct_odd[a] = apply(matrix_t, scaled_diff)
                if v is not None:
                    scaled_affine = {l: (z[a][l]*pow(a, -l, P)-affine[l]) % P for l in labels}
                    direct_affine[a] = apply(matrix(parameters, scaled_affine), v)
            for m in MODES:
                def projection(samples):
                    return [pow(len(H), -1, P)*sum(pow(a, m, P)*samples[a][r] for a in H) % P
                            for r in range(5)]

                expected_odd = apply(matrix_t, [
                    (1-pow(t, (l-m) % (P-1), P))*coefficients[l][m] for l in ACTIVE
                ])
                assert projection(direct_odd) == expected_odd
                if v is not None:
                    expected_affine = apply(matrix(parameters, {
                        l: coefficients[l][m] - int(m == 0)*affine[l] for l in labels
                    }), v)
                    assert projection(direct_affine) == expected_affine
                    if v[0]:
                        contraction = [
                            apply(matrix(parameters, {l: 1}), v) for l in ACTIVE
                        ]
                        assert rank(contraction, P) == 4
                        contractions += 1
                coefficient_count += 1
    return coefficient_count, contractions


def main():
    survivors = run_scan()
    characters, contractions = verify_modes()
    sources = (
        "CUP_RANK_ONE_FOURIER_REDUCTION.md", "cup_rank_one_fourier_checks.py",
        "cup_five_graph_scan.cpp", "CUP_RANK_ONE_AVERAGED_OBSTRUCTION.md",
        "finite_field_cup_row_checks.py",
    )
    report = {
        "scope": "Synthetic five-label profile and finite formula checks.",
        "p": P, "active": ACTIVE, "outside_weights": OUTSIDE,
        "coefficient_tuples": (P-1)*P**4,
        "ratio_2_survivors": survivors, "ratio_3_remaining": 0,
        "independent_survivor_replays": len(survivors),
        "fourier_blocks_checked": characters, "contraction_rank_checks": contractions,
        "full_FLT_proved": False,
        "input_sha256": {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest() for name in sources},
    }
    (ROOT/"cup_rank_one_fourier_checks.json").write_text(
        json.dumps(report, separators=(",", ":"))+"\n", encoding="utf-8"
    )
    print(json.dumps({name: report[name] for name in
                      ("coefficient_tuples", "independent_survivor_replays",
                       "ratio_3_remaining", "fourier_blocks_checked", "contraction_rank_checks")}))


if __name__ == "__main__":
    main()

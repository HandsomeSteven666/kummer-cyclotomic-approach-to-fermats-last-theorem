"""Verify the algebra and bounded arithmetic of the three-coordinate proof."""

import hashlib
import json
from itertools import combinations
from math import comb
from pathlib import Path

from sympy import expand, primerange, symbols

from finite_field_cup_row_checks import rank


ROOT = Path(__file__).resolve().parent


def columns(p, i, j):
    h = (p - 1) // 2

    def coefficient(weight, index):
        return comb(2 * weight, 2 * index + 1) if index < weight else 0

    return [
        (
            (coefficient(j, r) - coefficient(j, (r - i) % h)) % p,
            (coefficient(i, r) - coefficient(i, (r - j) % h)) % p,
        )
        for r in range(h)
    ]


def minor(rows, p):
    return next(
        ((r, s, value) for r, s in combinations(range(len(rows)), 2)
         if (value := (rows[r][0] * rows[s][1] - rows[s][0] * rows[r][1]) % p)),
        None,
    )


def verify_polynomial():
    n, d, x = symbols("n d x")
    numerator = (n-x-d-1)*(n-x-d-2)*(x+2)*(x+3) - (n-x-1)*(n-x-2)*(x+d+2)*(x+d+3)
    formula = d*(n+1)*(2*x*x+(2*d-2*n+8)*x-d*n+4*d-5*n+8)
    assert expand(numerator - formula) == 0


def verify_incidence_ranks(p, labels):
    pairs = list(combinations(range(3), 2))
    rows = []
    for t in range(2, (p+1)//2):
        odd = [(pow(t-1, l, p) - pow(t+1, l, p)) % p for l in labels]
        affine = [(pow(t-1, l, p) - 1 - pow(t, l, p)) % p for l in labels]
        for i, j in pairs:
            row = [0, 0, 0, odd[i] * affine[j] - odd[j] * affine[i]]
            row[i], row[j] = -odd[j], odd[i]
            rows.append(row)
    assert rank([row[:3] for row in rows], p) == 3
    return rank(rows, p)


def main():
    verify_polynomial()
    small_primes = []
    incidence_profiles = []
    uniform_witnesses = 0
    for p in primerange(5, 150):
        h = (p-1)//2
        if p >= 7:
            assert rank(columns(p, 1, 2), p) == 1
        p_small = []
        incidence_augmented_rank = {3: 0, 4: 0}
        for triple in combinations(range(1, h), 3):
            if sum(triple) % h != 1:
                continue
            i, j, k = triple
            if p < 23:
                for pair in combinations(triple, 2):
                    witness = minor(columns(p, *pair), p)
                    if witness:
                        p_small.append({"triple": triple, "pair": pair, "minor": witness})
                        break
                else:
                    raise AssertionError((p, triple))
            else:
                if k-i >= 4:
                    pair = i, k
                else:
                    assert i >= 3 and j <= h-3
                    pair = i, j
                assert rank(columns(p, *pair), p) == 2
                uniform_witnesses += 1
            if p < 60:
                incidence_augmented_rank[verify_incidence_ranks(p, [2*i, 2*j, 2*k])] += 1
        if p < 23:
            small_primes.append({"p": p, "witnesses": p_small})
        if p < 60:
            incidence_profiles.append({"p": p, "augmented_ranks": incidence_augmented_rank})
    assert sum(len(profile["witnesses"]) for profile in small_primes) == 12
    sources = (
        "PURE_TRIANGLE_CUP_INCIDENCE.md", "pure_triangle_cup_checks.py",
        "QUADRATIC_CUP_ROW_PEELING.md", "finite_field_cup_row_checks.py",
    )
    report = {
        "scope": "Scalar and synthetic checks. No global cup value is asserted.",
        "small_primes": small_primes,
        "uniform_witnesses": uniform_witnesses,
        "incidence_profiles": incidence_profiles,
        "full_FLT_proved": False,
        "input_sha256": {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest() for name in sources},
    }
    (ROOT / "pure_triangle_cup_checks.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps({
        "small_triples": sum(len(profile["witnesses"]) for profile in small_primes),
        "uniform_witnesses": uniform_witnesses,
        "incidence_ranks": {
            rank: sum(profile["augmented_ranks"][rank] for profile in incidence_profiles)
            for rank in (3, 4)
        },
    }))


if __name__ == "__main__":
    main()

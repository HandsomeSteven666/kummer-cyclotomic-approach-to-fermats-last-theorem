"""Finite checks of the good-ratio and projective-set arguments."""

import hashlib
import json
from itertools import combinations
from math import gcd
from pathlib import Path

from sympy import Poly, expand, primerange, symbols

from finite_field_cup_row_checks import rank


ROOT = Path(__file__).resolve().parent


def cayley(t, p):
    return (t-1)*pow(t+1, -1, p) % p


def check(p):
    modulus = p-1
    weights = range(2, modulus, 2)
    valid = range(2, p-1)
    powers = {(t, l): pow(t, l, p) for t in valid for l in weights}
    odd = {(t, l): (pow(t-1, l, p)-pow(t+1, l, p)) % p for t in valid for l in weights}
    good_pair_ranks = 0
    zero_sets = 0
    exceptional_rows = 0
    for k in weights:
        good = [t for t in valid if odd[t, k]]
        d = gcd(k, modulus)
        assert len(good) == modulus-d
        assert all(pow(t, -1, p) in good for t in good)
        for l in weights:
            if l != k:
                assert rank([(odd[t, k], odd[t, l]) for t in good], p) == 2
                good_pair_ranks += 1
        monomial_zeros = {t for t in valid if powers[t, k] == 1}
        odd_zeros = set(valid) - set(good)
        assert (monomial_zeros == odd_zeros) == (d in (2, 4))
        zero_sets += 1
        if d == 4:
            for t in odd_zeros:
                assert cayley(t, p) == t and pow(t, 2, p) == p-1
                for i, j in combinations((l for l in weights if l != k), 2):
                    if (k+i+j) % modulus != 2:
                        continue
                    for u, v in combinations((k, i, j), 2):
                        assert (1-powers[t, u])*odd[t, v] % p == 0
                        assert (1-powers[t, v])*odd[t, u] % p == 0
                    exceptional_rows += 1
    return {"p": p, "good_pair_ranks": good_pair_ranks,
            "zero_sets": zero_sets, "exceptional_rows": exceptional_rows}


def main():
    X, Y = symbols("X Y")
    for d in (4, 6, 8, 10):
        polynomial = Poly(expand((X*X-Y*Y)*((X-Y)**d-(X+Y)**d)), X, Y)
        assert polynomial.coeff_monomial(X**(d-1)*Y**3) == -d*(d-4)*(d+1)//3
    profiles = [check(p) for p in primerange(5, 114)]
    sources = (
        "CUP_CENTER_ZERO_RATIOS.md", "cup_center_zero_checks.py",
        "CUP_RESIDUAL_STRUCTURE_AND_PETALS.md", "PURE_TRIANGLE_CUP_INCIDENCE.md",
        "finite_field_cup_row_checks.py",
    )
    report = {
        "scope": "Finite-field checks only; no arithmetic cup values asserted.",
        "profiles": profiles,
        "full_FLT_proved": False,
        "input_sha256": {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest() for name in sources},
    }
    (ROOT / "cup_center_zero_checks.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps({
        name: sum(profile[name] for profile in profiles)
        for name in ("good_pair_ranks", "zero_sets", "exceptional_rows")
    }))


if __name__ == "__main__":
    main()

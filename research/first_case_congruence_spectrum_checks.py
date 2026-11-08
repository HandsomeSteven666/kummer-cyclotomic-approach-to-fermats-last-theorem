"""Check small-coset budgets and signed subgroup projections."""

import hashlib
import json
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

from sympy import Poly, cyclotomic_poly, primerange, primitive_root, symbols

from finite_field_cup_row_checks import rank


ROOT = Path(__file__).resolve().parent


@lru_cache(maxsize=None)
def compression(s):
    x = symbols("x")
    polynomial = Poly(cyclotomic_poly(2*s, x), x)
    coefficients = [Poly(x**j, x).rem(polynomial) for j in range(s)]
    return polynomial.degree(), sum(abs(int(a)) for f in coefficients for a in f.all_coeffs())


def quota(p, s, c, q):
    d, cost = compression(s)
    point_count = (p+q**d-1)//q**d-1
    return min(q//(2*c*cost), (point_count+2*s-1)//(2*s))


def absolute_residue(x, p):
    return min(x % p, -x % p)


def test_pair(p, s, g, counts):
    h = pow(g, (p-1)//(2*s), p)
    powers = [pow(h, j, p) for j in range(s)]
    assert pow(h, s, p) == p-1
    representative = {}
    orbit_weights = {}
    for x in range(1, p):
        if x in representative:
            continue
        signed = [absolute_residue(x*y, p) for y in powers]
        assert len(set(signed)) == s
        for a in signed:
            representative[a] = representative[p-a] = x
        orbit_weights[x] = sum(signed)
    costs = sorted(orbit_weights.values())
    d, cost = compression(s)
    for c in (1, 2, 3):
        k, q = max((quota(p, s, c, q), -q) for q in range(1, p))
        q = -q
        counts["quota_checks"] += 1
        if not k:
            continue
        counts["positive_quotas"] += 1
        assert 2*c*sum(costs[:k]) <= p-1
        boxes = defaultdict(list)
        for x in range(p):
            key = tuple(q*(x*y % p)//p for y in powers[:d])
            boxes[key].append(x)
        points = max(boxes.values(), key=len)
        seeds = sorted({representative[(x-points[0]) % p] for x in points[1:]})[:k]
        assert len(seeds) == k
        assert all(orbit_weights[x] <= ((p-1)//q)*cost for x in seeds)
        assert 2*c*sum(orbit_weights[x] for x in seeds) <= p-1

        for m in range(1, 2*s, 2):
            rows = []
            for r in range(c):
                for x in seeds:
                    full = [0]*(c*((p-1)//2))
                    for j in range(2*s):
                        value = x*pow(h, j, p) % p
                        a = absolute_residue(value, p)
                        sign = 1 if value == a else -1
                        column = r*((p-1)//2)+a-1
                        full[column] = (full[column]+sign*pow(h, -j*m, p)) % p
                    rows.append(full)
            assert rank(rows, p) == c*k
            counts["signed_projection_ranks"] += 1


def main():
    counts = Counter()
    for p in map(int, primerange(7, 1600)):
        g = int(primitive_root(p))
        for s in (2, 3, 4, 5, 6, 8, 9):
            if (p-1) % (2*s) == 0:
                test_pair(p, s, g, counts)
                counts["prime_subgroup_pairs"] += 1
    example = [2, *range(4, 1005, 4)]
    assert quota(1009, 2, 1, 10) == 2
    assert sum(k % 4 == 2 for k in example) == 1
    sources = ("FIRST_CASE_CONGRUENCE_SPECTRUM.md", "FIRST_CASE_FULL_THREE_ORBIT_RANK.md",
               "FIRST_CASE_TIED_POLE_RESIDUES.md", "FIRST_CASE_LOCAL_GLOBAL_PAIRING.md",
               "first_case_congruence_spectrum_checks.py", "finite_field_cup_row_checks.py")
    report = {
        "scope": "Finite coset and signed projection checks, not actual Fermat states.",
        "counts": dict(counts),
        "compression": {s: compression(s) for s in (2, 3, 4, 5, 6, 8, 9)},
        "synthetic_example": {"p": 1009, "size": len(example), "mod_4_class_2_size": 1},
        "full_FLT_proved": False,
        "input_sha256": {n: hashlib.sha256((ROOT/n).read_bytes()).hexdigest()
                         for n in sources},
    }
    (ROOT/"first_case_congruence_spectrum_checks.json").write_text(
        json.dumps(report, indent=2)+"\n", encoding="utf-8")
    print(dict(counts))


if __name__ == "__main__":
    main()

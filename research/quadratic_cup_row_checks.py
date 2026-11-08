"""Check row peeling, finite triangle ranks, and actual Bernoulli resonance."""

import hashlib
import json
from itertools import combinations
from math import comb
from pathlib import Path

from sympy import bernoulli, primerange

from finite_field_cup_row_checks import rank


ROOT = Path(__file__).resolve().parent


def peel(vertices, deep, edges, triples):
    remaining = set(deep)
    history = []
    while True:
        blocked = {
            test
            for triple in triples
            for test in triple
            if (set(triple) - {test}) <= remaining
        }
        clean = set(vertices) - blocked
        removed = {
            source
            for edge in edges
            for source in edge
            if source in remaining and (set(edge) - {source}) <= clean
        }
        if not removed:
            return {"steps": history, "remaining": sorted(remaining)}
        history.append({"blocked": sorted(blocked), "removed": sorted(removed)})
        remaining -= removed


def verify_peeling():
    triple = (4, 6, 8)  # weight sum = 2 modulo 16
    triangle = list(combinations(triple, 2))
    cases = {
        "two_deep_one_shallow": peel(triple, (4, 6), triangle, [triple]),
        "all_deep": peel(triple, triple, triangle, [triple]),
        "external_edge_breaks_core": peel(
            (*triple, 12), triple, triangle + [(4, 12)], [triple]
        ),
        "isolated": peel((*triple, 14), (4, 6, 14), triangle, [triple]),
    }
    assert cases["two_deep_one_shallow"]["steps"][0] == {"blocked": [8], "removed": [4, 6]}
    assert cases["all_deep"]["remaining"] == [4, 6, 8]
    assert cases["external_edge_breaks_core"]["steps"] == [
        {"blocked": [4, 6, 8], "removed": [4]},
        {"blocked": [4], "removed": [6, 8]},
    ]
    assert cases["isolated"]["remaining"] == [14]
    return cases


def verify_weight_two_support():
    count = 0
    for p in primerange(11, 160):
        h = (p - 1) // 2
        for b in range(3, h - 1):
            poly = [comb(2*b, 2*i+1) % p if i < b else 0 for i in range(h)]
            assert all(poly[:b])
            for shift in range(1, h):
                support = sum((poly[i] - poly[(i-shift) % h]) % p != 0 for i in range(h))
                assert support > 2
                count += 1
    return count


def verify_triangles(p):
    modulus = p - 1
    labels = range(2, modulus, 2)
    ratios = range(2, (p+1)//2)
    powers = {(a, l): pow(a, l, p) for a in ratios for l in range(0, modulus, 2)}
    odd = {(a, l): (pow(a-1, l, p) - pow(a+1, l, p)) % p for a in ratios for l in labels}
    triangle_count = 0
    block_count = 0
    for i, j, k in combinations(labels, 3):
        if (i+j+k) % modulus != 2:
            continue
        triangle_count += 1
        for m in range(0, modulus, 2):
            expected = 3 - int(m in (i, j, k))
            rows = []
            for a in ratios:
                x, y, z = (1 - powers[a, (l-m) % modulus] for l in (i, j, k))
                u, v, w = (odd[a, l] for l in (i, j, k))
                rows.extend(((0, w*y, -v*z), (-w*x, 0, u*z), (v*x, -u*y, 0)))
                if rank(rows, p) == expected:
                    break
            else:
                raise AssertionError((p, (i, j, k), m, rank(rows, p), expected))
            block_count += 1
    return {"p": p, "triangles": triangle_count, "blocks": block_count}


def actual_bernoulli_profiles():
    primes = list(primerange(5, 3001))
    numerators = {k: int(bernoulli(k).p) for k in range(2, primes[-1]-1, 2)}
    profiles = []
    for p in primes:
        irregular = [k for k in range(2, p-1, 2) if numerators[k] % p == 0]
        resonant = [t for t in combinations(irregular, 3) if sum(t) % (p-1) == 2]
        assert not resonant
        profiles.append({"p": p, "irregular_indices": irregular, "resonant_triples": resonant})
    assert next(item for item in profiles if item["p"] == 157)["irregular_indices"] == [62, 110]
    assert next(item for item in profiles if item["p"] == 491)["irregular_indices"] == [292, 336, 338]
    return profiles


def main():
    peeling = verify_peeling()
    support_checks = verify_weight_two_support()
    triangles = [verify_triangles(p) for p in primerange(5, 98)]
    actual = actual_bernoulli_profiles()
    sources = (
        "QUADRATIC_CUP_ROW_PEELING.md", "quadratic_cup_row_checks.py",
        "FINITE_FIELD_CUP_ROW_RIGIDITY.md", "finite_field_cup_row_checks.py",
        "CYCLIC_CUP_ELIMINATION_AND_ISOTROPIC_DEEP_SPACE.md",
    )
    report = {
        "scope": "Peeling and triangle ranks are synthetic; Bernoulli profiles are actual shallow indices.",
        "peeling": peeling, "weight_two_support_checks": support_checks,
        "triangle_profiles": triangles, "actual_bernoulli_profiles": actual,
        "actual_cup_values_computed": False, "full_FLT_proved": False,
        "input_sha256": {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest() for name in sources},
    }
    (ROOT / "quadratic_cup_row_checks.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps({
        "peeling_cases": len(peeling), "weight_two_support_checks": support_checks,
        "synthetic_triangles": sum(item["triangles"] for item in triangles),
        "triangle_blocks": sum(item["blocks"] for item in triangles),
        "actual_primes": len(actual),
        "actual_irregular_primes": sum(bool(item["irregular_indices"]) for item in actual),
        "actual_resonant_triples": sum(len(item["resonant_triples"]) for item in actual),
    }))


if __name__ == "__main__":
    main()

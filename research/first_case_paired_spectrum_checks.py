"""Finite checks of the even pole ranks and signed/unsigned projection pairing."""

import hashlib
import json
from collections import Counter
from itertools import combinations
from math import gcd, isqrt, lcm
from pathlib import Path

from sympy import primerange, primitive_root

from finite_field_cup_row_checks import rank
from first_case_full_three_orbit_checks import FACTORS
from first_case_tied_pole_checks import collapse_pairs, residue_groups


ROOT = Path(__file__).resolve().parent


def even_coefficients(v, i, p, budget):
    # Nonconstant coefficients of T d/dT log((T^i-v)(T^i-v^-1)).
    middle = -(v+pow(v, -1, p)) % p
    row = [0]*budget
    previous, current = 0, i*middle % p
    for k in range(i-1, budget, i):
        row[k] = current
        numerator = 2*i if k == i-1 else 0
        previous, current = current, (numerator-middle*current-previous) % p
    return row


def first_tie(indices, orders, exponents):
    h = lcm(*(orders[r] for r in indices))
    columns = [(r, h//orders[r]) for r in indices]
    _, signed = next(residue_groups(columns, orders, exponents))
    return [[abs(a) for a in row] for row in signed]


def main():
    counts = Counter()
    exceptional_pairs = []
    for p in map(int, primerange(7, 402)):
        g = int(primitive_root(p))
        logs = {pow(g, a, p): a for a in range(p-1)}
        n = (isqrt(1+4*((p-1)//3))-1)//2
        for v in range(2, p):
            parameters = [v, (1-pow(v, -1, p)) % p, pow(1-v, -1, p)]
            orbit = set(parameters + [pow(w, -1, p) for w in parameters])
            if len(orbit) != 6 or v != min(orbit):
                continue
            counts["six_point_orbits"] += 1
            divisors = [gcd(logs[w], p-1) for w in parameters]
            orders = [(p-1)//d for d in divisors]
            exponents = [logs[w]//d for w, d in zip(parameters, divisors)]
            collapse = {frozenset(pair) for pair in collapse_pairs(parameters, orders, p)}
            golden = any((w*w-w-1) % p == 0 for w in orbit)
            for indices in combinations(range(3), 2):
                rows = first_tie(indices, orders, exponents)
                counts["pairwise_even_residue_checks"] += 1
                if rank(rows, p) == 1 and frozenset(indices) not in collapse:
                    assert lcm(*orders) == 12 and p in FACTORS[12]
                    exceptional_pairs.append((p, v, [orders[r] for r in indices]))
            if not collapse and not golden:
                rows = first_tie(range(3), orders, exponents)
                if rank(rows, p) < 3:
                    assert p in FACTORS[lcm(*orders)]
                counts["triple_even_residue_checks"] += 1
            if lcm(*orders) in FACTORS:
                continue
            columns = [(r, i) for r in range(3) for i in range(1, n+1)]
            budget = 2*sum(i for _, i in columns)
            rows = [even_coefficients(parameters[r], i, p, budget) for r, i in columns]
            assert rank(rows, p) == len(columns)-(n//2 if golden else 0)
            counts["even_series_ranks"] += 1
            counts["golden_even_series_ranks"] += golden
            counts["non_golden_collapse_series_ranks"] += bool(collapse) and not golden

    # The two quotiented eigenspaces use the same even Bernoulli index class.
    for p in map(int, primerange(7, 402)):
        for modulus in range(4, p, 2):
            if (p-1) % modulus:
                continue
            for b in range(0, modulus, 2):
                even = [k for k in range(2, p-2, 2) if k % modulus == b]
                odd = [m for m in range(3, p-1, 2) if m % modulus == (1-b) % modulus]
                assert even == sorted(p-m for m in odd)
                counts["paired_index_classes"] += 1

    sources = ("FIRST_CASE_PAIRED_SPECTRUM.md", "FIRST_CASE_CONGRUENCE_SPECTRUM.md",
               "FIRST_CASE_FULL_THREE_ORBIT_RANK.md", "FIRST_CASE_LOCAL_GLOBAL_PAIRING.md",
               "first_case_paired_spectrum_checks.py", "first_case_tied_pole_checks.py",
               "first_case_full_three_orbit_checks.py", "finite_field_cup_row_checks.py")
    report = {
        "scope": "Finite-field even pole ranks and index pairing. No class-group computations.",
        "counts": dict(counts),
        "extra_even_pair_collisions": exceptional_pairs,
        "full_FLT_proved": False,
        "input_sha256": {n: hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in sources},
    }
    (ROOT/"first_case_paired_spectrum_checks.json").write_text(
        json.dumps(report, indent=2)+"\n", encoding="utf-8")
    print(dict(counts), exceptional_pairs)


if __name__ == "__main__":
    main()

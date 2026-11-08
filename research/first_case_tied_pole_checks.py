"""Check tied pole residues and selected rational series over finite fields."""

import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt, lcm
from pathlib import Path

from sympy import primerange, primitive_root

from finite_field_cup_row_checks import rank
from first_case_mixed_orbit_checks import polynomial_coefficients


ROOT = Path(__file__).resolve().parent


def collapse_pairs(parameters, orders, p):
    return {(low, high) for low in range(3) for high in range(3)
            if orders[low] % 2 == 1 and orders[high] == 2*orders[low]
            and parameters[low] in (pow(parameters[high], 2, p),
                                    pow(parameters[high], -2, p))}


def residue_groups(columns, orders, exponents):
    groups = defaultdict(list)
    for r, i in columns:
        groups[i*orders[r]].append((r, i))
    for group in groups.values():
        modulus = lcm(*(orders[r] for r, _ in group))
        units = [a for a in range(1, modulus) if gcd(a, modulus) == 1]
        rows = [[int(a % orders[r] == exponents[r])
                 - int(a % orders[r] == -exponents[r] % orders[r])
                 for a in units] for r, _ in group]
        yield group, rows


def main():
    counts = dict(six_point_orbits=0, nonempty_series_checks=0,
                  retained_distinct_index_ties=0, proportional_pairs=0)
    for p in map(int, primerange(7, 282)):
        generator = int(primitive_root(p))
        logs = {pow(generator, e, p): e for e in range(p-1)}
        for v in range(2, p):
            parameters = [v, (1-pow(v, -1, p)) % p, pow(1-v, -1, p)]
            orbit = set(parameters + [pow(w, -1, p) for w in parameters])
            if len(orbit) != 6 or v != min(orbit):
                continue
            divisors = [gcd(logs[w], p-1) for w in parameters]
            orders = [(p-1)//d for d in divisors]
            exponents = [logs[w]//d for w, d in zip(parameters, divisors)]
            collapses = collapse_pairs(parameters, orders, p)
            assert len(collapses) <= 1
            dropped = None
            delta = Fraction(3)
            if collapses:
                dropped, _ = next(iter(collapses))
                q = 2
            elif len(set(orders)) != 1:
                dropped = orders.index(min(orders))
                q = lcm(*orders)//orders[dropped]
            if dropped is not None:
                delta -= Fraction(1, q)

            n = max(0, isqrt((p-1)*delta.denominator//delta.numerator)-1)
            full = [(r, i) for r in range(3) for i in range(1, n+1)]
            # Check all types of pairwise ties at their first common order.
            for r, s in combinations(range(3), 2):
                weight = lcm(orders[r], orders[s])
                pair = [(r, weight//orders[r]), (s, weight//orders[s])]
                _, rows = next(residue_groups(pair, orders, exponents))
                proportional = rank(rows, p) == 1
                assert proportional == ((r, s) in collapses or (s, r) in collapses)
                counts["proportional_pairs"] += proportional
            columns = [(r, i) for r, i in full if r != dropped or i % q]
            budget = 2*sum(i for _, i in columns)
            assert len(columns) >= delta*n and budget <= p-1
            for group, rows in residue_groups(columns, orders, exponents):
                assert rank(rows, p) == len(group)
                counts["retained_distinct_index_ties"] += len({i for _, i in group}) > 1
            if columns:
                rows = [polynomial_coefficients(parameters[r], i, p, budget)
                        for r, i in columns]
                assert rank(rows, p) == len(columns)
                counts["nonempty_series_checks"] += 1
            counts["six_point_orbits"] += 1

    p, u, j = 19, 4, 1
    terms = [(u, j), (-u % p, j), (pow(u, -2, p), 2*j)]
    budget = 2*sum(i for _, i in terms)
    rows = [polynomial_coefficients(w, i, p, budget) for w, i in terms]
    assert all(sum(row) % p == 0 for row in zip(*rows))
    assert rank(rows, p) == 2
    sources = ("FIRST_CASE_TIED_POLE_RESIDUES.md", "first_case_tied_pole_checks.py",
               "FIRST_CASE_MIXED_ORBIT_POLES.md", "first_case_mixed_orbit_checks.py")
    report = {
        **counts,
        "scope": "Synthetic finite-field parameters, not actual Fermat states.",
        "dependent_three_column_example": {"p": p, "terms": terms, "rank": 2},
        "full_FLT_proved": False,
        "input_sha256": {n: hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in sources},
    }
    (ROOT/"first_case_tied_pole_checks.json").write_text(
        json.dumps(report, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in report.items() if k != "input_sha256"}))


if __name__ == "__main__":
    main()

"""Check weighted selections on order triples and finite-field orbit samples."""

import hashlib
import json
from fractions import Fraction
from itertools import combinations_with_replacement
from math import gcd, isqrt, lcm
from pathlib import Path

from sympy import primerange

from first_case_mixed_orbit_checks import order, polynomial_coefficients
from finite_field_cup_row_checks import rank


ROOT = Path(__file__).resolve().parent
LOWER = Fraction(13, 6)


def order_condition(orders):
    L = lcm(*orders)
    return all(pair == L or (L % 4 == 2 and pair == L//2)
               for pair in (lcm(orders[0], orders[1]), lcm(orders[0], orders[2]),
                            lcm(orders[1], orders[2])))


def rule(orders):
    high, middle, low = orders
    if high > middle == low:
        assert high == 2*middle and middle % 2 == 1
        return Fraction(7, 3), None
    divisors = [[e//gcd(e, d) for e in orders[:r] if e > d] for r, d in enumerate(orders)]
    density = Fraction(0)
    for row in divisors:
        allowed = 1 - sum(Fraction(1, q) for q in row)
        if len(row) == 2:
            allowed += Fraction(1, lcm(*row))
        density += allowed
    return density, divisors


def selected(orders, n, divisors):
    if divisors is None:
        changes = n//3
        result = [(0, i) for i in range(changes+1, n+1)]
        for r in (1, 2):
            result.extend((r, i) for i in range(1, n+1, 2))
            result.extend((r, 2*j) for j in range(1, changes+1))
        return result
    return [(r, i) for r, row in enumerate(divisors)
            for i in range(1, n+1) if all(i % q for q in row)]


def verify(orders, n, density, divisors):
    columns = selected(orders, n, divisors)
    products = {}
    for r, i in columns:
        d = orders[r]
        assert products.setdefault(i*d, (i, d)) == (i, d)
    assert len(set(columns)) == len(columns)
    assert len(columns) >= density*n-4
    assert 2*sum(i for _, i in columns) <= density*n*n+7*n
    return columns


def main():
    abstract = profiles = positive_budget = 0
    least_density = Fraction(3)
    for orders in combinations_with_replacement(range(3, 91), 3):
        if not order_condition(orders):
            continue
        ordered = orders[::-1]
        density, divisors = rule(ordered)
        assert LOWER <= density <= 3
        least_density = min(least_density, density)
        for n in (1, 7, 29, 60):
            verify(ordered, n, density, divisors)
        abstract += 1
    for p in map(int, primerange(7, 282)):
        for v in range(2, p):
            parameters = [v, (1-pow(v, -1, p)) % p, pow(1-v, -1, p)]
            orbit = set(parameters + [pow(w, -1, p) for w in parameters])
            if len(orbit) != 6 or v != min(orbit):
                continue
            assert (parameters[0]*parameters[1]*parameters[2]+1) % p == 0
            data = sorted(((order(w, p), w) for w in parameters), reverse=True)
            orders = [d for d, _ in data]
            assert order_condition(orders)
            density, divisors = rule(orders)
            n = max(0, isqrt(((p-1)*density.denominator)//density.numerator)-2)
            columns = verify(orders, n, density, divisors)
            budget = 2*sum(i for _, i in columns)
            assert budget <= p-1
            if columns:
                rows = [polynomial_coefficients(data[r][1], i, p, budget) for r, i in columns]
                assert rank(rows, p) == len(columns)
                positive_budget += 1
            profiles += 1
    sources = ("FIRST_CASE_WEIGHTED_POLE_BUDGET.md", "first_case_weighted_pole_checks.py",
               "FIRST_CASE_MIXED_ORBIT_POLES.md", "first_case_mixed_orbit_checks.py")
    report = {
        "scope": "Synthetic arithmetic checks, not actual Fermat states.",
        "abstract_order_triples": abstract, "six_point_orbits": profiles,
        "nonempty_rank_checks": positive_budget, "least_abstract_density": str(least_density),
        "full_FLT_proved": False,
        "input_sha256": {n: hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in sources},
    }
    (ROOT/"first_case_weighted_pole_checks.json").write_text(
        json.dumps(report, indent=2)+"\n", encoding="utf-8"
    )
    print(json.dumps({k: v for k, v in report.items() if k != "input_sha256"}))


if __name__ == "__main__":
    main()

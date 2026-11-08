"""Finite checks of the degree-budget and mixed-pole certificates."""

import hashlib
import json
from math import gcd, isqrt
from pathlib import Path

from sympy import primerange

from finite_field_cup_row_checks import rank


ROOT = Path(__file__).resolve().parent


def order(v, p):
    power = v
    degree = 1
    while power != 1:
        power = power*v % p
        degree += 1
    return degree


def selected(parameters, p):
    n = (isqrt(1+4*((p-1)//3))-1)//2
    ordered = sorted([(order(v, p), v) for v in parameters], reverse=True)
    columns = []
    for position, (d, v) in enumerate(ordered):
        divisors = [e//gcd(d, e) for e, _ in ordered[:position] if e > d]
        columns.extend((d, v, i) for i in range(1, n+1) if all(i % q for q in divisors))
    assert 2*sum(i for _, _, i in columns) <= p-1
    assert len(columns) >= n+(n+1)//2+2*(n//6)
    weights = {}
    for d, _, i in columns:
        previous = weights.setdefault(d*i, (d, i))
        assert previous == (d, i)
    return columns


def polynomial_coefficients(v, i, p, size):
    t = v*pow(v-1, -1, p) % p
    constant = t*(1-t) % p
    middle = (t*t+(1-t)**2) % p
    inverse = pow(constant, -1, p)
    coefficients = [0]*size
    previous, current = 0, i*(1-2*t)*inverse % p
    for index in range(i-1, size, i):
        coefficients[index] = current
        previous, current = current, (-middle*inverse*current-previous) % p
    return coefficients


def main():
    cases = total = 0
    for p in map(int, primerange(7, 102)):
        for v in range(2, p):
            other = [(1-pow(v, -1, p)) % p, pow(1-v, -1, p)]
            representatives = [v, *other]
            orbit = set(representatives + [pow(w, -1, p) for w in representatives])
            if len(orbit) != 6 or v != min(orbit):
                continue
            columns = selected(representatives, p)
            budget = 2*sum(i for _, _, i in columns)
            assert rank([polynomial_coefficients(w, i, p, budget) for _, w, i in columns], p) == len(columns)
            cases += 1
            total += len(columns)
    sources = ("FIRST_CASE_MIXED_ORBIT_POLES.md", "first_case_mixed_orbit_checks.py",
               "FIRST_CASE_ORBIT_RANK.md", "FIRST_CASE_LOCAL_GLOBAL_PAIRING.md")
    report = {
        "scope": "Synthetic finite-field parameters, not actual Fermat states.",
        "six_point_orbits": cases, "mixed_columns": total, "full_FLT_proved": False,
        "input_sha256": {n: hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in sources},
    }
    (ROOT/"first_case_mixed_orbit_checks.json").write_text(
        json.dumps(report, indent=2)+"\n", encoding="utf-8"
    )
    print(json.dumps({k: v for k, v in report.items() if k != "input_sha256"}))


if __name__ == "__main__":
    main()

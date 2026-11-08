"""Check original rational-series ranks and the quadratic lift equivalence."""

import hashlib
import json
from collections import Counter
from fractions import Fraction
from math import isqrt, lcm
from pathlib import Path

from sympy import primerange, sqrt_mod

from finite_field_cup_row_checks import rank
from first_case_mixed_orbit_checks import order, polynomial_coefficients
from first_case_tied_pole_checks import collapse_pairs


ROOT = Path(__file__).resolve().parent


def fibonacci_pair(n, modulus):
    if n == 0:
        return 0, 1
    a, b = fibonacci_pair(n//2, modulus)
    even = a*(2*b-a) % modulus
    odd = (a*a+b*b) % modulus
    if n % 2:
        return odd, (even+odd) % modulus
    return even, odd


def main():
    counts = Counter()
    examples = {}
    for p in map(int, primerange(7, 504)):
        for v in range(2, p):
            parameters = [v, (1-pow(v, -1, p)) % p, pow(1-v, -1, p)]
            orbit = set(parameters + [pow(w, -1, p) for w in parameters])
            if len(orbit) != 6 or v != min(orbit):
                continue
            counts["six_point_orbits"] += 1
            orders = [order(w, p) for w in parameters]
            q = lcm(*orders)//min(orders)
            golden = any((w*w-w-1) % p == 0 for w in orbit)
            if golden:
                branch = f"quadratic_{'same' if orders.count(max(orders)) == 2 else 'different'}_high_orders"
                delta = Fraction(3)
            elif collapse_pairs(parameters, orders, p):
                low, high = next(iter(collapse_pairs(parameters, orders, p)))
                d = orders[low]
                assert orders[high] == 2*d
                branch = f"cubic_{'9_divides' if d % 9 == 0 else '3_exact' if d % 3 == 0 else '3_absent'}"
                delta = Fraction(3)
            elif q in (1, 2):
                branch = "equal_orders" if q == 1 else f"q2_{'odd' if min(orders) % 2 else 'even'}"
                delta = Fraction(3)
            else:
                branch = "q_at_least_3"
                delta = 3-Fraction(1, q)

            n = max(0, isqrt((p-1)*delta.denominator//delta.numerator)-1)
            low = orders.index(min(orders))
            columns = [(r, i) for r in range(3) for i in range(1, n+1)
                       if branch != "q_at_least_3" or r != low or i % q]
            budget = 2*sum(i for _, i in columns)
            assert budget <= p-1
            if columns:
                rows = [polynomial_coefficients(parameters[r], i, p, budget)
                        for r, i in columns]
                expected_rank = len(columns)-(n//2 if golden else 0)
                assert rank(rows, p) == expected_rank, (p, v, orders, branch)
            counts[branch] += 1
            examples.setdefault(branch, {"p": p, "v": v, "orders": orders})

    for p in map(int, primerange(7, 10001)):
        root = sqrt_mod(5, p)
        if root is None:
            continue
        counts["quadratic_lift_primes"] += 1
        for depth in (2, 3, 4):
            modulus = p**depth
            u = (1+int(root))*pow(2, -1, p) % p
            teich = pow(u, p**(depth-1), modulus)
            f = fibonacci_pair(p-1, modulus)[0]
            assert ((teich*teich-teich-1) % modulus == 0) == (f == 0)
            counts[f"depth_{depth}_zero"] += f == 0

    sources = ("FIRST_CASE_DYADIC_ORBITS.md", "FIRST_CASE_TIED_POLE_RESIDUES.md",
               "FIRST_CASE_FOURTH_TEICH_LIFT.md", "first_case_dyadic_checks.py",
               "first_case_mixed_orbit_checks.py", "first_case_tied_pole_checks.py",
               "finite_field_cup_row_checks.py")
    report = {
        "counts": dict(counts),
        "examples": examples,
        "scope": "Finite-field orbit ranks and split quadratic lifts.",
        "full_FLT_proved": False,
        "input_sha256": {n: hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in sources},
    }
    (ROOT/"first_case_dyadic_checks.json").write_text(
        json.dumps(report, indent=2)+"\n", encoding="utf-8")
    print(json.dumps(counts, sort_keys=True))


if __name__ == "__main__":
    main()

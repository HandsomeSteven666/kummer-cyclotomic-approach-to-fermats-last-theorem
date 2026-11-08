"""Compare exact pole-order counts with polynomial LCMs over finite fields."""

import hashlib
import json
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product
from math import gcd, isqrt, lcm
from pathlib import Path

from sympy import Poly, primerange, primitive_root, symbols, totient

from finite_field_cup_row_checks import rank
from first_case_full_three_orbit_checks import FACTORS
from first_case_mixed_orbit_checks import polynomial_coefficients
from first_case_paired_spectrum_checks import even_coefficients
from first_case_tied_pole_checks import collapse_pairs


ROOT = Path(__file__).resolve().parent
T = symbols("T")


@lru_cache(maxsize=None)
def phi(n):
    return int(totient(n))


def count_poles(columns, orders, exponents):
    by_order = defaultdict(list)
    for r, i in columns:
        d = orders[r]
        for k in range(1, i+1):
            if i % k == 0 and gcd(d, i//k) == 1:
                by_order[d*k].append((d, i//k, exponents[r]))
    total = 0
    for h, group in by_order.items():
        e = lcm(*(d for d, _, _ in group))
        count = sum(any((a*k-b) % d == 0 or (a*k+b) % d == 0 for d, k, b in group)
                    for a in range(1, e) if gcd(a, e) == 1)
        total += count*(phi(h)//phi(e))
    return total


def denominator(v, i, p):
    return Poly(T**(2*i)-(v+pow(v, -1, p))*T**i+1, T, modulus=p)


def main():
    counts = Counter()
    example = None
    for p in map(int, primerange(7, 170)):
        generator = int(primitive_root(p))
        logs = {pow(generator, i, p): i for i in range(p-1)}
        old_n = (isqrt(1+4*((p-1)//3))-1)//2
        n = old_n+1
        initial = [(r, i) for r in range(3) for i in range(1, n+1)]
        saving_sum = 0
        for v in range(2, p):
            parameters = [v, (1-pow(v, -1, p)) % p, pow(1-v, -1, p)]
            orbit = set(parameters + [pow(w, -1, p) for w in parameters])
            if len(orbit) != 6:
                continue
            counts["six_point_parameters"] += 1
            divisors = [gcd(logs[w], p-1) for w in parameters]
            orders = [(p-1)//d for d in divisors]
            exponents = [logs[w]//d for w, d in zip(parameters, divisors)]
            degree = count_poles(initial, orders, exponents)
            assert 3*degree >= 2*sum(phi(i) for _, i in initial)
            saving_sum += 3*n*(n+1)-degree
            if v != min(orbit):
                continue
            counts["lcm_cross_checks"] += 1
            polys = {key: denominator(parameters[key[0]], key[1], p) for key in initial}
            common = Poly(1, T, modulus=p)
            for poly in polys.values():
                common = common.lcm(poly)
            assert common.degree() == degree
            if p <= 53:
                mixed = [(0, p-1), (1, (p-1)//2), (2, p//3), (2, 1)]
                mixed_degree = count_poles(mixed, orders, exponents)
                assert 3*mixed_degree >= 2*sum(phi(i) for _, i in mixed)
                counts["high_index_checks"] += 1
            for r, d in enumerate(orders):
                single = 0
                for k in range(1, n+1):
                    labels = sum(gcd(j, d) == 1
                                 for j in range(1, min(n//k, (d-1)//2)+1))
                    single += 2*labels*(phi(d*k)//phi(d))
                assert single == count_poles([(r, i) for i in range(1, n+1)], orders, exponents)
                counts["single_family_cross_checks"] += 1
            if p <= 47:
                for (r, i), (s, j) in combinations(initial, 2):
                    d = gcd(i, j)
                    overlap = sum(pow(parameters[r], sign1*(j//d), p)
                                  == pow(parameters[s], sign2*(i//d), p)
                                  for sign1, sign2 in product((1, -1), repeat=2))
                    assert polys[r, i].gcd(polys[s, j]).degree() == d*overlap
                    counts["intersection_cross_checks"] += 1
            golden = any((w*w-w-1) % p == 0 for w in orbit)
            collapse = collapse_pairs(parameters, orders, p)
            if collapse and not golden:
                assert degree <= 3*n*(n+1)-(n//2)*(n//2+1)
                counts["cubic_budget_cross_checks"] += 1
            if degree <= p-1 and not golden and lcm(*orders) not in FACTORS:
                for series in (polynomial_coefficients, even_coefficients):
                    assert rank([series(parameters[r], i, p, degree) for r, i in initial], p) == len(initial)
                counts["larger_initial_segments"] += 1
                if example is None:
                    example = {"p": p, "parameters": parameters, "old_n": old_n,
                               "new_n": n, "degree": degree}
        assert saving_sum <= 6*(3*n-1)*n*(n+1)
        counts["average_bounds"] += 1

    sources = ("FIRST_CASE_DISTINCT_POLE_BUDGET.md", "FIRST_CASE_FULL_THREE_ORBIT_RANK.md",
               "FIRST_CASE_PAIRED_SPECTRUM.md", "FIRST_CASE_DYADIC_ORBITS.md",
               "first_case_distinct_pole_checks.py", "first_case_mixed_orbit_checks.py",
               "first_case_paired_spectrum_checks.py", "first_case_tied_pole_checks.py",
               "first_case_full_three_orbit_checks.py", "finite_field_cup_row_checks.py")
    report = {
        "scope": "Synthetic finite-field poles and rational ranks.",
        "counts": dict(counts),
        "first_larger_initial_segment": example,
        "full_FLT_proved": False,
        "input_sha256": {n: hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in sources},
    }
    (ROOT/"first_case_distinct_pole_checks.json").write_text(
        json.dumps(report, indent=2)+"\n", encoding="utf-8")
    print(dict(counts), example)


if __name__ == "__main__":
    main()

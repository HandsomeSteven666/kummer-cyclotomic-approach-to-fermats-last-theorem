"""Verify the finite elimination and compare highest-pole and rational ranks."""

import hashlib
import json
from collections import Counter
from math import gcd, isqrt, lcm, prod
from pathlib import Path

from sympy import Matrix, Poly, primerange, primitive_root, resultant, symbols

from finite_field_cup_row_checks import rank
from first_case_mixed_orbit_checks import polynomial_coefficients
from first_case_tied_pole_checks import collapse_pairs, residue_groups


ROOT = Path(__file__).resolve().parent
FACTORS = {
    12: {2: 10, 3: 1, 5: 3, 7: 3, 13: 9},
    30: {2: 50, 3: 1, 5: 8, 7: 3, 11: 9, 31: 27, 61: 12,
         151: 3, 271: 6, 331: 3},
    42: {2: 26, 3: 1, 7: 44, 13: 6, 29: 6, 43: 39, 127: 9, 211: 6,
         337: 3, 379: 6, 463: 6, 547: 6, 2269: 6, 5419: 3},
}


def resultant_certificate():
    x = symbols("x")
    report = {}
    for modulus, factors in FACTORS.items():
        a = Poly(x**modulus-1, x).exquo(Poly(x*x-x+1, x))
        b = Poly(a.as_expr().subs(x, 1-x), x)
        n = a.degree()
        rows = [[0]*i + coefficients + [0]*(n-1-i)
                for coefficients in (a.all_coeffs(), b.all_coeffs())
                for i in range(n)]
        value = int(resultant(a, b))
        assert value == Matrix(rows).det(method="bareiss")
        assert abs(value) == prod(p**power for p, power in factors.items())
        assert all(all(p % d for d in range(2, isqrt(p)+1)) for p in factors)
        candidates = {p: (pow(2, p-1, p*p)-1)//p
                      for p in factors if p % modulus == 1}
        assert all(candidates.values())
        report[modulus] = {"resultant": value, "factors": factors,
                           "candidate_base_2_quotients": candidates}
    return report


def orbit_checks():
    counts = Counter()
    exceptions = Counter()
    for p in map(int, primerange(7, 1000)):
        g = int(primitive_root(p))
        logs = {pow(g, e, p): e for e in range(p-1)}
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
            effective = [d//2 if d % 4 == 2 else d for d in orders]
            modulus = lcm(*orders)
            assert all(lcm(effective[r], effective[(r+1) % 3]) == lcm(*effective)
                       for r in range(3))
            golden = any((w*w-w-1) % p == 0 for w in orbit)
            if not collapse_pairs(parameters, orders, p):
                triple = [(r, modulus//d) for r, d in enumerate(orders)]
                _, rows = next(residue_groups(triple, orders, exponents))
                if rank(rows, p) < 3 and not golden:
                    assert p in FACTORS[modulus] and p % modulus == 1
                    exceptions[modulus] += 1
            # Sample full rational-series rank across primes and branches.
            if v % 11 == 0 or p <= 97 or modulus in FACTORS:
                columns = [(r, i) for r in range(3) for i in range(1, n+1)]
                budget = 2*sum(i for _, i in columns)
                assert budget <= p-1
                rows = [polynomial_coefficients(parameters[r], i, p, budget)
                        for r, i in columns]
                actual = rank(rows, p)
                if golden:
                    assert actual == len(columns)-n//2
                elif modulus not in FACTORS:
                    assert actual == len(columns)
                counts["series_ranks_computed"] += 1
                counts["golden_series_ranks_computed"] += golden
    return {"counts": dict(counts), "non_golden_residue_exceptions": dict(exceptions)}


def main():
    sources = ("FIRST_CASE_FULL_THREE_ORBIT_RANK.md", "FIRST_CASE_DYADIC_ORBITS.md",
               "FIRST_CASE_TIED_POLE_RESIDUES.md", "FIRST_CASE_FOURTH_TEICH_LIFT.md",
               "first_case_full_three_orbit_checks.py", "first_case_mixed_orbit_checks.py",
               "first_case_tied_pole_checks.py", "finite_field_cup_row_checks.py")
    report = {
        "finite_elimination": resultant_certificate(),
        **orbit_checks(),
        "full_FLT_proved": False,
        "input_sha256": {n: hashlib.sha256((ROOT/n).read_bytes()).hexdigest()
                         for n in sources},
    }
    (ROOT/"first_case_full_three_orbit_checks.json").write_text(
        json.dumps(report, indent=2)+"\n", encoding="utf-8")
    print(report["counts"], report["non_golden_residue_exceptions"])
    print({d: row["candidate_base_2_quotients"]
           for d, row in report["finite_elimination"].items()})


if __name__ == "__main__":
    main()

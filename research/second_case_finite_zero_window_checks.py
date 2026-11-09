"""Verify the permutation compression and Mellin weights."""

import hashlib
import json
from math import gcd
from pathlib import Path

from sympy import divisors, factorial, integrate, prod, symbols

from teichmuller_depth_scan import primitive_root


ROOT = Path(__file__).resolve().parent


def check_permutation_identity(p, m, v):
    # Represent G/J by pairs (a, j) with a in F_p and j modulo [Delta:J].
    w = (p-1)//v
    g = primitive_root(p)
    checks = 0
    inertia_sum = 0
    for i in range(p-1):
        multiplier = pow(g, m*i, p)
        for b in range(p):
            fixed_a = sum((b+multiplier*a) % p == a for a in range(p))
            compressed_trace = w*(fixed_a-1) if i % w == 0 else 0
            full_trace = (p-1)*(p*int(b == 0)-1) if i == 0 else 0
            assert v*compressed_trace == full_trace
            if b == 0:
                inertia_sum += compressed_trace
            checks += 1
    # All residue degrees at p are one. Burnside averages over inertia.
    assert inertia_sum % (p-1) == 0
    assert v*(inertia_sum//(p-1)) == p-1
    return checks


def check_weights():
    u = symbols("u")
    cases = 0
    for j in range(2, 13):
        for s in range(4):
            integral = integrate(u**s*(1-u)**j, (u, 0, 1))
            expected = factorial(j)/prod(s+i for i in range(1, j+2))
            assert integral == expected
            if s == 1:
                assert integral*(j+1)*(j+2) == 1
            cases += 1
    return cases


def main():
    primes = (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43)
    rows = []
    for p in primes:
        total = 0
        cases = 0
        for m in range(1, p-1, 2):
            kernel_order = gcd(m, p-1)
            for v in divisors(p-1):
                if gcd(v, kernel_order) == 1:
                    total += check_permutation_identity(p, m, v)
                    cases += 1
        rows.append({"p": p, "subgroup_character_pairs": cases, "trace_checks": total})
    sources = (Path(__file__).name, "SECOND_CASE_FINITE_ZERO_WINDOW.md",
               "SECOND_CASE_SMALL_PRIME_DETECTION.md", "teichmuller_depth_scan.py")
    result = {"finite_group_models": rows, "mellin_checks": check_weights(),
              "sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                         for name in sources}}
    (ROOT/"second_case_finite_zero_window_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n"
    )
    print(sum(row["trace_checks"] for row in rows), "trace checks,",
          result["mellin_checks"], "Mellin checks")


if __name__ == "__main__":
    main()

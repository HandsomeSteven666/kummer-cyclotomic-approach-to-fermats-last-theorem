"""Exact small-prime coefficient checks; global assumptions are not certified here."""
from pathlib import Path
from math import factorial
import hashlib
import json
from exact_cyclotomic_checks import bernoulli
from first_case_log_checks import mul, inverse, log_one

root = Path(__file__).resolve().parent
cases = []
for p in (7, 11, 13, 19, 37):
    size = p - 2  # degrees 0 through p-3
    bn = bernoulli(p - 3)
    irregular = [k for k in range(2, p - 2, 2) if bn[k].numerator % p == 0]
    checks = 0
    for a in range(2, (p - 1) // 2 + 1):
        # Divide exp(aS)-1 and exp(S)-1 by S before taking a unit quotient.
        numerator = [pow(a, j, p) * pow(factorial(j + 1), -1, p) % p for j in range(size)]
        denominator = [pow(factorial(j + 1), -1, p) for j in range(size)]
        phase = [(pow((1 - a) * pow(2, -1, p), j, p) * pow(factorial(j), -1, p)) % p
                 for j in range(size)]
        unit = mul(mul(numerator, inverse(denominator, p), p), phase, p)
        actual = log_one(unit, p)
        for k in range(2, p - 2, 2):
            bmod = bn[k].numerator * pow(bn[k].denominator, -1, p) % p
            predicted = (pow(a, k, p) - 1) * bmod * pow(k * factorial(k), -1, p) % p
            assert actual[k] == predicted
            checks += 1
    odd_support = [p - k for k in irregular]
    assert all(n % 2 and 3 <= n <= p - 2 for n in odd_support)
    cases.append({"p": p, "irregular_even_indices": irregular,
                  "complementary_odd_indices": odd_support, "unit_coefficients_checked": checks})
names = ["IRREGULAR_PAIR_ORIENTATION.md", "irregular_orientation_checks.py",
         "first_case_log_checks.py", "exact_cyclotomic_checks.py"]
report = {"scope": "Finite coefficient and index checks only; P+ and unit-index assumptions remain separate",
          "cases": cases, "sha256": {n: hashlib.sha256((root / n).read_bytes()).hexdigest() for n in names}}
(root / "irregular_orientation_checks.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
print(json.dumps({"coefficients_checked": sum(c["unit_coefficients_checked"] for c in cases), "cases": cases}))

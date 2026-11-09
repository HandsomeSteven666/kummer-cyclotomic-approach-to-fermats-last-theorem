"""Verify a uniform block of necessary class-number square divisibilities."""

import hashlib
import json
from fractions import Fraction
from math import comb, prod
from pathlib import Path

from flint import fmpz, fmpz_poly
from sympy import primerange

from first_case_cumulant_resultant_checks import divisor_certificate


ROOT = Path(__file__).resolve().parent
FACTOR_SOURCE = "bernoulli_numerator_factors_to_206.json"
SMALL_ORBIT_SOURCE = "first_case_small_orbit_integer_factors.json"
UPPER_INDEX = 206


def verify_low_indices():
    data = json.loads((ROOT/FACTOR_SOURCE).read_text(encoding="utf-8"))
    rows = {int(index): factors for index, factors in data["factors"].items()}
    assert set(rows) == set(range(4, UPPER_INDEX+1, 2))
    bernoulli = [Fraction(1)]
    eligible = set()
    certified = set()
    for n in range(1, UPPER_INDEX+1):
        bernoulli.append(-sum(comb(n+1, j)*bernoulli[j] for j in range(n))/(n+1))
        if n not in rows:
            continue
        factors = rows[n]
        assert prod(factors) == abs(bernoulli[n].numerator)
        for p in set(factors) - certified:
            assert fmpz(p).is_prime()
            certified.add(p)
        eligible.update(p for p in factors if p > n+1)
    assert len(eligible) == 358
    residues = [[p, pow(2, p-1, p*p)] for p in sorted(eligible)]
    assert all(residue != 1 for _, residue in residues)
    return {"checked_rows": len(rows), "proven_prime_factors": len(certified),
            "eligible_prime_factors": len(eligible), "base_2_power_residues": residues}


def verify_orbit_blocks():
    small_orbit = json.loads((ROOT/SMALL_ORBIT_SOURCE).read_text(encoding="utf-8"))
    assert set(map(int, small_orbit)) == set(range(3, 44, 2))
    small_candidates = set()
    zero = fmpz_poly(0)
    sigma = fmpz_poly([0, 1])
    powers = []
    next_power = [fmpz_poly(1), zero, zero]
    coefficients = [1]
    report = []
    for m in range(3, UPPER_INDEX, 2):
        while len(powers) < len(coefficients):
            powers.append(next_power)
            a, b, c = next_power
            next_power = [c, a-3*c, b+sigma*c]
        remainder = [sum((a*r[j] for a, r in zip(coefficients, powers)), zero)
                     for j in range(3)]
        certificate = divisor_certificate(remainder)
        assert certificate > 0
        large_part = certificate
        small_factors = {}
        for p in primerange(2, m+1):
            while large_part % p == 0:
                large_part //= p
                small_factors[p] = small_factors.get(p, 0)+1
        assert large_part == (31**2 if m == 29 else 1), (m, large_part)
        report.append({"m": m, "gcd_small_prime_exponents": small_factors,
                       "part_above_m": large_part})
        if str(m) in small_orbit:
            row = small_orbit[str(m)]
            assert set(row) == {"-2", "1"}
            for z in (-2, 1):
                value = abs(sum(a*z**j for j, a in enumerate(coefficients)))
                factors = row[str(z)]
                assert prod(factors) == value and all(fmpz(p).is_prime() for p in factors)
                small_candidates.update(p for p in factors if p > 43 and (z == -2 or p % 3 == 1))
        coefficients = [
            (j+1)**2*(coefficients[j] if j < len(coefficients) else 0)
            -(j+1)*(4*j+2)*(coefficients[j-1] if j else 0)
            for j in range(len(coefficients)+1)
        ]
    small_residues = [[p, pow(2, p-1, p*p)] for p in sorted(small_candidates)]
    assert len(small_residues) == 76 and all(residue != 1 for _, residue in small_residues)
    return report, small_residues


def main():
    low = verify_low_indices()
    six_point, small_residues = verify_orbit_blocks()
    sources = (Path(__file__).name, FACTOR_SOURCE, "FIRST_CASE_CLASS_SQUARE_BLOCK.md",
               SMALL_ORBIT_SOURCE,
               "FIRST_CASE_CUMULANT_RESULTANTS.md", "first_case_cumulant_resultant_checks.py",
               "FIRST_CASE_SUPPORT_TRANSLATION_AND_CLASS_ORDERS.md")
    result = {"low_indices": low, "six_point_certificates": six_point,
              "small_orbit_base_2_power_residues": small_residues,
              "sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                         for name in sources}}
    (ROOT/"first_case_class_square_block_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n"
    )
    print(f"Verified {low['eligible_prime_factors']} eligible prime factors "
          f"and {len(six_point)} six-point weights.")


if __name__ == "__main__":
    main()

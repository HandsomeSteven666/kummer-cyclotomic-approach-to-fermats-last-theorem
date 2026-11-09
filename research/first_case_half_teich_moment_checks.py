"""Verify carry moments, the half-product, and first-weight exceptions."""

import hashlib
import json
from pathlib import Path

from flint import nmod_poly

from teichmuller_depth_scan import primitive_root


ROOT = Path(__file__).resolve().parent


def teich_values(p):
    return [0]+[pow(a, p*p, p**3) for a in range(1, p)]


def bernoulli_digit(p, omega, m):
    modulus = p**3
    numerator = sum(a*pow(omega[a], -m, modulus) for a in range(1, p)) % modulus
    assert numerator % p == 0
    return numerator//p


def verify_moments(p):
    modulus = p*p
    h = (p-1)//2
    omega = teich_values(p)
    x = nmod_poly([0, 1], modulus)
    a_poly = nmod_poly([1], modulus)
    for a in range(1, h+1):
        a_poly *= 1-x*pow(omega[a], -1, modulus)
    assert a_poly*a_poly.compose(-x) == 1-x**(p-1)
    reduction = nmod_poly([int(c) for c in a_poly.coeffs()], p)
    t = nmod_poly([0, 1], p)
    assert reduction.compose(h+1-t) == (-1)**h*reduction
    for a in range(1, h+1):
        carry_weight = lambda b: b-1-2*(b*a//p)
        assert carry_weight(6)-carry_weight(3)-carry_weight(2) == 2*(6*a < p)

    sums = [0]+[sum(pow(omega[a], -m, modulus) for a in range(1, h+1)) % modulus
                for m in range(1, p-1)]
    assert all(sums[m] == 0 for m in range(2, p-1, 2))
    # Newton's identity independently compares the product with the moments.
    for m in range(1, p-1):
        assert (m*int(a_poly[m])+sum(
            int(a_poly[m-j])*sums[j] for j in range(1, m+1))) % modulus == 0

    g = primitive_root(p)
    count = 0
    for m in range(3, p-1, 2):
        bernoulli = bernoulli_digit(p, omega, m)
        for b in sorted({2, 3, g, p-1} | ({6} if p > 6 else set())):
            carry = sum((b-1-2*(b*a//p))*pow(omega[a], -m, modulus)
                        for a in range(1, h+1)) % modulus
            multiplier = (pow(omega[b], m, modulus)-b) % modulus
            assert carry == multiplier*bernoulli % modulus
            if b == 2:
                assert carry == sums[m]
            if b == g:
                assert multiplier % p != 0
                assert (carry == 0) == (bernoulli == 0)
            count += 1
    return count


def wieferich_example(p):
    modulus = p*p
    omega = teich_values(p)
    higher_quotient, remainder = divmod(pow(2, p-1, p**3)-1, modulus)
    assert remainder == 0
    half_sum = sum(pow(omega[a], -1, modulus) for a in range(1, (p+1)//2)) % modulus
    assert half_sum == -2*p*higher_quotient % modulus != 0
    missing = []
    for m in range(3, p-1, 2):
        if pow(2, m-1, p) != 1:
            continue
        half_moment = sum(pow(omega[a], -m, modulus) for a in range(1, (p+1)//2)) % modulus
        bernoulli = bernoulli_digit(p, omega, m)
        assert half_moment == 0
        missing.append({"m": m, "half_moment": half_moment, "bernoulli_mod_p2": bernoulli})
    return {"p": p, "higher_base_2_quotient": higher_quotient,
            "half_first_moment_mod_p2": half_sum, "invisible_weights": missing}


def main():
    primes = [5, 7, 11, 13, 17, 23, 31, 37, 59, 67, 101, 157, 199]
    rows = [wieferich_example(p) for p in (1093, 3511)]
    assert [r["m"] for r in rows[0]["invisible_weights"]] == [365, 729]
    assert all(r["bernoulli_mod_p2"] % 1093 != 0 for r in rows[0]["invisible_weights"])
    sources = (Path(__file__).name, "FIRST_CASE_HALF_TEICH_MOMENTS.md",
               "FIRST_CASE_CLASS_SQUARE_BLOCK.md", "teichmuller_depth_scan.py")
    result = {"tested_primes": primes, "carry_moments_checked": sum(map(verify_moments, primes)),
              "wieferich_examples": rows,
              "sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                         for name in sources}}
    (ROOT/"first_case_half_teich_moment_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n"
    )
    print(result["carry_moments_checked"], "carry moments verified")


if __name__ == "__main__":
    main()

"""Verify the narrow carry interval and its two-digit moment identities."""

import hashlib
import json
from fractions import Fraction
from math import gcd, isqrt, lcm, prod
from pathlib import Path

from flint import nmod_poly
from sympy import primerange

from first_case_half_teich_moment_checks import bernoulli_digit, teich_values


ROOT = Path(__file__).resolve().parent


def carry_weight(b, a, p):
    return b-1-2*(b*a//p)


def order(b, p):
    value = b % p
    exponent = 1
    while value != 1:
        value = b*value % p
        exponent += 1
    return exponent


def check_prime(p):
    modulus = p*p
    omega = teich_values(p)
    interval = range(p//4+1, p//3+1)
    assert len(interval) == p//12+int(p % 12 in (7, 11))
    for a in range(1, (p+1)//2):
        assert carry_weight(2, a, p)+carry_weight(3, a, p)-carry_weight(4, a, p) == (
            2*int(a in interval)
        )
    numerator = sum(a*pow(omega[a], -1, modulus) for a in range(1, p)) % modulus
    q2 = (pow(2, p-1, p**3)-1)//p
    q3 = (pow(3, p-1, p**3)-1)//p
    first = sum(pow(omega[a], -1, modulus) for a in interval) % modulus
    assert 2*first % modulus == (1+p)*(3*q3-6*q2-4*p*q2*q2)*numerator % modulus

    x = nmod_poly([0, 1], modulus)
    polynomial = nmod_poly([1], modulus)
    for a in interval:
        polynomial *= 1-pow(omega[a], -1, modulus)*x
    logarithmic = (polynomial.derivative()*polynomial.inverse_series_trunc(p-1)).truncate(p-1)
    odd_logarithmic = logarithmic+logarithmic.compose(-x)
    d = lcm(order(2, p), order(3, p))
    count = 0
    for m in range(3, p-1, 2):
        moment = sum(pow(omega[a], -m, modulus) for a in interval) % modulus
        half_multiplier = (pow(omega[2], m, modulus)-2) % modulus
        narrow_multiplier = sum(sign*pow(omega[b], m, modulus)
                                for b, sign in ((2, 1), (3, 1), (4, -1)))-1
        assert (narrow_multiplier*bernoulli_digit(p, omega, m)-2*moment) % modulus == 0
        assert int(odd_logarithmic[m-1]) == -2*moment % modulus
        assert (half_multiplier % p == narrow_multiplier % p == 0) == ((m-1) % d == 0)
        count += 1
    return count


def check_rational_jumps():
    limit = 48
    points = sorted({Fraction(0), Fraction(1, 2)} | {
        Fraction(a, d) for d in range(3, limit+1)
        for a in range(1, (d+1)//2) if gcd(a, d) == 1
    })
    jumps_checked = 0
    for i, point in enumerate(points[1:-1], start=1):
        left = (points[i-1]+point)/2
        right = (point+points[i+1])/2
        for b in range(2, limit+1):
            assert (int(b*right)-int(b*left)) == int(b % point.denominator == 0)
            jumps_checked += 1
    return jumps_checked


def main():
    primes = list(primerange(7, 200))
    moments = sum(check_prime(p) for p in primes)
    base_product = prod((2, 3, 5, 7, 11, 13, 17, 19))
    assert base_product == 9_699_690 and isqrt(base_product) == 3114 and 2**8 > 204
    sources = (Path(__file__).name, "FIRST_CASE_NARROW_CARRY_INTERVAL.md",
               "FIRST_CASE_HALF_TEICH_MOMENTS.md", "first_case_half_teich_moment_checks.py")
    result = {"primes_checked": primes, "moments_checked": moments,
              "rational_jumps_checked": check_rational_jumps(),
              "eight_base_product": base_product,
              "sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                         for name in sources}}
    (ROOT/"first_case_narrow_carry_interval_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n"
    )
    print(moments, "moments and", result["rational_jumps_checked"], "rational jumps verified")


if __name__ == "__main__":
    main()

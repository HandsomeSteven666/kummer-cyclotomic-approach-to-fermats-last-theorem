"""Exact finite-field checks for the logarithmic derivative in the cyclotomic tower."""

import argparse
from math import gcd, isqrt


def primes_to(limit):
    sieve = bytearray([1]) * (limit + 1)
    for q in range(2, isqrt(limit) + 1):
        if sieve[q]:
            sieve[q*q::q] = bytes((limit - q*q) // q + 1)
    return [q for q in range(5, limit + 1) if sieve[q]]


def histogram(p, lifts, t):
    e = p - 1
    modulus = p*p
    result = [0] * e
    for u in lifts:
        exponent = ((1 + p*t)*u % modulus) % e
        result[exponent] += 1
    return result


def sieve_prime(p):
    from flint import nmod_poly

    e = p - 1
    lifts = [pow(a, p, p*p) for a in range(1, p)]
    baseline = nmod_poly(histogram(p, lifts, 0), p)
    common = nmod_poly([-1] + [0]*(e-1) + [1], p)
    exceptional = nmod_poly([-1, 0, 1], p)
    for t in range(1, p):
        common = common.gcd(nmod_poly(histogram(p, lifts, t), p) - baseline)
        assert (common % exceptional).is_zero()
        if common.degree() == 2:
            return t
    raise AssertionError((p, common))


def direct_second_layer(p):
    """Multiply the inverses in F_p[C_(p^2)]; check the full cyclotomic quotient."""
    modulus = p*p
    lifts = [pow(a, p, modulus) for a in range(1, p)]
    total = 0
    for y in range(2, p-1):
        inverse_den = pow(1-y, -1, p)
        coefficients = [0]*modulus
        for u in lifts:
            # (1-y X^u)^(-1) = (sum y^k X^(u k))/(1-y).
            geo = 1
            for k in range(modulus):
                index = (u*k) % modulus
                coefficients[index] = (coefficients[index] + geo*inverse_den) % p
                geo = geo*y % p
        split = any(len({coefficients[r+p*t] for t in range(p)}) > 1
                    for r in range(1, p))
        row_values = {sum(pow(y, ((1+p*t)*u) % modulus, p) for u in lifts) % p
                      for t in range(p)}
        assert split == (len(row_values) > 1)
        assert split
        total += 1
    return total


def bound(p):
    e = p-1
    s = sum(gcd(i, e) == 1 for i in range(1, e+1))
    m = 1
    while p**(2*m) * s**s <= e**(2*s):
        m += 1
    return s, m


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=20000)
    args = parser.parse_args()
    primes = primes_to(args.limit)
    direct = sum(direct_second_layer(p) for p in [5, 7, 11, 13, 17, 19, 23, 29, 31])
    comparisons = {}
    for p in primes:
        t = sieve_prime(p)
        comparisons[t] = comparisons.get(t, 0) + 1
    total_slopes = sum(p-3 for p in primes)
    print(f"second layer: {len(primes)} primes, {total_slopes} slopes, limit {args.limit}")
    print("last comparison and number of primes:", sorted(comparisons.items()))
    print("direct group algebra checks:", direct)
    print("universal bounds (p, phi(p-1), m):", [(p, *bound(p)) for p in (5, 37, 67, 157, 691)])


if __name__ == "__main__":
    main()

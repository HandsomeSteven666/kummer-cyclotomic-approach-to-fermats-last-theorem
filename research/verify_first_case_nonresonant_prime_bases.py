"""Exact checks for the prime-base argument. Only the Python standard library is used."""

from fractions import Fraction
from math import comb, gcd, isqrt, lcm


def primes(bound):
    sieve = bytearray([1]) * (bound + 1)
    sieve[:2] = bytes(2)
    for r in range(2, isqrt(bound) + 1):
        if sieve[r]:
            sieve[r*r::r] = bytes(len(sieve[r*r::r]))
    return [r for r in range(2, bound + 1) if sieve[r]]


def order(value, p):
    result = p - 1
    for r in primes(p - 1):
        while result % r == 0 and pow(value, result // r, p) == 1:
            result //= r
    return result


def quotient(value, p):
    return (pow(value, p - 1, p*p) - 1) // p


def exponential_bounds(x, terms=45):
    """For x >= 0, bound its exponential by a finite sum and a geometric tail."""
    term = lower = Fraction(1)
    for k in range(1, terms + 1):
        term *= x / k
        lower += term
    ratio = x / (terms + 1)
    assert 0 <= ratio < 1
    return lower, lower + term * ratio / (1 - ratio)


def check_constants():
    # h = log(750) < 6.63 and log(3) < 1.1, proved by rational lower sums.
    cap = Fraction(663, 100)
    assert exponential_bounds(cap)[0] > 750
    assert exponential_bounds(Fraction(11, 10))[0] > 3
    assert cap / 75 < Fraction(9, 100) and cap**2 / (75-cap) < Fraction(2, 3)
    assert Fraction(109, 1000)*exponential_bounds(Fraction(2, 3))[1] < Fraction(213, 1000)
    assert cap * Fraction(11, 10) / 75 < Fraction(99, 1000)
    # 2 - kappa < 1/84 + 1/6 makes the first term of BFKS Lemma 9 dominant.
    kappa = Fraction(5977, 3276)
    assert 3*kappa == 3 + Fraction(32, 13) + Fraction(1, 84)
    assert 2-kappa < Fraction(1, 84) + Fraction(1, 6)
    assert Fraction(59, 24)*(1-Fraction(35, 59)) == 1


def check_models():
    # These are modular models for the lifting and order conditions only.
    examples = [(757, 4, 379), (911, 15, 547), (1039, 115, 347), (1993, 471, 997)]
    for p, t, resonant in examples:
        assert {p, resonant} <= set(primes(p))
        assert (pow(t, p, p*p) + pow(1-t, p, p*p) - 1) % (p*p) == 0
        reps = [t, (1-t) % p, t*pow(t-1, -1, p) % p]
        assert len(set(reps + [pow(s, -1, p) for s in reps])) == 6
        orders = [order(s, p) for s in reps]
        if p == 757:
            assert orders == [378, 18, 378]
        group_order = lcm(2, *orders)
        assert (resonant - 1) % group_order == 0 and quotient(resonant, p)
        assert quotient(11, p) and all(10 % d for d in orders)
        for r in primes(p - 1)[1:]:
            resonances = sum(pow(s, r-1, p) == 1 for s in reps)
            assert resonances != 2
            assert (resonances == 3) == ((r-1) % group_order == 0)


def check_cosets():
    # Verify product counts against exact full coset counts in overlapping intervals.
    for p in [11, 17, 23, 1093]:
        y = min(29, p-1)
        by_value = {}
        for r in primes(y):
            by_value.setdefault(quotient(r, p), []).append(r)
        for j in range(1, 4):
            bound = y**j
            counts = [0] * p
            for m in range(1, bound + 1):
                if m % p:
                    counts[quotient(m, p)] += 1
            for value, bases in by_value.items():
                assert comb(len(bases)+j-1, j) <= counts[j*value % p]
    # The smallest possible joint density in the proof can occur for orders 5 and 8.
    units = [a for a in range(1, 41) if gcd(a, 40) == 1]
    assert Fraction(sum(a % 5 != 1 and a % 8 != 1 for a in units), len(units)) == Fraction(9, 16)


if __name__ == "__main__":
    check_constants()
    check_models()
    check_cosets()
    print("Exact constants, four six-point lifts, coset product counts and the 9/16 density verified.")

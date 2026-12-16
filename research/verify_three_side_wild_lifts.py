"""Exact local weight-one calculations in Z/p²Z[zeta_p]."""
from functools import cache
from math import isqrt

from flint import fmpz_mod_poly_ctx


@cache
def ring(p):
    ctx = fmpz_mod_poly_ctx(p * p)
    return ctx, ctx([1] * p)


def digit(p, x):
    """Coefficient of p*(zeta-1) in the normalized residual, up to a unit."""
    ctx, phi = ring(p)
    z = ctx([0, 1])
    top = ctx([1])
    for j in range(1, p):
        power = -pow(j, -1, p) % p
        factor = x - (z ** j)
        top = top.mul_mod(factor.pow_mod(power, phi), phi)
    coeffs = [int(top[i]) for i in range(p)]
    bottom = ctx([coeffs[-i] for i in range(p)]) % phi
    exponent = 2 * pow(1 - x, -1, p) % p
    diff = top - bottom.mul_mod(z ** exponent, phi)
    # z=1+pi. A term of degree i in pi has valuation
    # (p-1)*v_p(coefficient)+i. The powers 0,...,p-2 are a basis.
    assert all(int(a) % p == 0 for a in diff.coeffs())
    assert int(diff(1)) == 0
    return (int(diff.derivative()(1)) // p) % p, int(bottom(1)) % p


@cache
def unique_lift(p, t):
    residual, denominator = digit(p, t)
    slope = 2 * denominator * pow((t - 1)**2, -1, p) % p
    return t + p * (-residual * pow(slope, -1, p) % p)


@cache
def coefficients(p):
    return [(pow(i, -1, p), (pow(i, p-1, p*p)-1) // p) for i in range(1, p)]


@cache
def rational_lift(p, t):
    log_value = quotient_value = 0
    for inverse, quotient in reversed(coefficients(p)):
        log_value = t * (log_value + inverse) % p
        quotient_value = t * (quotient_value + quotient) % p
    return (pow(t, p, p*p) + p * (t*log_value - (1-t)*quotient_value)) % (p*p)


def classify(p, lift=rational_lift):
    w_set = [t for t in range(2, p)
             if (pow(t, p, p*p) + pow(1-t, p, p*p) - 1) % (p*p) == 0]
    wild, linear = [], []
    for t in w_set:
        w = (1 - t) % p
        u = -t * pow(w, -1, p) % p
        x, y, z = (lift(p, i) for i in (t, w, u))
        if (z*y + x) % (p*p) or (pow(x, p, p**3)+pow(y, p, p**3)-1) % p**3:
            continue
        wild.append(t)
        if x == pow(t, p, p*p) and y == pow(w, p, p*p):
            linear.append(t)
    return w_set, wild, linear


def check_range(limit):
    counts = [0, 0, 0]
    survivors = {}
    for p in range(5, limit+1):
        if any(p % j == 0 for j in range(2, isqrt(p)+1)):
            continue
        candidates, passed, _ = classify(p)
        counts[0] += 1
        counts[1] += bool(candidates)
        counts[2] += len(candidates)
        if passed:
            survivors[p] = passed
            assert all((t*t-t+1) % p == 0 for t in passed)
            assert pow(2, p-1, p*p) != 1
        coefficients.cache_clear()
        rational_lift.cache_clear()
    return counts, survivors


if __name__ == "__main__":
    for p in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 43, 59, 67, 79, 109, 157):
        if p <= 19:
            for t in range(2, p):
                x = unique_lift(p, t)
                assert [i for i in range(t, p*p, p) if digit(p, i)[0] == 0] == [x]
        w_set, wild, linear = classify(p)
        assert classify(p, unique_lift) == (w_set, wild, linear)
        if p <= 59:
            assert all(rational_lift(p, s) == unique_lift(p, s) for s in range(2, p))
        print(p, len(w_set), wild, linear)
    assert classify(59)[1] == [] and classify(13)[1] == [4, 10]
    for p in range(5, 500):
        if any(p % i == 0 for i in range(2, isqrt(p)+1)):
            continue
        candidates, passed, _ = classify(p)
        for s in candidates:
            w, u = (1-s) % p, s*pow(s-1, -1, p) % p
            orbit = {s, w, u, pow(s, -1, p), pow(w, -1, p), pow(u, -1, p)}
            assert (s in passed and orbit <= set(passed)) or orbit.isdisjoint(passed)
    print("Direct ring, rational lifts, and orbit checks passed.")
    counts, survivors = check_range(10000)
    assert counts == [1227, 707, 2380]
    assert survivors == {13: [4, 10], 181: [49, 133], 2521: [676, 1846]}
    print("Primes, nonempty W, W candidates:", counts, "wild twists:", survivors)

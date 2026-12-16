"""Verify signed endpoint symbols and their normalization after extracting powers."""

from math import gcd, prod

from sympy import factorint, isprime, n_order, primerange


def valuation(value, prime):
    assert value
    result = 0
    while value % prime == 0:
        value //= prime
        result += 1
    return result


def check_binary(p, numerator, denominator):
    assert gcd(numerator, denominator) == 1 and denominator % p
    e = p - 1
    diff = numerator - denominator
    d = valuation(diff, p)
    assert d >= 1
    value, remainder = divmod(numerator**p - denominator**p, p * diff)
    assert remainder == 0 and value > 1
    factors = {int(q): int(v) for q, v in factorint(value).items()}
    assert prod(q**v for q, v in factors.items()) == value
    assert all(q < 2**64 and isprime(q) and q % p == 1 for q in factors)
    t = min(valuation(v, p) for v in factors.values())
    assert t < d
    Q = prod(q**(v // p**t) for q, v in factors.items())
    marks = {}
    for q in factors:
        x = numerator * pow(denominator, -1, q) % q
        marks[q] = {pow(x, j, q): j for j in range(p)}
        assert len(marks[q]) == p and pow(x, p, q) == 1

    def chi(z):
        return sum((v // p**t) * marks[q][pow(z, (q - 1) // p, q)]
                   for q, v in factors.items()) % p

    modulus = p**(t + 2)
    divisor = p**(t + 1)
    for coordinate, sign in ((numerator, 1), (denominator, -1)):
        for r in factorint(abs(coordinate)):
            digit, remainder = divmod(pow(int(r), e, modulus) - 1, divisor)
            assert remainder == 0 and (2*chi(r) - sign*digit) % p == 0
    for endpoint in (diff, numerator + denominator):
        assert endpoint
        for r in factorint(abs(endpoint)):
            if r != p and pow(int(r), e, divisor) == 1:
                assert chi(r) == 0
    digit = (diff // p**d) * pow(denominator, -1, p) % p
    expected = -digit * pow(2, -1, p) if t == d - 1 else 0
    assert chi(numerator * denominator) == (6 * chi(p)) % p == expected % p
    for coordinate, sign in ((numerator, 1), (denominator, -1)):
        assert (2*(chi(coordinate) - 3*chi(p)) - sign*((Q-1)//p)) % p == 0
    if (p, numerator, denominator) == (7, 50, 1):
        assert factors == {2277696793: 1} and chi(7) == 0 and chi(2) == 1
    return t, d


def check_cyclic_residues(p, t):
    """Use exponent coordinates of the p-Sylow of F_(r^f)^*. Check every lift."""
    e = p - 1
    seen = set()
    lift_count = 0
    for r in primerange(2, 20*p**(t + 1)):
        if r == p:
            continue
        f = int(n_order(r, p))
        order = r**f - 1
        a = valuation(order, p)
        # Include an insufficient depth, the threshold, and a deeper test if available.
        if a < t or a > t + 2:
            continue
        key = min(a, t + 2), f == 1
        if key in seen:
            continue
        seen.add(key)
        sylow = p**a
        zeta = p**(a - 1)
        for sign in (-1, 0, 1):
            # 2*p^t*b = sign*zeta, in additive exponent coordinates mod p^a.
            lifts = [b for b in range(sylow) if (2*p**t*b-sign*zeta) % sylow == 0]
            if a <= t:
                if sign:
                    assert not lifts
                else:
                    values = {(b * (order // p) % sylow) // zeta for b in lifts}
                    assert values == set(range(p))
                continue
            assert len(lifts) == p**t
            digit = (pow(r, e, p**(t+2)) - 1) // p**(t+1)
            for b in lifts:
                exponent = b * (order // p) % sylow
                assert exponent % zeta == 0
                rho = exponent // zeta
                assert (2*(e//f)*rho - sign*digit) % p == 0
                lift_count += 1
        if len(seen) == 6:
            break
    assert {(t, False), (t, True), (t+1, False), (t+1, True)} <= seen
    return lift_count


def check_original_digits():
    """Evaluate Phi/p directly at p-adic test data with the original wild tangent."""
    count = 0
    for p, kappa, t in ((7, 1, 0), (7, 1, 1), (7, 1, 3),
                        (11, 1, 5), (1093, 2, 1), (3511, 2, 1)):
        e = p - 1
        scale = p**(t + 1)
        modulus = p*scale
        kappa_power = pow(kappa, e, modulus)
        assert (kappa_power - 1) % scale == 0
        first_depth = max(4, 2*((t + 2)//2))
        for d in (first_depth, first_depth + 2):
            for gamma in (1, 2, p-2):
                tangent = e*(2*p-1)*pow(6, -1, p)
                unit = tangent * gamma**2 % p
                assert unit
                x = 1 + p**d*unit
                # Evaluate ((x^p-1)/(p(x-1))) without using its linear expansion.
                extra = p**(d+1)
                numerator = pow(x, p, modulus*extra) - 1
                assert numerator % extra == 0
                phi = (numerator // extra) * pow(unit, -1, modulus) % modulus
                for delta_D, initial_B in ((0, 0), (2, 1), (4, 3), (7, 4)):
                    D = 1 + scale*delta_D
                    Y = kappa*D
                    B = pow(1 + p*initial_B, p**t, modulus)
                    delta_B, remainder = divmod(B - 1, scale)
                    assert remainder == 0 and delta_B == initial_B % p
                    W = pow(Y, e, modulus) * phi * pow(B, -2, modulus) % modulus
                    digit, remainder = divmod(W - 1, scale)
                    expected = (kappa_power-1)//scale - delta_D - 2*delta_B
                    if d == t+1:
                        expected -= gamma**2 * pow(12, -1, p)
                    assert remainder == 0 and digit == expected % p
                    count += 1
    return count


if __name__ == "__main__":
    samples = set()
    for p, depth in ((7, 1), (7, 2), (7, 3), (11, 1), (13, 1)):
        for denominator, multiplier in ((1, 1), (-1, 1), (2, 1), (3, 1)):
            numerator = denominator + multiplier*p**depth
            samples.add((p, numerator, denominator))
            samples.add((p, denominator, numerator))
    depths = {check_binary(*sample) for sample in sorted(samples)}
    checks = sum(check_cyclic_residues(p, t) for p in (7, 11) for t in (1, 2))
    print(f"{len(samples)} binary values, (t,d) = {sorted(depths)}")
    print(f"{checks} finite cyclic lifts at t=1,2, including nonsplit rational primes.")
    print(f"{check_original_digits()} exact p-adic binary-form tests of the W digit.")
    for p in (1093, 3511):
        residue = pow(2, p-1, p**3)
        assert valuation(residue - 1, p) == 2
        print(f"p={p}: (2^(p-1)-1)/p^2 mod p = {(residue-1)//p**2}.")

"""Check the local Fermat identities and the leading digit of the side-root sum."""

from math import comb, gcd


def principal_root(unit, p, precision):
    """Return the principal p-th root modulo p**(precision - 1)."""
    assert (unit - 1) % (p * p) == 0
    root = 1
    for k in range(1, precision - 1):
        place = p**k
        error = (unit - pow(root, p, place * p * p)) % (place * p * p)
        assert error % (place * p) == 0
        root += (error // (place * p)) * place
    assert (pow(root, p, p**precision) - unit) % p**precision == 0
    return root


def verify(p, h, unit):
    # The local family has a = 1, c = t. Compute b, m, v and R separately.
    digits = p * h + 3 * h + 4
    modulus = p**digits
    t = unit * p**h
    b = -principal_root(1 + pow(t, p, modulus), p, digits)
    side_a = principal_root(1 + t, p, digits)
    side_b = -principal_root(-b - t, p, digits - 1)
    s = 1 + b
    quotient = sum(
        (-1)**(p - j) * (comb(p, j) // p) * pow(s, j - 1, modulus)
        for j in range(1, p)
    ) + pow(s, p - 1, modulus * p) // p
    cofactor = principal_root(quotient, p, digits - 2)
    assert (t**p + p * s * cofactor**p) % p**(digits - 2) == 0
    numerator = -p * cofactor * (side_a + side_b)
    assert numerator % p**h == 0
    check_modulus = p**(2 * h - 1)
    ratio = (numerator // p**h) * pow(unit, -1, check_modulus)
    correction = (p - 1) * (2 * p - 1) * (t // p)**2
    assert (3 * (ratio + 2) + correction) % check_modulus == 0
    assert (ratio + 2) % check_modulus != 0


def lift_simple_root(function, initial, prime, levels):
    """Lift a simple root; function takes an argument and a working modulus."""
    root = initial
    step = prime
    assert function(root, step) % step == 0
    for _ in range(1, levels):
        modulus = prime * step
        value = function(root, modulus) % modulus
        derivative = ((function(root + step, modulus) - value) // step) % prime
        root += step * ((-value // step) * pow(derivative, -1, prime) % prime)
        assert function(root, modulus) % modulus == 0
        step = modulus
    return root


def branch_value(p, n, side, modulus):
    argument = 2 * p * pow(side, p, modulus) * pow(n, -p, modulus) % modulus
    return (pow(1 + argument, p, modulus) + pow(1 - argument, p, modulus) - 1) % modulus


def verify_complement(p, prime, initial, weight):
    # m = 1 and s + 2c = prime**weight. Lift n by the original Fermat equation.
    target = prime**weight
    modulus = target * prime

    def fermat(n, mod):
        s = pow(n, p, mod) * pow(p, -1, mod) % mod
        c = (target - s) * pow(2, -1, mod) % mod
        a = 1 - c
        b = s - a
        return (pow(a, p, mod) + pow(b, p, mod) + pow(c, p, mod)) % mod

    n = lift_simple_root(fermat, initial, prime, weight + 1)
    y = 2 * p * pow(pow(n, p, target), -1, target)
    assert (pow(1 + y, p, target) + pow(1 - y, p, target) - 1) % target == 0
    phases = [v for v in range(1, prime) if pow(v, p, prime) == prime - 1]
    assert len(phases) == p
    for phase in phases:
        v = lift_simple_root(lambda x, mod: pow(x, p, mod) + 1 - target,
                             phase, prime, weight + 1)
        quotient = sum((-v)**k for k in range(p))
        selected, other = (1 + v, quotient) if phase == prime - 1 else (quotient, 1 + v)
        assert selected % target == 0 and selected % modulus != 0
        assert other % prime != 0
        values = [branch_value(p, n, side, modulus) for side in (1, v)]
        assert all(value % target == 0 for value in values)
        assert sum(values) % modulus != 0
    return len(phases)


def verify_multiple_root(p, prime, n):
    # Lift c with n fixed, since differentiation in n fails at this branch.
    modulus = prime**5
    s = pow(n, p, modulus) * pow(p, -1, modulus) % modulus
    y = 2 * p * pow(n, -p, prime) % prime
    assert branch_value(p, n, 1, prime) == 0
    assert (pow(1 + y, p - 1, prime) - pow(1 - y, p - 1, prime)) % prime == 0

    def fermat(c, mod):
        return (pow(1 - c, p, mod) + pow(s - 1 + c, p, mod) + pow(c, p, mod)) % mod

    c = lift_simple_root(fermat, -s * pow(2, -1, prime) % prime, prime, 5)
    depth_factor = (s + 2 * c) % modulus
    assert depth_factor and depth_factor % prime == 0
    v = lift_simple_root(lambda x, mod: pow(x, p, mod) + 1 - depth_factor,
                         prime - 1, prime, 5)
    values = [branch_value(p, n, side, modulus) for side in (1, v)]
    assert gcd(modulus, *values) == gcd(modulus, depth_factor)


if __name__ == "__main__":
    count = 0
    for prime in (5, 7, 11, 13, 17, 19, 23, 37):
        for depth in (2, 3, 4):
            for coefficient in (-3, -1, 1, 2):
                verify(prime, depth, coefficient)
                count += 1
    print(f"Checked {count} local Fermat inputs and their exact leading digits.")
    seeds = [(5, 191, 2), (7, 197, 5), (11, 3631, 215),
             (13, 937, 83), (17, 647, 10)]
    checked = sum(verify_complement(p, q, root, w)
                  for p, q, root in seeds for w in (1, 2, 4))
    print(f"Checked {checked} complementary phases with prescribed multiplicity.")
    multiple_roots = [(7, 31, 1), (13, 439, 416), (17, 73, 58),
                      (17, 1609, 11), (19, 127, 109), (29, 2857, 1683),
                      (37, 31, 15), (37, 127, 38), (37, 2089, 411), (37, 11161, 9305)]
    for p, prime, n in multiple_roots:
        verify_multiple_root(p, prime, n)
    print(f"Checked {len(multiple_roots)} multiple-root branches modulo fifth powers.")

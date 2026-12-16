"""Local checks for the omitted diagonal in a Wieferich completion."""

from math import gcd


def valuation(value, prime):
    assert value
    result = 0
    while value % prime == 0:
        result += 1
        value //= prime
    return result


def jacobi(value, modulus):
    assert modulus > 0 and modulus % 2 == 1
    value %= modulus
    sign = 1
    while value:
        while value % 2 == 0:
            value //= 2
            if modulus % 8 in (3, 5):
                sign = -sign
        if value % 4 == modulus % 4 == 3:
            sign = -sign
        value, modulus = modulus % value, value
    return sign if modulus == 1 else 0


def pth_root_unit(value, p, precision):
    """Recover the unique pth root mod p^precision from one extra input digit."""
    root = value % p
    assert root and (pow(root, p, p**2) - value) % p**2 == 0
    place = p
    for _ in range(1, precision):
        modulus = place * p**2
        error = (value - pow(root, p, modulus)) % modulus
        assert error % (place * p) == 0
        root += (error // (place * p)) * place
        place *= p
    assert (pow(root, p, place * p) - value) % (place * p) == 0
    return root


def star(odd):
    assert odd % 2
    return odd if odd % 4 == 1 else -odd


def check_prime(p):
    assert pow(2, p - 1, p**2) == 1
    checked = 0
    signs = set()
    for e in (1, 2, 3):
        prec = 2 * e + 4
        modulus = p**prec
        alpha = pth_root_unit(2, p, prec)
        for coefficient in range(-20, 21):
            if coefficient == 0:
                continue
            v = 1
            u = v + coefficient * p**e
            # Model the two-adic condition on the pair, independently of p.
            if not (u % 4 == 0 or u % 8 == 7):
                continue
            assert gcd(u, v) == 1
            up = u**p
            s = pth_root_unit(-up - 1, p, prec)
            assert valuation((s * s - alpha * alpha * u) % modulus, p) == 2 * e + 1
            z = alpha * alpha * u * pow(s, -2, modulus) % modulus
            # In Q_p(zeta_p), 1 - z(1+lambda)^2 has leading term -2z lambda.
            assert z % p == 1 and -2 * z % p != 0
            k = valuation(u - v, 2)
            n = up - 1
            assert valuation(n, 2) == k and valuation(n, p) == e + 1
            denominator = abs(n) // (2**k * p ** (e + 1))
            d = (u - v) // (2**k * p**e)
            symbol = jacobi(p, denominator)
            assert symbol == jacobi(-1, p) * jacobi(star(d), p)
            signs.add(symbol)
            checked += 1
    assert signs == {-1, 1}
    return checked


if __name__ == "__main__":
    for prime in (1093, 3511):
        print(f"p={prime}: {check_prime(prime)} local pairs, both diagonal signs")

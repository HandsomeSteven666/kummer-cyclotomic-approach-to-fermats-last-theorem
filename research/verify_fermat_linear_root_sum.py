"""Check the local leading digit and the real estimates on their own models."""

from decimal import Decimal, localcontext
from math import gcd


def power_root(value, p, digits):
    """Unit pth root modulo p**digits, from the equation one digit deeper."""
    root = value % p
    place = p
    assert root and (pow(root, p, p * p) - value) % (p * p) == 0
    for _ in range(1, digits):
        modulus = place * p * p
        error = (value - pow(root, p, modulus)) % modulus
        assert error % (p * place) == 0
        digit = (error // (p * place)) * pow(root, 1 - p, p) % p
        root += digit * place
        place *= p
    assert (pow(root, p, place * p) - value) % (place * p) == 0
    return root


def local_checks():
    count = 0
    for p in (5, 7, 11, 13, 17, 37, 101):
        for h in (2, 3, 4, 7):
            for scale, base in ((1, 1), (-2, 2), (3, 4), (-4, 3)):
                # Taking a pth power makes a both a p-adic unit and a pth power.
                a = base**p
                S = scale * p**h
                b = S**p // p - a
                digits = 3 * h + 3
                quotient, remainder = divmod(-(a**p + b**p), S**p)
                assert remainder == 0
                c = S * power_root(quotient, p, digits + 1)
                R = power_root(a + c, p, digits)
                T = power_root(b + c, p, digits)
                D = p * (R + T) + 2 * S
                assert D % p ** (3 * h - 2) == 0 and D % p ** (3 * h - 1)
                modulus = p ** (2 * h - 1)
                u = ((R + T) // p ** (h - 1)) * pow(2 * scale, -1, modulus)
                z = 2 * (S // p) * pow(R - T, -1, modulus)
                coefficient = (p - 1) * (2 * p - 1) * pow(6, -1, modulus)
                assert (u + 1 + coefficient * z**2) % modulus == 0
                count += 1
    return count


def split_checks():
    count = 0
    for p, prime, generator in ((5, 11, 2), (7, 29, 2), (11, 23, 5)):
        for depth in (1, 2, 4):
            power = prime**depth
            unity = pow(generator, (prime - 1) * prime ** (depth - 1) // p, power)
            assert pow(unity, p, power) == 1 and unity % prime != 1
            for label in range(p):
                R = 3
                T = (-R * pow(unity, label, power)) % power + power
                assert (R**p + T**p) % power == 0
                assert gcd(power, R + T) == (power if label == 0 else 1)
                count += 1
    return count


def simple_root(value, initial, p, prime, digits):
    root = initial % prime
    assert (root**p - value) % prime == 0
    inverse = pow(p * root ** (p - 1), -1, prime)
    place = prime
    for _ in range(1, digits):
        error = (value - pow(root, p, place * prime)) % (place * prime)
        root += place * (error // place * inverse % prime)
        place *= prime
    assert (pow(root, p, place) - value) % place == 0
    return root


def tame_models():
    counts = [0, 0, 0]
    for p, primes in ((5, (2, 3, 7, 11, 31)), (7, (2, 3, 5, 29))):
        for prime in primes:
            labels = [i for i in range(1, prime) if pow(i, p, prime) == 1]
            for m in (1, 2, 3):
                S = p * prime**m
                a, b = 1, S**p // p - 1
                digits = 3 * m + 4
                for label_c in labels:
                    t = simple_root(-(a**p + b**p) // S**p, -label_c,
                                    p, prime, digits)
                    c = S * t
                    R = simple_root(a + c, 1, p, prime, digits)
                    for label_t in labels:
                        T = simple_root(b + c, -label_t, p, prime, digits)
                        D = p * (R + T) + 2 * S
                        if label_t != 1:
                            assert D % prime
                            counts[0] += 1
                        elif label_c != 1:
                            assert D % prime**m == 0 and D % prime ** (m + 1)
                            counts[1] += 1
                        else:
                            assert D % prime ** (3 * m + int(prime == 2)) == 0
                            counts[2] += 1
    return counts


def real_checks():
    count = 0
    with localcontext() as context:
        context.prec = 100
        one = Decimal(1)
        for p in (5, 7, 11, 17, 37, 101):
            exponent = one / p
            for i in range(1, 51):
                tau = Decimal(i) / 100
                v = (1 - tau**p) ** exponent
                J = (p / sum(v**j for j in range(p))) ** exponent
                err = p * ((v + tau) ** exponent - (1 - tau) ** exponent) - 2 * tau * J
                assert abs(err) <= 10 * tau**3
                count += 1
    return count


def first_case_models():
    counts = [0, 0]
    for p in (5, 7):
        primes = [q for q in range(2, 1100) if q != p
                  and all(q % d for d in range(2, int(q**0.5) + 1))]
        split = next(q for q in primes if q % p == 1 and pow(p, (q - 1) // p, q) == 1)
        for q in (2, 3, split):
            labels = [j for j in range(1, q) if pow(j, p, q) == 1]
            root_p = next(j for j in range(1, q) if pow(j, p, q) == p % q)
            for m in (1, 2, 4):
                S = q**m
                y = 1 - S**p
                digits = (p + 2) * m + 2
                x = S * simple_root((1 - y**p) // S**p, root_p, p, q, digits)
                R = simple_root(x + y, 1, p, q, digits)
                for label in labels:
                    T = simple_root(1 - x, label, p, q, digits)
                    L = p ** (p - 1) * (R - T)**p - 2**p * S**p
                    if label == 1:
                        assert L % q ** ((p + 2) * m) == 0
                        counts[0] += 1
                    else:
                        assert L % q and pow(x // S * pow(T, 1 - p, q), p, q) == p % q
                        counts[1] += 1
    return counts


if __name__ == "__main__":
    print("p-adic models:", local_checks())
    print("prime-power labels:", split_checks())
    print("tame models (first, second, trivial):", tame_models())
    print("first-case models (trivial, split):", first_case_models())
    print("real points:", real_checks())

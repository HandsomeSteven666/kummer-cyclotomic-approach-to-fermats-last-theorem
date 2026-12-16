"""Verify the two residue certificates and the forced coordinate-prime counts."""

from dataclasses import dataclass
from math import isqrt, prod


@dataclass(frozen=True)
class Certificate:
    p: int
    m: int
    q: int
    generator: int
    zeta: int
    subgroup_generator: int
    cyclotomic_product: int
    product_symbol: int
    p_symbol: int


CASES = (
    Certificate(16843, 22, 370547, 2, 118287, 143197, 329538, 168587, 294702),
    Certificate(
        2124679, 64, 135979457, 3, 88748035, 21717696,
        116621570, 108227086, 41160574,
    ),
)


def is_prime(number):
    if number < 2:
        return False
    return all(number % d for d in range(2, isqrt(number) + 1))


def prime_divisors(number):
    factors = []
    for d in range(2, isqrt(number) + 1):
        if number % d == 0:
            factors.append(d)
            while number % d == 0:
                number //= d
    if number > 1:
        factors.append(number)
    return factors


def square_weight_product(p, q, zeta):
    # At the end the second and third products give exponents j and j(j+1)/2.
    first = second = third = 1
    inverse_zeta = pow(zeta, -1, q)
    root = 1
    for _ in range(p - 1, 0, -1):
        root = root * inverse_zeta % q
        first = first * (1 - root) % q
        second = second * first % q
        third = third * second % q
    return third * third * pow(second, -1, q) % q


def paired_symbol(p, m, q, zeta):
    # Pair j with p-j in C_p^m, where their exponents agree modulo q-1=mp.
    root = conjugate = product = 1
    inverse_zeta = pow(zeta, -1, q)
    for j in range(1, (p + 1) // 2):
        root = root * zeta % q
        conjugate = conjugate * inverse_zeta % q
        pair = (2 - root - conjugate) % q
        product = product * pow(pair, m * (j * j % p), q) % q
    return product


def verify(cert):
    p, m, q, g = cert.p, cert.m, cert.q, cert.generator
    assert is_prime(p) and is_prime(q)
    assert q == m * p + 1 and m % p != 0
    assert all(pow(g, (q - 1) // d, q) != 1 for d in prime_divisors(q - 1))
    assert pow(g, m, q) == cert.zeta and pow(g, p, q) == cert.subgroup_generator
    subgroup = {pow(cert.subgroup_generator, j, q) for j in range(m)}
    assert len(subgroup) == m
    assert all((-1 - x) % q not in subgroup for x in subgroup)
    cp = square_weight_product(p, q, cert.zeta)
    assert cp == cert.cyclotomic_product
    assert pow(cp, m, q) == paired_symbol(p, m, q, cert.zeta) == cert.product_symbol
    assert cert.product_symbol != 1
    assert pow(p, m, q) == cert.p_symbol != 1
    print(f"p={p}, q={q}, m={m}, C_p={cp}, C_p^m={cert.product_symbol}, p^m={cert.p_symbol}")


def forced_primes(p, bound):
    """Find q=mp+1 with p not dividing m and no nonzero pth powers summing to -1."""
    result = []
    for m in range(2, bound + 1, 2):
        if m % p == 0 or m % 3 == 0:
            continue  # For 3 | m the two primitive cube roots sum to -1.
        q = m * p + 1
        if not is_prime(q):
            continue
        factors = prime_divisors(m)
        for h in range(2, q):
            generator = pow(h, p, q)
            if all(pow(generator, m // factor, q) != 1 for factor in factors):
                break
        subgroup = set()
        current = 1
        for _ in range(m):
            subgroup.add(current)
            current = current * generator % q
        assert current == 1 and len(subgroup) == m
        if all((-1 - x) % q not in subgroup for x in subgroup):
            result.append(q)
    return result


def verify_stickelberger_weight_three(cert, expected_digit):
    """Compute the Teichmüller scalar modulo p² by two independent enumerations."""
    p = cert.p
    modulus = p * p
    # omega(j) = j^p mod p². Reduce -3p modulo phi(p²).
    exponent = p * (p - 4)
    direct = sum(pow(j, exponent, modulus) for j in range((p + 1) // 2, p)) % modulus

    # Traverse j = g^i mod p, while omega(j)^(-3) advances geometrically.
    generator = cert.generator
    assert all(pow(generator, (p - 1) // d, p) != 1 for d in prime_divisors(p - 1))
    ratio = pow(pow(generator, -3, modulus), p, modulus)
    residue = weight = 1
    geometric = 0
    for _ in range(p - 1):
        if 2 * residue > p:
            geometric += weight
        residue = residue * generator % p
        weight = weight * ratio % modulus
    assert residue == weight == 1
    assert direct == geometric % modulus == p * expected_digit
    assert 0 < expected_digit < p
    print(f"p={p}, c3 mod p^2={direct}, c3/p mod p={expected_digit}")


if __name__ == "__main__":
    for case in CASES:
        verify(case)
    for case, digit in zip(CASES, (14466, 1910480)):
        verify_stickelberger_weight_three(case, digit)
    for p, count, decimal_order in ((37, 10, 34), (16843, 32, 216), (2124679, 16, 143)):
        primes = forced_primes(p, 1000)
        product = prod(primes)
        assert len(primes) == count and 10**decimal_order < product < 10**(decimal_order + 1)
        print(f"p={p}, forced={count}, floor(log10(product))={decimal_order}, "
              f"m={[(q - 1) // p for q in primes]}")
        blind = []
        for q in primes:
            m = (q-1)//p
            for h in range(2, q):
                zeta = pow(h, m, q)
                if zeta != 1:
                    break
            if pow(square_weight_product(p, q, zeta), m, q) == 1:
                blind.append(q)
        assert blind == ([2591] if p == 37 else [])
        print(f"p={p}, detecting primes={len(primes)-len(blind)}, splitting primes={blind}")

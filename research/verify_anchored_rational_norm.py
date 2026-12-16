"""Check preservation of tame unit readings under the anchored norm lift."""

from itertools import product
from math import prod

from flint import fq_default_ctx

from verify_second_case_depth_four_lift import small_prime


def valuation(n, p):
    assert n != 0
    order = 0
    while n % p == 0:
        n //= p
        order += 1
    return order


def orbit_sum(p, j, r):
    if r >= j:
        return 1
    modulus = p**j
    ratio = pow(1 + p, -(p ** (r - 1)), modulus)
    term = 1
    total = 0
    for _ in range(p ** (j - r)):
        total += term
        term = term * ratio % modulus
    return total % modulus


def residue_prime(p, r, residue_degree):
    offset = 1 if residue_degree == 1 else -1
    for k in range(2, 500, 2):
        if k % p == 0:
            continue
        ell = k * p**r + offset
        if small_prime(ell):
            return ell
    raise AssertionError((p, r, residue_degree))


def residue_root(field, field_size, order, p):
    for offset in range(1, 200):
        candidate = field.gen() + offset
        if candidate == 0:
            continue
        root = candidate ** ((field_size - 1) // order)
        if root ** (order // p) != 1:
            assert root**order == 1
            return root
    raise AssertionError((field_size, order))


def check_readings(p, j, r, residue_degree, ell):
    q = ell**residue_degree
    assert valuation(q - 1, p) == r
    degree = p ** max(0, j - r)
    upper_size = q**degree
    field = fq_default_ctx(ell, degree * residue_degree)
    modulus = p**j
    xi = residue_root(field, upper_size, modulus, p)
    xi_two = xi ** p ** (j - 2)
    norm_index = (upper_size - 1) // (q - 1)
    assert norm_index % degree == 0
    norm_inverse = pow(norm_index // degree, -1, p * p)
    weight_sum = orbit_sum(p, j, r)
    readings = 0
    losses = 0
    for kappa, multiple in product((p - 1, (p - 1) // 2), (1, 2, p, p * p)):
        w = degree * multiple
        upper_valuation = multiple * weight_sum % modulus
        bottom_root = xi_two**kappa
        preimage = xi ** (p ** (min(r, j) - 2) * kappa * norm_inverse)
        assert preimage**norm_index == bottom_root
        symbol_exponent = -upper_valuation * ((upper_size - 1) // modulus)
        expected = xi ** (-kappa * w * ((q - 1) // (p * p)) % modulus)
        assert preimage**symbol_exponent == expected
        assert bottom_root**symbol_exponent == expected**degree
        readings += 1
        losses += bottom_root**symbol_exponent != expected
    return readings, losses


def log_mod(unit, p, precision):
    x = unit - 1
    assert x % (p * p) == 0
    modulus = p**precision
    result = 0
    for k in range(1, precision + 1):
        p_part = p ** valuation(k, p)
        digit = pow(x, k, modulus * p_part) // p_part
        term = digit * pow(k // p_part, -1, modulus)
        result += term if k % 2 else -term
    return result % modulus


def check_log_sum(p, j, prime_data):
    e = p - 1
    modulus = p ** (j + 2)
    count = 0
    for multiplier in (1, 2, p, p + 1):
        weights = [multiplier * p ** max(0, j - r) for r, _, _ in prime_data]
        x = prod(pow(ell, w, modulus) for (_, _, ell), w in zip(prime_data, weights))
        x_to_e = pow(x, e, modulus)
        sum_q = sum(
            (e // f) * w * (ell**f - 1)
            for (_, f, ell), w in zip(prime_data, weights)
        )
        assert log_mod(x_to_e, p, j + 2) == sum_q % modulus
        count += 1
    return count


def main():
    orbit_checks = 0
    readings = 0
    losses = 0
    log_checks = 0
    for p in (5, 7, 11, 13, 17, 19):
        for j in range(3, 7):
            for r in range(2, j):
                assert orbit_sum(p, j, r) == p ** (j - r)
                orbit_checks += 1
        prime_data = [(r, f, residue_prime(p, r, f)) for r, f in product((2, 3), (1, 2))]
        for j in range(2, 7):
            log_checks += check_log_sum(p, j, prime_data)
        if p in (5, 7):
            for j in (2, 3, 4):
                for r, f, ell in prime_data:
                    count, loss_count = check_readings(p, j, r, f, ell)
                    readings += count
                    losses += loss_count
    assert losses > 0
    print(f"Orbit sums: {orbit_checks}; finite-field readings: {readings}; "
          f"losses from direct extension: {losses}; rational log sums: {log_checks}")


if __name__ == "__main__":
    main()

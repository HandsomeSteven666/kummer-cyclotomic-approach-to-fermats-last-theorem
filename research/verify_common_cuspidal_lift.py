"""Check the norm weights, local lift bounds and nonsplit residue terms."""

from itertools import product

from flint import fmpz_mod_poly_ctx, fq_default_ctx
from verify_second_case_depth_four_lift import small_prime, unit_root


def cyclic_projection(p, level):
    order = p**level
    return [pow(1 + p, -j, order) for j in range(p ** (level - 1))]


def check_weights(p):
    checked = 0
    for level in (2, 3, 4):
        order = p**level
        current = cyclic_projection(p, level)
        lower = cyclic_projection(p, level - 1)
        for i, weight in enumerate(current):
            assert (current[i - 1] - (1 + p) * weight) % order == 0
            assert weight % (order // p) == lower[i % len(lower)]
            assert (weight - 1) % p == 0
            if level == 2:
                assert ((weight - 1) // p + i) % p == 0
            checked += 1
        assert current[0] == 1
    cubic_weights = cyclic_projection(p, 3)
    assert sum(cubic_weights[::p]) % p**3 == p
    return checked


def valuation(n, p):
    assert n != 0
    result = 0
    while n % p == 0:
        result += 1
        n //= p
    return result


def check_local_lift_bound(p):
    checks = 0
    for stored, height, depth in product((1, 2), (2, 3, 4), (2, 3, 4, 5)):
        assert height >= stored
        allowed = {
            value % p**stored
            for value in range(p**height)
            if value * p**depth % p**height == 0
        }
        for digit in range(p**stored):
            expected = digit == 0 or depth + valuation(digit, p) >= height
            assert (digit in allowed) == expected
            checks += 1
    return checks


def primes_at_depth(p, depth):
    candidates = (1 + k * p**depth for k in range(1, 600) if k % p)
    primes = [ell for ell in candidates if small_prime(ell)][:2]
    assert len(primes) == 2
    return primes


def check_residues(p, ell, depth):
    order = p**3
    if depth == 2:
        xi_at_base = unit_root(ell, p**2, p)
        modulus = fmpz_mod_poly_ctx(ell)([-xi_at_base] + [0] * (p - 1) + [1])
        field = fq_default_ctx(modulus=modulus)
        xi = field.gen()
        norm_power = (ell**p - 1) // (ell - 1)
        weights = (p, 2 * p, p**2, p**2 + 3 * p)
    else:
        field = fq_default_ctx(ell, 1)
        xi = field(unit_root(ell, order, p))
        weights = (1, 2, p, p**2 + 1)
    assert xi**order == 1 and xi**(p**2) != 1
    checks = 0
    visible_after_division = 0
    for w, phase in product(weights, range(p)):
        unit = xi ** (p**2 * phase)
        if depth == 2:
            norm_unit = xi ** (p * phase)
            assert norm_unit**norm_power == unit
            from_stabilizer = (w // p) * sum(cyclic_projection(p, 3)[::p])
            assert from_stabilizer % order == w
            relative_reading = norm_unit ** (-from_stabilizer * ((ell**p - 1) // order))
            expected = -p**2 * (w // p) * phase * ((ell - 1) // p**2)
            assert unit ** (-from_stabilizer * ((ell**p - 1) // order)) == relative_reading**p
            if relative_reading != 1:
                assert relative_reading**p == 1
                visible_after_division += 1
        else:
            relative_reading = unit ** (-w * ((ell - 1) // order))
            expected = -p**2 * w * phase * ((ell - 1) // order)
            assert unit ** ((ell - 1) // p**2) == 1
        assert relative_reading == xi**expected
        checks += 1
    return checks, visible_after_division


def main():
    primes = (5, 7, 11, 13, 17)
    weights = sum(check_weights(p) for p in primes)
    bounds = sum(check_local_lift_bound(p) for p in primes)
    residues = 0
    retained_terms = 0
    for p, depth in product(primes, (2, 3, 4)):
        for ell in primes_at_depth(p, depth):
            checked, retained = check_residues(p, ell, depth)
            residues += checked
            retained_terms += retained
    print(f"Projection weights: {weights}; local lift bounds: {bounds}; residue terms: {residues}")
    print(f"Nonsplit terms recovered by the norm formula: {retained_terms}")


if __name__ == "__main__":
    main()

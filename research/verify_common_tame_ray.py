"""Recheck finite residue coordinates, the lifting constraint, and the phase rank."""

from itertools import product

from flint import fq_default_ctx

from verify_anchored_rational_norm import (
    log_mod,
    residue_prime,
    residue_root,
    valuation,
)
from verify_shared_ratio_third_phases import cusp_products, signed_root


def check_tame_coordinates(p, r, f):
    ell = residue_prime(p, r, f)
    q = ell**f
    e = p - 1
    order = p**r
    assert valuation(q - 1, p) == r
    field = fq_default_ctx(ell, f)
    eta = residue_root(field, q, order, p)
    xi_two = eta ** (p ** (r - 2))
    zeta = xi_two**p
    unit_exponent = (q - 1) // order
    weight = (q - 1) // (p * p)
    checks = 0
    for cusp, phase_a, phase_b in product((0, 1), (0, 1, p - 1), (0, 1, p - 1)):
        powers = cusp_products(zeta, p, cusp, precision=3)
        kappa_a, kappa_b = (e // 2, e) if cusp == 0 else (e, e // 2)
        kappa_c = kappa_a - kappa_b
        phase_exponents = (kappa_a + p * phase_a, kappa_b + p * phase_b, kappa_c)
        roots = (
            signed_root(xi_two**exponent, powered, p)
            for exponent, powered in zip(phase_exponents, powers)
        )
        for root, exponent in zip(roots, phase_exponents):
            symbol = root**unit_exponent
            assert symbol == eta ** (weight * exponent)
            assert symbol ** (p * p) == 1 and symbol**p != 1
            for shift in (0, 1, p - 1):
                moved = eta ** pow(1 + p * shift, -1, order)
                assert symbol == moved ** (weight * exponent * (1 + p * shift))
                checks += 1

        phase_difference = p * weight * (phase_a - phase_b)
        assert phase_difference * p % order == 0
        local_zeta = -((q - 1) // p)
        local_sum = local_zeta * pow(2, -1, order) * (1 if cusp == 0 else -1)
        assert (local_sum - p * weight * kappa_c * pow(e, -1, order)) % order == 0

    for sign, cusp in product((1, -1), (0, 1)):
        exponent = 1 if cusp == 0 else 0
        unit = zeta**exponent / (1 - sign * zeta)
        conjugate = zeta**-exponent / (1 - sign / zeta)
        assert (unit / conjugate) ** unit_exponent == zeta ** (
            (2 * exponent - 1) * unit_exponent
        )
    assert eta**ell == eta ** pow(ell, p ** (r - 1), order)
    return checks


def lifting_digit(prime_data, p, level, weights):
    return sum(
        ((p - 1) // f) * w * ((ell**f - 1) // p)
        for (_, f, ell), w in zip(prime_data, weights)
    ) % (p**level)


def check_lifts(p, level):
    base = [(r, f, residue_prime(p, r, f)) for r, f in ((2, 1), (3, 2), (level, 1))]
    old_modulus = p ** (level - 1)
    new_modulus = p**level
    e = p - 1
    checks = 0
    for signs in ((1, 1, -1), (-1, 2, 1), (p, -1, 1)):
        weights = [sign * p ** max(0, level - r) for (r, _, _), sign in zip(base, signs)]
        digit = lifting_digit(base, p, level, weights)
        rational = 1
        for (_, _, ell), weight in zip(base, weights):
            rational = rational * pow(ell, weight, p * new_modulus) % (p * new_modulus)
        exact_log = log_mod(pow(rational, e, p * new_modulus), p, level + 1)
        assert digit == exact_log // p

        for changes in product((0, 1, p - 1), repeat=len(base)):
            lifted = [w + old_modulus * change for w, change in zip(weights, changes)]
            assert all(
                p**r * w % new_modulus == 0 for (r, _, _), w in zip(base, lifted)
            )
            assert lifting_digit(base, p, level, lifted) == digit
            checks += 1

        assert digit % old_modulus == 0
        shallow = (1, 1, residue_prime(p, 1, 1))
        shallow_digit = lifting_digit([shallow], p, level, [old_modulus])
        repairs = [
            coefficient
            for coefficient in range(p)
            if (digit + coefficient * shallow_digit) % new_modulus == 0
        ]
        assert len(repairs) == 1

    blocked_weight = p ** (level - 3)
    assert p**2 * blocked_weight % old_modulus == 0
    for change in range(p):
        assert p**2 * (blocked_weight + old_modulus * change) % new_modulus != 0
    return checks


def check_phase_rank(p):
    order = p * p
    e = p - 1
    half = e // 2
    count = 0
    for alpha, beta in product(range(p), repeat=2):
        row_a = (half, half + p * alpha, e, e + p * beta)
        row_b = (e, e, half, half)
        det = (row_a[0] * row_b[2] - row_a[2] * row_b[0]) % order
        assert det % p != 0
        row_c = (-half, -half, half, half)
        gap = tuple((a - b - c) % order for a, b, c in zip(row_a, row_b, row_c))
        projection = {
            tuple((x * a + y * b) % order for a, b in zip(row_a, row_b))
            for x, y in product(range(0, order, p), repeat=2)
        }
        assert (gap in projection) == (alpha == beta == 0)

        torsion = (p * e % order,) * len(row_a)
        torsion_line = {
            tuple(coefficient * z % order for z in torsion)
            for coefficient in range(p)
        }
        side_product = tuple((a + b) % order for a, b in zip(row_a, row_b))
        assert tuple(2 * p * pow(3, -1, order) * z % order for z in side_product) == torsion
        assert side_product not in torsion_line
        assert tuple(p * z % order for z in side_product) in torsion_line
        count += 1
    return count


def check_depth(p, h):
    e = p - 1
    modulus = p**(h + 1)
    count = 0
    for a, c_zero in product((1, 2, p - 1), repeat=2):
        b = -a + p ** (p * h - 1)
        c = p**h * c_zero
        ratio = (a + c) * pow(b + c, -1, modulus) % modulus
        log_ratio = log_mod(pow(ratio, e, modulus), p, h + 1)
        assert log_ratio % p == 0
        log_u = log_ratio // p
        assert valuation(log_u, p) == h - 1
        obstructed = log_u // p
        comparison = -e * pow(4, -1, p ** (h - 2)) * (log_u // (p * p))
        assert obstructed % (p ** (h - 1)) == (
            2 * e * p ** (h - 2) * c_zero * pow(a, -1, p)
        ) % (p ** (h - 1))
        assert obstructed % (p ** (h - 1)) == (
            -4 * p * pow(e, -1, p ** (h - 1)) * comparison
        ) % (p ** (h - 1))
        count += 1
    return count


def main():
    p_values = (5, 7, 11, 13)
    tame = sum(check_tame_coordinates(p, r, f) for p, r, f in product(
        p_values, (2, 3, 4), (1, 2)
    ))
    lifts = sum(check_lifts(p, level) for p, level in product(p_values, (3, 4, 5)))
    ranks = sum(check_phase_rank(p) for p in p_values)
    depths = sum(check_depth(p, h) for p, h in product(p_values, (4, 5, 8)))
    print(f"{tame} tame coordinate readings, {lifts} lifts, "
          f"{ranks} phase ranks, {depths} depth comparisons passed")


if __name__ == "__main__":
    main()

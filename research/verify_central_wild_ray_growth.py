"""Check the first wild-ray digit from periods and the finite module lengths."""

from itertools import product
from math import comb

from flint import fmpz_mat, fmpz_mod_poly_ctx, fq_default_ctx
from sympy import isprime, n_order, primitive_root

from verify_central_reflection_and_long_factor import (
    check_period_identity,
    harmonic_coefficients,
    pi_coefficients,
    residue_characters,
)


def period_sums(p, ell, g):
    degree = int(n_order(p, ell))
    field = fq_default_ctx(p, degree)
    ring = fmpz_mod_poly_ctx(p**2)
    defining = ring([int(c) for c in field.modulus().coeffs()])
    for offset in range(200):
        root = (field.gen() + offset) ** ((p**degree - 1) // ell)
        if root and root != 1:
            break
    else:
        raise AssertionError((p, ell, degree))
    lifted = ring(root.to_list()).pow_mod(p**degree, defining)
    assert lifted.pow_mod(ell, defining) == 1

    labels = [0] * ell
    index = 1
    for exponent in range(ell - 1):
        labels[index] = exponent % p
        index = index * g % ell
    periods = [ring([0]) for _ in range(p)]
    power = lifted
    for index in range(1, ell):
        periods[labels[index]] += power
        power = power * lifted % defining
    assert all(period.degree() <= 0 for period in periods)
    assert sum(periods, ring([1])) == 0
    return [int(period[0]) for period in periods]


def gauss_ray_digit(p, ell):
    assert isprime(ell) and (ell - 1) % p**2 == 0
    assert pow(p, (ell - 1) // p, ell) == 1
    g = int(primitive_root(ell))
    periods = period_sums(p, ell, g)
    ring = fmpz_mod_poly_ctx(p**2)
    lam = ring([0, 1])
    zeta = ring([1, -1])
    defining = ring([(-1) ** j * comb(p, j + 1) for j in range(p)])
    assert zeta.pow_mod(p, defining) == 1
    projected = ring([1])
    for t in range(1, p):
        gauss = -sum(
            (value * zeta.pow_mod(-label * t % p, defining)
             for label, value in enumerate(periods)), ring([0])
        )
        projected = projected * gauss.pow_mod(-pow(t, -1, p) % p, defining) % defining
    angular = -int(projected[1]) % p
    normalized = projected * zeta.pow_mod(-angular % p, defining) % defining - 1
    assert all(int(c) % p == 0 for c in normalized.coeffs())
    assert int(normalized[0]) % p**2 == 0
    local = int(normalized[1]) // p
    assert (normalized + local * lam.pow_mod(p, defining)) % defining % lam**2 == 0

    finite_zeta = pow(g, (ell - 1) // p, ell)
    value = pow(p, (ell - 1) // p**2, ell)
    tame = next(j for j in range(p) if pow(finite_zeta, j, ell) == value)
    return periods, local, tame, (local - tame) % p


def wild_ray_lengths(p, k, m, depth):
    e = p - 1
    # Integral matrix for multiplication by gamma-1 in the power basis.
    pi = fmpz_mat(e, e)
    for j in range(e - 1):
        pi[j + 1, j] = 1
    for j in range(e):
        pi[j, e - 1] = -comb(p, j + 1)
    relation = pi**(e + k)
    second = fmpz_mat(e, e) if m == k else -(pi**(e + m))
    modulus = fmpz_mat(e, e)
    for j in range(e):
        modulus[j, j] = p**depth
    presentation = fmpz_mat([
        [int(relation[i, j]) for j in range(e)] + [0] * e
        for i in range(e)
    ] + [
        [int(second[i, j]) for j in range(e)] + [int(modulus[i, j]) for j in range(e)]
        for i in range(e)
    ])
    smith = presentation.snf()
    actual = sorted(int(smith[j, j]) for j in range(2 * e))
    if depth == 0:
        lengths = (0, e + k)
    elif depth == 1:
        lengths = (e, e + k)
    else:
        lengths = (e + m, depth * e + k - m)
    expected = []
    for length in lengths:
        quotient, remainder = divmod(length, e)
        expected += [p**quotient] * (e - remainder) + [p**(quotient + 1)] * remainder
    assert actual == sorted(expected), (p, k, m, depth, actual, expected)


def main():
    checked = 0
    for p in (5, 7, 11):
        for k in range(1, p):
            for m, depth in product(range(k + 1), range(5)):
                wild_ray_lengths(p, k, m, depth)
                checked += 1
    print(f"Verified {checked} integral Smith forms.")
    p = 5
    samples = ((251, 1, 4, 1, 3), (21001, 2, 1, 1, 0),
               (26501, 2, 1, 4, 2), (28001, 1, 1, 4, 2))
    for ell, length, expected_local, expected_tame, expected_digit in samples:
        assert ell % p**3 == 1
        labels = residue_characters(p, (ell,), (1,))
        moments = harmonic_coefficients(p, ell, labels)
        coefficients = pi_coefficients(p, moments, 1)
        assert next(j for j, coefficient in enumerate(coefficients) if coefficient) == length
        check_period_identity(p, (ell,), labels, moments)
        periods, local, tame, digit = gauss_ray_digit(p, ell)
        assert (local, tame, digit) == (expected_local, expected_tame, expected_digit)
        print(f"p={p}, conductor={ell}, length={length}, periods={periods}, local={local}, "
              f"tame={tame}, first_wild_digit={digit}")


if __name__ == "__main__":
    main()

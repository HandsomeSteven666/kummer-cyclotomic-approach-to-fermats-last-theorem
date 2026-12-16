"""Recompute side Gauss digits and the fixed effective-prime tests."""

from itertools import product
from math import prod

from flint import fq_default_ctx
from sympy import isprime, n_order, nthroot_mod, primitive_root, primerange

from verify_central_wild_ray_growth import gauss_ray_digit
from verify_single_effective_gauss_compatibility import check_conductor


def cross_gauss_factor(p, conductor, ell, zeta):
    degree = int(n_order(ell, conductor))
    field = fq_default_ctx(ell, degree)
    exponent = (ell**degree - 1) // conductor
    for shift in range(200):
        root = (field.gen() + shift) ** exponent
        if root and root != 1:
            break
    else:
        raise AssertionError((ell, conductor))
    assert root**conductor == 1

    g = int(primitive_root(conductor))
    labels = [0] * conductor
    index = 1
    for value in range(conductor - 1):
        labels[index] = value % p
        index = index * g % conductor
    periods = [field.zero() for _ in range(p)]
    power = root
    for index in range(1, conductor):
        periods[labels[index]] += power
        power *= root

    order = p**2
    coefficients = [0] + [
        pow(pow(t, p, order), -1, order) for t in range(1, p)
    ]
    normalizer = pow(sum(t * coefficients[t] for t in range(1, p)), -1, order)
    alpha = 1
    for t in range(1, p):
        gauss = sum((period * pow(zeta, -t * label, ell)
                     for label, period in enumerate(periods)), field.zero())
        radicand = gauss**p
        assert radicand != 0 and radicand**ell == radicand
        residue = int(radicand.to_list()[0])
        alpha = alpha * pow(residue, coefficients[t] * normalizer % order, ell) % ell
    conductor_root = pow(g, (conductor - 1) // p, conductor)
    expected = next(i for i in range(p) if pow(conductor_root, i, conductor) ==
                    pow(ell, (conductor - 1) // p, conductor))
    assert pow(alpha, (ell - 1) // p, ell) == pow(zeta, expected, ell)
    return alpha


def check_transfer():
    p, conductor = 5, 251
    counts = {2: 0, 3: 0}
    primes = {2: 0, 3: 0}
    for ell in primerange(101, 20000):
        if ell == conductor or (ell - 1) % p**2:
            continue
        kind = 3 if (ell - 1) % p**3 == 0 else 2
        if primes[kind] == 4:
            continue
        xi2 = pow(int(primitive_root(ell)), (ell - 1) // p**2, ell)
        zeta = pow(xi2, p, ell)
        alpha = cross_gauss_factor(p, conductor, ell, zeta)
        zeta_powers = {pow(zeta, i, ell): i for i in range(p)}
        ordinary = zeta_powers[pow(alpha, (ell - 1) // p, ell)]
        if (ordinary == 0) != (kind == 3):
            continue
        primes[kind] += 1
        digits = {pow(xi2, i, ell): i for i in range(p**2)}
        index = digits[pow(alpha, (ell - 1) // p**2, ell)]
        for w, signed in product(range(1, p), (-1, 1)):
            target = signed * (p - 1) // 2
            numerator = (w * index - target * (ell - 1) // p**2) % p**2
            if numerator % p:
                continue
            for phase in range(p):
                shifted = pow(xi2, 1 + p * phase, ell)
                value = pow(shifted, target, ell) * pow(alpha, -w, ell) % ell
                root = nthroot_mod(value, p, ell)
                assert root is not None and pow(int(root), p, ell) == value
                direct = zeta_powers[pow(int(root), (ell - 1) // p, ell)]
                assert (-direct - numerator // p + w * phase * ordinary) % p == 0
                counts[kind] += 1
        if primes[2] == primes[3] == 4:
            break
    assert primes == {2: 4, 3: 4}
    return counts


def p_ray_value(p, ell, xi2):
    order = p**2
    teichmuller = [pow(t, p, order) for t in range(1, p)]
    radicand = 1
    for shift in range(p):
        action = pow(1 + p, shift, order)
        unit = prod(1 - pow(xi2, action * d % order, ell) for d in teichmuller) % ell
        radicand = radicand * pow(unit, pow(action, -1, order), ell) % ell
    value = pow(radicand, (ell - 1) // order, ell)
    return next(j for j in range(order) if pow(xi2, j, ell) == value)


def check_side_conditions():
    p = 5
    for ell in (251, 21001, 26501, 28001):
        xi2 = pow(int(primitive_root(ell)), (ell - 1) // p**2, ell)
        value = p_ray_value(p, ell, xi2)
        _, gauss_local, _, _ = gauss_ray_digit(p, ell)
        assert value % p == 0 and (value // p * (p - 1) + gauss_local) % p == 0

    for ell, expected in ((827501, 15), (1949251, 20), (3678751, 0)):
        assert isprime(ell) and ell % p**3 == 1
        xi2 = pow(int(primitive_root(ell)), (ell - 1) // p**2, ell)
        zeta = pow(xi2, p, ell)
        assert pow(p, (ell - 1) // p**2, ell) == 1
        assert all(pow(1 - pow(zeta, t, ell), (ell - 1) // p**2, ell) == 1
                   for t in range(1, p))
        value = p_ray_value(p, ell, xi2)
        assert value == expected
        print(f"p={p}, side conductor={ell}: all lambda_t are p^2 powers, F_P mod p^2={value}")


def main():
    counts = check_transfer()
    print(f"Verified {counts[2]} shallow and {counts[3]} deep cross-Gauss phase readings.")
    check_side_conditions()
    _, _, pairs = check_conductor(5, 1080251)
    assert len(pairs) == 16
    print("Central conductor 1080251 passes the earlier finite compatibility test.")


if __name__ == "__main__":
    main()

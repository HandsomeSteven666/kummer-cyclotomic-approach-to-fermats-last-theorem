"""Recompute the single-effective-prime congruences and local Fermat states."""

from math import comb, prod

from sympy import isprime, nthroot_mod, primitive_root

from verify_maximal_central_power_exclusion import bernoulli_mod
from verify_side_angular_ray_and_branch_transfer import lift_simple_root


def factorial_blocks(p, ell):
    block = (ell - 1) // p
    values = [1]
    for label in range(1, p):
        value = values[-1]
        for term in range((label - 1) * block + 1, label * block + 1):
            value = value * term % ell
        values.append(value)
    return values


def check_leading_coefficients(p, ell):
    block = (ell - 1) // p
    factorials = factorial_blocks(p, ell)
    count = 0
    for label in range(1, p):
        for degree in range(label * block + 1):
            value = sum(pow(a, -label * block, ell) * comb(a, degree)
                        for a in range(1, ell))
            expected = -pow(factorials[label], -1, ell) if degree == label * block else 0
            assert value % ell == expected % ell
            count += 1
    return count


def gauss_exponents(p, weights):
    precision = p**3
    omega = [0] + [pow(t, p**2, precision) for t in range(1, p)]
    result = {}
    for weight in weights:
        d = [0] + [pow(omega[t], -weight, precision) for t in range(1, p)]
        divisor = sum(t * d[t] for t in range(1, p)) % precision
        if weight == 1:
            factor = -p * pow(divisor, -1, p**2)
        else:
            assert divisor % p == 0 and divisor % p**2 != 0
            factor = -pow(divisor // p, -1, p**2)
        result[weight] = d, factor
    return result


def unit_exponents(p, weight):
    modulus = p**3
    return [0] + [pow(pow(t, p**2, modulus), -weight, modulus) for t in range(1, p)]


def correction_vector(p, even_weights):
    def vector(weight):
        d = unit_exponents(p, weight)
        coefficients = [0] * ((p - 1) // 2 + 1)
        for t in range(2, p):
            coefficients[min(t - 1, p + 1 - t)] += d[t]
            coefficients[min(t, p - t)] -= d[t]
        return coefficients

    reference = vector(1)
    numerator = reference.copy()
    for i in even_weights:
        factor = bernoulli_mod(i, p)
        numerator = [value - factor * (current - base)
                     for value, current, base in zip(numerator, vector(i), reference)]
    assert all(value % p == 0 for value in numerator)
    return [value // p % p**2 for value in numerator]


def check_circular_correction(p, ell, xi3, correction, index):
    xi2 = pow(xi3, p, ell)
    zeta = pow(xi2, p, ell)

    def real_generator(root, order, t):
        return (pow(root, (1 - t) * pow(2, -1, order) % order, ell)
                * (1 - pow(root, t, ell)) * pow(1 - root, -1, ell)) % ell

    def read_unit(root, order):
        return prod(pow(real_generator(root, order, t), correction[t], ell)
                    for t in range(2, (p - 1) // 2 + 1)) % ell

    units = [read_unit(pow(xi2, 1 + p * shift, ell), p**2) for shift in range(p)]
    assert prod(units) % ell == read_unit(zeta, p)
    radicand = prod(pow(unit, pow(1 + p, -shift, p**2), ell)
                    for shift, unit in enumerate(units)) % ell
    base_index = index(read_unit(zeta, p))
    assert index(radicand) % p == base_index % p == 0
    return base_index


def read_orientation(p, ell, xi3, factorials, exponents, even_weights, correction):
    zeta = pow(xi3, p**2, ell)
    lambdas = [0] + [(1 - pow(zeta, t, ell)) % ell for t in range(1, p)]
    assert all(pow(value, (ell - 1) // p, ell) == 1 for value in lambdas[1:])
    table = {pow(xi3, j, ell): j for j in range(p**3)}

    def index(value):
        return table[pow(value, (ell - 1) // p**3, ell)]

    factorial_indices = [index(value) % p**2 for value in factorials]
    ratios = [1, 1] + [
        lambdas[t - 1] * pow(lambdas[t], -1, ell) % ell for t in range(2, p)
    ]
    ratio_indices = [index(value) for value in ratios]
    u3, a2 = {}, {}
    for weight, (d, factor) in exponents.items():
        u3[weight] = sum(d[t] * ratio_indices[t] for t in range(2, p)) % p**3
        a2[weight] = factor * sum(
            d[t] * factorial_indices[t] for t in range(1, p)
        ) % p**2
        assert u3[weight] % p == 0

        unit = 1
        for t in range(1, p):
            unit = unit * pow(factorials[t], factor * d[t] % p**2, ell) % ell
        assert index(unit) % p**2 == a2[weight]
    assert a2[1] % p == 0
    for i in even_weights:
        d = unit_exponents(p, i)
        u3[i] = sum(d[t] * ratio_indices[t] for t in range(2, p)) % p**3
    even_compatibility = all((u3[i] - u3[p - i]) % p**2 == 0 for i in even_weights)
    d3 = check_circular_correction(p, ell, xi3, correction, index)
    epsilon_one = u3[1] + index(pow(zeta, -pow(2, -1, p), ell))
    bernoulli_sum = sum(bernoulli_mod(i, p) * (u3[i] - u3[1]) for i in even_weights)
    assert (epsilon_one - bernoulli_sum - p * d3) % p**3 == 0

    relative_weights = []
    for weight in range(1, p):
        if all(
            (u3[j] - u3[1] - p * weight * (a2[j] - a2[1])) % p**2 == 0
            for j in exponents
        ):
            relative_weights.append(weight)
            for lifted_weight in (weight, weight + p):
                for j in exponents:
                    value = (u3[j] - u3[1] - p * lifted_weight * (a2[j] - a2[1])) % p**3
                    assert value % p**2 == 0
                    order_p = pow(zeta, value // p**2, ell)
                    assert order_p == pow(xi3, value, ell)
    absolute = u3[1] % p**2 == 0
    return absolute, relative_weights, even_compatibility


def check_local_state(p, ell, zeta, weight):
    precision = p * weight + 1
    modulus = ell**precision
    zeta_lift = lift_simple_root(zeta, lambda x: x**p - 1,
                                 lambda x: p * x**(p - 1), ell, precision)
    c = ell**weight
    a = lift_simple_root(-zeta % ell, lambda x: x**p + 1 + c**p,
                         lambda x: p * x**(p - 1), ell, precision)
    assert (a + zeta_lift) % ell**(p * weight) == 0
    assert (a + zeta_lift) % modulus != 0
    for target in (a + c, 1 + c, p * (a + 1)):
        root = nthroot_mod(target % ell, p, ell)
        assert root is not None and root != 0
        lift_simple_root(int(root), lambda x: x**p - target,
                         lambda x: p * x**(p - 1), ell, precision)


def check_conductor(p, ell):
    assert isprime(ell) and ell % p**3 == 1
    assert p in (5, 7)  # The tested odd weights use B_2 and, for p=7, B_4.
    generator = int(primitive_root(ell))
    xi = pow(generator, (ell - 1) // p**3, ell)
    factorials = factorial_blocks(p, ell)
    exponents = gauss_exponents(p, tuple(range(1, p - 1, 2)))
    even_weights = tuple(range(2, p - 2, 2))
    correction = correction_vector(p, even_weights)
    absolute_phases, relative_pairs, joint_pairs = [], [], []
    for phase in range(1, p):
        xi3 = pow(xi, phase, ell)
        absolute, weights, even_compatibility = read_orientation(
            p, ell, xi3, factorials, exponents, even_weights, correction
        )
        if absolute:
            absolute_phases.append(phase)
        relative_pairs.extend((phase, weight) for weight in weights)
        if absolute and even_compatibility:
            joint_pairs.extend((phase, weight) for weight in weights)
        for weight in (1, 2):
            check_local_state(p, ell, pow(xi3, p**2, ell), weight)
    return absolute_phases, relative_pairs, joint_pairs


def main():
    count = sum(check_leading_coefficients(p, ell)
                for p, ell in ((5, 11), (5, 31), (5, 41), (7, 29)))
    print(f"Verified {count} finite leading-coefficient entries.")
    samples = (
        (5, 225751, [1, 2, 3, 4], []),
        (5, 989251, [], [(1, 1), (2, 4), (3, 4), (4, 1)]),
        (7, 4240853, [3, 4], []),
        (7, 4376681, [2, 5], [(1, 3), (6, 3)]),
    )
    for p, ell, expected_absolute, expected_relative in samples:
        absolute, relative, compatible = check_conductor(p, ell)
        assert (absolute, relative) == (expected_absolute, expected_relative)
        assert not compatible
        print(f"p={p}, conductor={ell}: U1 phases={absolute}, relative pairs={relative}, "
              f"joint pairs={compatible}")
    phases = sum(p - 1 for p, *_ in samples)
    print(f"Verified {2 * phases} local states and {phases} circular correction readings.")


if __name__ == "__main__":
    main()

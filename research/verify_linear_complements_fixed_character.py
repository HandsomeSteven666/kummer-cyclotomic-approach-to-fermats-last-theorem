"""Finite checks of the fixed character's log coefficients and local fibres."""

from itertools import product

from flint import fmpq, fmpq_poly, fmpz_mod_poly_ctx

from verify_rational_central_dual_phase import lift_root
from verify_second_case_depth_four_lift import small_prime, unit_root


def inverse(element, modulus):
    gcd, result, _ = element.xgcd(modulus)
    assert gcd == 1
    return result


def residue(element, p):
    value = element(1)
    return int(value.numerator) * pow(int(value.denominator), -1, p) % p


def truncated_log(element, modulus):
    power = fmpq_poly(1)
    result = fmpq_poly(0)
    for n in range(1, 6):
        power = power * element % modulus
        result = (result + fmpq((-1) ** (n + 1), n) * power) % modulus
    return result


def check_projected_logs(p, h, c_unit):
    zeta = fmpq_poly([0, 1])
    modulus = sum((zeta**j for j in range(p)), start=fmpq_poly(0))
    lambda_inverse = inverse(1 - zeta, modulus)
    precision = 3 * h + 2
    coefficient_modulus = p**precision
    teich_exp = p ** (precision - 1)
    rho = 2 * pow(2, teich_exp, coefficient_modulus) - 1
    c = c_unit * p**h
    s = p ** (p * h - 1)
    plus_log = fmpq_poly(0)
    minus_log = fmpq_poly(0)
    for t in range(1, p):
        root = zeta**t
        lambda_t_inverse = inverse(1 - root, modulus)
        one_plus_inverse = inverse(1 + root, modulus)
        e1_weight = fmpq(pow(pow(t, teich_exp, coefficient_modulus), -1, coefficient_modulus),
                         p - 1)
        plus = (c * (1 + root) + s * root) * lambda_t_inverse % modulus
        minus = (c * (1 - root) - s * root) * one_plus_inverse % modulus
        plus_log += e1_weight * truncated_log(plus, modulus)
        minus_log += e1_weight * truncated_log(minus, modulus)

    assert residue(plus_log * lambda_inverse * fmpq(1, p**h) % modulus, p) == (
        c_unit * pow(6, -1, p) % p
    )
    assert residue(minus_log * lambda_inverse * fmpq(1, p**h) % modulus, p) == (
        c_unit * pow(2, -1, p) % p
    )
    depth = 3 * h - (p == 5)
    normalized = (minus_log - rho * plus_log) * lambda_inverse * fmpq(1, p**depth) % modulus
    expected = 8 * c_unit**3 if p == 5 else -2 * pow(15, -1, p) * c_unit**3
    assert residue(normalized, p) == expected % p != 0


def local_plus_example(p):
    for k in range(2, 20000, 2):
        ell = 1 + k * p * p
        if not small_prime(ell):
            continue
        p_symbol = pow(p, (ell - 1) // p, ell)
        if p_symbol == 1:
            continue
        xi = unit_root(ell, p * p, p)
        zeta = pow(xi, p, ell)
        poly = fmpz_mod_poly_ctx(ell)
        z_variable = poly([0, 1])
        fiber = (-zeta - z_variable)**p + (1 - z_variable)**p + z_variable**p
        for factor, power in fiber.factor()[1]:
            if factor.degree() != 1 or power != 1:
                continue
            z = -int(factor[0]) * pow(int(factor[1]), -1, ell) % ell
            t = (1 - zeta - 2 * z) % ell
            if z in (0, 1, -zeta % ell) or t == 0:
                continue
            if pow(p * t, (ell - 1) // p, ell) != 1:
                continue
            modulus = ell * ell
            xi_lift = lift_root(xi, 1, p * p, ell, 2)
            m = (-xi_lift + ell) % modulus
            s = pow(m, p, modulus)
            error = (pow(s - z, p, modulus) + pow(1 - z, p, modulus)
                     + pow(z, p, modulus)) % modulus
            assert error % ell == 0
            derivative = p * (-pow(s - z, p - 1, ell) - pow(1 - z, p - 1, ell)
                              + pow(z, p - 1, ell))
            z = (z - ell * (error // ell) * pow(derivative, -1, ell)) % modulus
            a, b, c = (s - z) % modulus, (1 - z) % modulus, z
            n_initial = next(u for u in range(1, ell) if pow(u, p, ell) == p * t % ell)
            n = lift_root(n_initial, p * (a + b) % modulus, p, ell, 2)
            assert (pow(a, p, modulus) + pow(b, p, modulus) + pow(c, p, modulus)) % modulus == 0
            assert (a + c) % modulus == pow(m, p, modulus)
            assert (b + c) % modulus == 1
            assert pow(n, p, modulus) == p * (a + b) % modulus
            assert (m + xi_lift) % modulus == ell
            p_digit = next(i for i in range(1, p) if pow(zeta, i, ell) == p_symbol)
            return ell, p_digit
    raise AssertionError(f"No local fibre sample for {p=}")


def check_doubled_factors(p, h):
    zeta = fmpq_poly([0, 1])
    modulus = sum((zeta**j for j in range(p)), start=fmpq_poly(0))
    lambda_inverse = inverse(1 - zeta, modulus)
    weight_modulus = p**4
    r = 1 + p**h
    previous = fmpq_poly(0)
    for k in range(5):
        d = 2**k
        projected = fmpq_poly(0)
        for t in range(1, p):
            root = zeta ** (d * t % p)
            term = ((1 - r**d) * root * inverse(1 - root, modulus)) % modulus
            weight = fmpq(pow(pow(t, p**3, weight_modulus), -1, weight_modulus), p - 1)
            projected += weight * truncated_log(term, modulus)
        if k:
            difference = (projected - previous) * lambda_inverse * fmpq(1, p**h) % modulus
            assert residue(difference, p) == -pow(4, k - 1, p) * pow(4, -1, p) % p
        previous = projected


def check_primitive_branch(p, k):
    order = p * p * 2**k
    ell = next(1 + u * order for u in range(1, 10000) if small_prime(1 + u * order))
    xi = unit_root(ell, p * p, p)
    eta = unit_root(ell, 2**k, 2)
    u = xi * eta % ell
    zeta = pow(xi, p, ell)
    exponent = 2 ** (k - 1)
    assert [t for t in range(1, p)
            if (pow(u, p * exponent, ell) + pow(zeta, t * exponent, ell)) % ell == 0] == [1]
    assert [j for j in range(p)
            if (pow(u, exponent, ell) + pow(xi * pow(zeta, j, ell), exponent, ell)) % ell == 0] == [0]


def main():
    checks = 0
    for p, h, c_unit in product((5, 7, 11, 13, 17, 19), (3, 4, 5, 6), (1, 2, 3)):
        check_projected_logs(p, h, c_unit)
        checks += 1
    examples = [local_plus_example(p) for p in (5, 7, 11)]
    doubled_checks = 0
    for p, h in product((5, 7, 11, 13), (3, 4)):
        check_doubled_factors(p, h)
        doubled_checks += 4
    primitive_checks = 0
    for p, k in product((5, 7, 11, 13), range(1, 5)):
        check_primitive_branch(p, k)
        primitive_checks += 1
    print(f"Linear and cubic projected logarithms: {checks} sets; local samples: {examples}; "
          f"doubled logarithms: {doubled_checks}; primitive phases: {primitive_checks}")


if __name__ == "__main__":
    main()

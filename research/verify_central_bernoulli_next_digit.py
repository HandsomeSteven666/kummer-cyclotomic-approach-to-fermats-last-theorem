"""Check the symmetric central root and the third-layer residue readings."""

from itertools import product
from math import prod

from flint import fmpz_mod_poly_ctx, fq_default_ctx

from verify_anchored_rational_norm import log_mod
from verify_second_case_depth_four_lift import principal_pth_root, small_prime, unit_root
from verify_shared_ratio_third_phases import inverse_teichmuller_weights


def circular_value(root, order, weights):
    value = root ** (-pow(2, -1, order))
    for t, coefficient in enumerate(weights[1:], start=2):
        value *= ((1 - root ** (t - 1)) / (1 - root**t)) ** coefficient
    return value


def base_circular_value(zeta, ell, p, weights):
    value = pow(zeta, -pow(2, -1, p), ell)
    for t, coefficient in enumerate(weights[1:], start=2):
        ratio = (1 - pow(zeta, t - 1, ell)) * pow(1 - pow(zeta, t, ell), -1, ell)
        value = value * pow(ratio, coefficient, ell) % ell
    return value


def samples(p, r, count):
    weights = inverse_teichmuller_weights(p, precision=3)
    for k in range(2, 2000, 2):
        if k % p == 0:
            continue
        ell = 1 + k * p**r
        if not small_prime(ell):
            continue
        primary = unit_root(ell, p**r, p)
        xi_two = pow(primary, p ** (r - 2), ell)
        zeta = pow(xi_two, p, ell)
        eps = base_circular_value(zeta, ell, p, weights)
        if pow(eps, (ell - 1) // p, ell) != 1:
            continue
        yield ell, primary, xi_two, zeta, eps, weights
        count -= 1
        if not count:
            return
    raise AssertionError((p, r, count))


def residue_pth_root(value, primary, ell, p, r):
    primary_order = p**r
    other_order = (ell - 1) // primary_order
    primary_exponent = other_order * pow(other_order, -1, primary_order)
    primary_part = pow(value, primary_exponent, ell)
    other_part = value * pow(primary_part, -1, ell) % ell
    index = next(i for i in range(primary_order) if pow(primary, i, ell) == primary_part)
    assert index % p == 0
    root = pow(primary, index // p, ell) * pow(other_part, pow(p, -1, other_order), ell) % ell
    assert pow(root, p, ell) == value % ell
    return root


def symmetric_root(ell, primary, xi_two, zeta, eps, p, r):
    e = p - 1
    v = 2
    m = -xi_two * v % ell
    b = pow(v, p, ell)
    u_one = eps * pow(zeta, pow(2, -1, p), ell) % ell
    t_over_r = residue_pth_root(-pow(b, -e, ell) * u_one % ell, primary, ell, p, r)
    g = (-1) ** (1 + e // 2) * t_over_r * pow(m * v, e // 2, ell) % ell
    assert pow(g, p, ell) == eps
    return g


def check_residue(p, r, sample):
    ell, primary, xi_two, zeta, eps, weights = sample
    order = p**3
    if r == 2:
        polynomial = fmpz_mod_poly_ctx(ell)([-xi_two] + [0] * (p - 1) + [1])
        field = fq_default_ctx(modulus=polynomial)
        xi = field.gen()
        degree = p
    else:
        field = fq_default_ctx(ell, 1)
        xi = field(primary)
        degree = 1
    assert xi**p == field(xi_two)
    g = symmetric_root(ell, primary, xi_two, zeta, eps, p, r)
    actions = [pow(1 + p, i, order) for i in range(p * p)]
    coefficients = [pow(a, -1, order) for a in actions]
    units = [circular_value(xi**a, order, weights) for a in actions]
    shift = actions.index(ell % order)
    semilinear_exponents = [ell * u - coefficients[(i - shift) % len(units)]
                            for i, u in enumerate(coefficients)]
    assert all(exponent % order == 0 for exponent in semilinear_exponents)
    semilinear = prod(unit ** (exponent // order)
                      for unit, exponent in zip(units, semilinear_exponents))
    radicand = prod(unit**exponent for unit, exponent in zip(units, coefficients))
    assert prod(units) == field(eps)
    assert semilinear**(p * p) == 1
    index = next(i for i in range(p * p) if field(xi_two)**i == semilinear)
    upper_frobenius = radicand ** ((ell**degree - 1) // order)
    assert upper_frobenius == xi ** (degree * p * index)
    correction = semilinear / field(pow(g, (ell - 1) // (p * p), ell))
    assert correction ** (p * p) == 1
    assert correction**ell == correction
    if degree == 1:
        upper_correction = prod(unit ** ((u - 1) // p)
                                for unit, u in zip(units, coefficients))
        assert correction == upper_correction ** ((ell - 1) // (p * p))
    else:
        assert xi ** (degree * (p * index + p * p)) == upper_frobenius
        assert xi ** (p * index + p * p) != semilinear
    for phase in range(p):
        changed_root = g * pow(zeta, phase, ell) % ell
        change = field(pow(zeta, phase * ((ell - 1) // (p * p)), ell))
        assert field(pow(changed_root, (ell - 1) // (p * p), ell)) == change * (
            field(pow(g, (ell - 1) // (p * p), ell))
        )
        assert (change == 1) == (r >= 3 or phase == 0)
    return p


def check_arithmetic(p, central_digit, c_unit):
    e = p - 1
    precision = 6
    modulus = p**precision
    a = 1 + p**4 * pow(e, -1, p) * central_digit
    b = -a + p ** (4 * p - 1)
    c = p**4 * c_unit
    m = principal_pth_root(a + c, p, precision)
    v = principal_pth_root(-b - c, p, precision)
    m_log = log_mod(pow(m, e, modulus), p, precision)
    v_log = log_mod(pow(v, e, modulus), p, precision)
    assert m_log % p**4 == p**3 * ((central_digit + e * c_unit) % p)
    assert v_log % p**4 == p**3 * ((central_digit - e * c_unit) % p)
    term = e * ((v_log - m_log) // p**2) * pow(4, -1, p**2)
    assert term % p**2 == p * (-c_unit * pow(2, -1, p) % p)


def main():
    residue_readings = 0
    nonsplit_readings = 0
    phase_shifts = 0
    for p, r in product((5, 7, 11), (2, 3)):
        for sample in samples(p, r, count=3):
            phase_shifts += check_residue(p, r, sample)
            residue_readings += 1
            nonsplit_readings += r == 2
    arithmetic_checks = 0
    for p, central_digit, c_unit in product((5, 7, 11, 13, 17), range(5), (1, 2, 3, 4)):
        check_arithmetic(p, central_digit, c_unit)
        arithmetic_checks += 1
    print(f"Third-layer readings: {residue_readings}; nonsplit: {nonsplit_readings}; "
          f"root phase shifts: {phase_shifts}; depth-four logarithms: {arithmetic_checks}")


if __name__ == "__main__":
    main()

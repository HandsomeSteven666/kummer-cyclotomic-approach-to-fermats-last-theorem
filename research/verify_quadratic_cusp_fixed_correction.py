"""Check quadratic cuspidal leading terms and the finite weighted corrections."""

import json
from fractions import Fraction
from itertools import product
from math import prod
from pathlib import Path

from sympy import isprime, primitive_root

from verify_effective_cross_gauss import residue_index
from verify_linear_cusp_phase_coupling import gauss_at_cusp
from verify_side_angular_ray_and_branch_transfer import lift_simple_root


def square_weights(p):
    modulus = p**3
    half = [pow(t, 2 * p**2, modulus) for t in range(1, (p + 1) // 2)]
    assert sum(half) % modulus == 0 and half[0] == 1
    half[-1] -= sum(half)
    return [0, *half, *reversed(half), 0]


def square_leading_term(p, ell, zeta, weights):
    lam = [0] + [(1 - pow(zeta, t, ell)) % ell for t in range(1, p)]
    coefficients = [0] + [
        p * (t == 1) - 1 - weights[t] + weights[t + 1] for t in range(1, p)
    ]
    assert sum(coefficients) == 0
    assert all((coefficients[t] - 2*t) % p == 0 for t in range(1, p))
    sign = (-1)**(sum(coefficients[(p + 1) // 2:]) % 2)
    real_unit = sign
    for t in range(1, (p + 1) // 2):
        eta = pow(zeta, (1-t) * pow(2, -1, p), ell) * lam[t] * pow(lam[1], -1, ell) % ell
        coefficient = coefficients[t] + coefficients[p-t]
        assert coefficient % p == 0
        real_unit = real_unit * pow(eta, coefficient // p, ell) % ell
    return real_unit * pow(lam[1], -1, ell) % ell


def check_fixed_units():
    total = 0
    for p, depth in product((5, 7, 11, 13, 17, 19, 37), (2, 3)):
        ell = next(1 + u*p**depth for u in range(2, 2_000, 2) if u % p and isprime(1 + u*p**depth))
        base = pow(int(primitive_root(ell)), (ell-1)//p, ell)
        for label in range(1, p):
            zeta = pow(base, label, ell)
            s = square_weights(p)
            lam = [0] + [1 - pow(zeta, t, ell) for t in range(1, p)]
            delta = square_leading_term(p, ell, zeta, s)
            expected = pow(p, -1, ell) * prod(
                pow(lam[t], -s[t], ell) for t in range(1, p)
            ) * prod(pow(lam[t-1], s[t], ell) for t in range(2, p)) % ell
            assert pow(delta, p, ell) == expected
            assert square_leading_term(p, ell, pow(zeta, -1, ell), s) == -zeta * delta % ell
            total += 1
    return total


def read_cusp_polynomial():
    path = Path(__file__).with_name("quadratic_cusp_root_5.json")
    data = json.loads(path.read_text(encoding="utf-8"))
    return [
        (item["u_exponent"], item["v_exponent"], tuple(map(Fraction, item["coefficient"])))
        for item in data["terms"]
    ]


def polynomial_value(terms, u, v, zeta, modulus):
    return sum(
        pow(u, a, modulus) * pow(v, b, modulus) * sum(
            c.numerator * pow(c.denominator, -1, modulus) * pow(zeta, t, modulus)
            for t, c in enumerate(coefficients)
        ) for a, b, coefficients in terms
    ) % modulus


def check_actual_polynomial():
    """Convert the known homogeneous root to symmetric integer weights at p=5."""
    p = 5
    terms = read_cusp_polynomial()
    s = [0, 1, -1, -1, 1, 0]
    total = 0
    for ell, label, w in product((15_901, 38_851, 3_678_751), range(1, p), (1, 2)):
        base = pow(int(primitive_root(ell)), (ell-1)//p, ell)
        zeta = pow(base, label, ell)
        powers = [pow(zeta, t, ell) for t in range(p)]
        d = [(s[t] - (p-t)**2)//p for t in range(1, p)]
        q = [(s[t] - t*t)//p for t in range(1, p)]
        assert polynomial_value(terms, 0, 1, zeta, ell) == 1
        constant = prod(pow(1 - powers[t], -q[t-1], ell) for t in range(1, p)) % ell
        at_high_cusp = constant * prod(
            pow(powers[t] * (powers[t]-1), d[t-1], ell) * pow(-powers[t], q[t-1], ell)
            for t in range(1, p)
        ) % ell
        assert pow(at_high_cusp, p, ell) == 1

        # The polynomial has order (p-1)^2 at the selected cusp, before changing weights.
        cusp_order = (p-1)**2 * w
        precision = cusp_order + 1
        modulus = ell**precision
        zeta_lift = lift_simple_root(zeta, lambda u: u**p - 1, lambda u: p*u**(p-1), ell, precision)
        x = ell**w
        y = lift_simple_root(-zeta % ell, lambda u: u**p + 1 + x**p,
                             lambda u: p*u**(p-1), ell, precision)
        numerator = polynomial_value(terms, -x, -y, zeta_lift, modulus)
        assert numerator % ell**cusp_order == 0
        norm_poly = numerator // ell**cusp_order
        factors = [(y + powers[t]) % ell for t in range(1, p)]
        factors[0] = ((y + zeta_lift) % modulus // ell**(p*w)) % ell
        assert factors[0] != 0
        norm_factor = prod(
            pow(powers[t] * factors[t-1], d[t-1], ell)
            * pow(powers[t] * y, q[t-1], ell) for t in range(1, p)
        )
        actual = norm_poly * constant * norm_factor * pow(at_high_cusp, -1, ell) % ell
        assert actual == square_leading_term(p, ell, zeta, s)

        omega_t = [0] + [pow(t, p**2, p**3) for t in range(1, p)]
        linear_q = [0] + [(t-omega_t[t])//p for t in range(1, p)]
        linear_q[-1] += (p-1)//2 - sum(linear_q)
        omega = gauss_at_cusp(p, ell, zeta, 0) * pow(
            zeta, -(p-1)//2 - sum(t*linear_q[t] for t in range(1, p)), ell
        ) * prod(pow(1 - powers[t-1], -linear_q[t], ell) for t in range(2, p)) % ell
        for central, other_root in product((0, 1), (2, 3, 7)):
            m = 11
            other_norm = zeta * pow(other_root, p-1, ell)
            quadratic_norm = -actual * m * pow(other_root, -p, ell)
            linear_norm = p**central * omega * pow(m, 1-p, ell)
            assert linear_norm * pow(quadratic_norm, p-1, ell) * pow(other_norm, p, ell) % ell == (
                p**central * omega * pow(actual, p-1, ell) % ell
            )
        total += 1
    return total


def check_weighted_readings():
    total = 0
    p = 5
    for ell, phase, u, w0 in product((15_901, 38_851, 3_678_751), (1, 3), range(p), (1, 2, 5, 25)):
        gen = int(primitive_root(ell))
        xi2 = pow(gen, (ell-1)//p**2 * phase, ell)
        zeta = pow(xi2, p, ell)

        def ordinary(value):
            return residue_index(ell, p, zeta, value)

        t2, t3, effective_norm = (pow(gen, r, ell) for r in (7, u+1, u+2))
        angular_2 = t2 * effective_norm * pow(7, p, ell) % ell
        angular_3 = t3 * effective_norm * pow(3, p, ell) % ell
        fixed_unit = pow(t2 * pow(t3, -1, ell), p, ell)
        digit = residue_index(ell, p**2, xi2, fixed_unit)
        assert digit % p == 0
        assert w0 * (ordinary(angular_2) + (p-1)*ordinary(angular_3)) % p == w0 * (digit//p) % p
        correction = pow(gen, p*3, ell)
        gauge = pow(gen, u, ell)
        shifted_ref = pow(xi2, 1+p*2, ell)
        gauged = correction * pow(gauge, (p-1)*u, ell) % ell
        for reference in (xi2, shifted_ref):
            index_diff = residue_index(ell, p**2, reference, gauged) - residue_index(
                ell, p**2, reference, gauge
            ) * (p-1)*u
            assert index_diff % p**2 == residue_index(ell, p**2, reference, correction)
        total += 1
    return total


if __name__ == "__main__":
    print(f"Checked {check_fixed_units()} fixed leading units on shallow and deep primes.")
    print(f"Checked {check_actual_polynomial()} exact polynomial leading terms and 144 combined phases.")
    print(f"Checked {check_weighted_readings()} finite weighted readings and shared-unit phase changes.")

"""Exact checks on the integral local polynomials and the opposite-end criterion."""

from math import comb

from flint import fmpz, fmpz_poly, nmod_poly
from sympy import Rational, bernoulli, primerange


def epsilon_3(value):
    return (0, 1, -1)[value % 3]


def verify_local_polynomials():
    x = fmpz_poly([0, 1])
    phi = x*x + x + 1
    local = euler = x
    for n in range(1, 53):
        # H_n(Y)=(Y d/dY)^(n-1) (Y/(1-Y))=euler(Y)/(1-Y)^n.
        if n % 2 == 0:
            coeffs = [0] * (2*n + 1)
            for i, ai in enumerate(euler):
                for j in range(n + 1):
                    coeffs[i+j] += int(ai)*comb(n,j)*(-1)**j*epsilon_3(i+2*j)
            assert fmpz_poly(coeffs) == local
        local = x*(phi*local.derivative() - n*phi.derivative()*local)
        euler = x*((1-x)*euler.derivative() + n*euler)


def opposite_polynomial(p, m, inverses):
    """Cross multiply the two order-m finite polylogarithms and remove rho-rho^2."""
    coeffs = [0] * (p+1)
    for k in range(1, p):
        value = pow(inverses[k], m, p)
        coeffs[k] += epsilon_3(k)*value
        coeffs[k+1] -= epsilon_3(k+2*p)*value
    return nmod_poly(coeffs, p)


def verify_opposite_character_orders():
    exceptions = set()
    for m in range(3, 54, 2):
        value = bernoulli(m, Rational(2, 3))/m
        numerator = abs(int(value.p))
        product = 1
        for q, e in fmpz(numerator).factor():
            assert q.is_prime()
            product *= int(q)**e
            exceptions.add(int(q))
        assert product == numerator
    assert len(exceptions) == 54
    assert max(exceptions) == 3369865772726176603506574274451733385689247
    assert all(pow(2, q-1, q*q) != 1 for q in exceptions)


def verify_local_opposite_identity():
    for p in primerange(7, 60):
        x = nmod_poly([0, 1], p)
        phi = x*x+x+1
        local = x
        inverses = [0] + [pow(u, -1, p) for u in range(1, p)]
        for n in range(1, p-2):
            m = p-n
            if m in (3, 5):
                poly = opposite_polynomial(p, m, inverses)
                for z in range(1, p):
                    y = inverses[z]
                    if phi(y):
                        assert (poly(z)*phi(y)**n + local(y)*phi(z)) == 0
            local = x*(phi*local.derivative() - n*phi.derivative()*local)


def orbit_ratios(z, p):
    return {z, -pow(1+z, -1, p) % p, -(1+z)*pow(z, -1, p) % p}


def check_opposite_end(limit):
    after_three = []
    after_five = []
    count = 0
    for p in primerange(7, limit+1):
        count += 1
        inverses = [0, 1]
        for k in range(2, p):
            inverses.append(-(p//k)*inverses[p % k] % p)
        cubic = opposite_polynomial(p, 3, inverses)
        x = nmod_poly([0, 1], p)
        linear_part = cubic.gcd(x.pow_mod(p, cubic) - x)
        roots = {int(z) for z, _ in linear_part.roots()}
        roots.difference_update({0, p-1})
        roots = {z for z in roots if (z*z+z+1) % p and orbit_ratios(z,p) <= roots}
        if not roots:
            continue
        orbits = sorted({tuple(sorted(orbit_ratios(z,p))) for z in roots})
        after_three.extend((p, orbit) for orbit in orbits)
        quintic = opposite_polynomial(p, 5, inverses)
        after_five.extend((p, orbit) for orbit in orbits if all(quintic(z)==0 for z in orbit))
    print(f"p=7..{limit}: {count} primes. Cubic survivors: {after_three}. "
          f"Joint cubic/quintic survivors: {after_five}.")
    return after_three, after_five


def verify_two_digit_sum():
    p = 205129
    modulus = p*p
    value = sum(pow(u, -2*p, modulus) for u in range(1, p//3+1)) % modulus
    assert value == 364*p


def verify_shifted_unit_coefficients():
    for p in (59, 61, 67, 101):
        for m in range(3, 54, 2):
            for d in range(1, p-1, 2):
                value = sum(pow(h+1, m-1, p)*pow(h, d, p) for h in range(1, p))
                assert (value + comb(m-1, p-1-d)) % p == 0
                if d == p+1-m:
                    assert value % p == -(m-1) % p
    p, ell, rho, zeta = 59, 709, 227, 551
    assert (rho*rho+rho+1) % ell == 0 and zeta != 1 and pow(zeta, p, ell) == 1
    values = []
    for m in (3, 5, 7, 9):
        unit = 1
        for a in range(1, p):
            shift = pow(zeta, a-1, ell)
            factor = (1+rho*shift)*pow(1+rho*rho*shift, -1, ell) % ell
            unit = unit*pow(factor, pow(a,m-1,p), ell) % ell
        values.append(pow(unit, (ell-1)//p, ell))
    assert values == [170, 44, 464, 144]


if __name__ == "__main__":
    verify_local_polynomials()
    verify_opposite_character_orders()
    verify_local_opposite_identity()
    verify_two_digit_sum()
    verify_shifted_unit_coefficients()
    assert check_opposite_end(5000) == ([(79, (1, 39, 77))], [])

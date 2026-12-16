"""Finite checks for the exact Barlow root normalizations and fixed norm towers."""

from itertools import product
from math import comb, prod

from flint import fmpz_mod_poly_ctx
from sympy import isprime, nthroot_mod, primitive_root

from verify_effective_cross_gauss import residue_index
from verify_quadratic_cusp_fixed_correction import square_leading_term, square_weights
from verify_side_angular_ray_and_branch_transfer import lift_simple_root


def local_prime(p, depth):
    for multiplier in range(2, 20_000, 2):
        ell = 1 + multiplier * p**depth
        if multiplier % p == 0 or not isprime(ell) or pow(p, (ell-1)//p, ell) != 1:
            continue
        gen = int(primitive_root(ell))
        xi = pow(gen, (ell-1)//p**depth, ell)
        for label in range(1, p):
            root = pow(xi, label, ell)
            zeta = pow(root, p**(depth-1), ell)
            if pow(1-zeta, (ell-1)//p, ell) == 1:
                return ell, root
    raise AssertionError((p, depth))


def check_barlow_roots():
    count = 0
    for p, depth in product((5, 7, 11), (2, 3)):
        ell, top = local_prime(p, depth)
        xi2 = pow(top, p**(depth-2), ell)
        zeta = pow(xi2, p, ell)
        lam = (1-zeta) % ell
        pi = lam * (1-pow(zeta, -1, ell)) % ell
        delta = square_leading_term(p, ell, zeta, square_weights(p))
        y_minus = p*p * pow(pi, -1, ell) % ell
        y_plus = p*p*pi % ell
        x_lambda = int(nthroot_mod(lam, p, ell))
        x_pzeta = int(nthroot_mod(p*zeta % ell, p, ell))
        x_plambda = int(nthroot_mod(p*lam % ell, p, ell))

        def ordinary(value):
            return residue_index(ell, p, zeta, value)

        def second(value):
            return residue_index(ell, p**2, xi2, value)

        for phase, m_f, z_a, z_b in product(range(p), (2, 3, 7), (11, 13), (17, 19)):
            # Side cusp, with the two p-th roots serving as the actual Barlow ratios.
            x = pow(zeta, phase, ell) * x_lambda % ell
            y = pow(zeta, -2*phase, ell) * x_pzeta % ell
            m_d, n = x*m_f % ell, -y*m_f % ell
            c = pow(m_f, p, ell)
            r = -c * pow(n, -1, ell) % ell
            f_over_p = -delta*m_d*pow(c, -1, ell) % ell
            assert -n*pow(m_d, -1, ell) % ell == -delta*pow(r*f_over_p, -1, ell) % ell
            rho = -pow(n*pow(m_d, -1, ell), 2, ell) * pow(xi2, -1, ell) % ell
            assert pow(rho, p, ell) == y_minus
            af_over_e = f_over_p * pow(z_a, -p, ell) % ell
            e_c = r * pow(z_b, -p, ell) % ell
            effective = pow(delta*pow(af_over_e*e_c, -1, ell), 2, ell)
            assert (
                second(rho) - second(effective) + second(xi2)
                + 2*p*ordinary(z_a*z_b % ell)
            ) % p**2 == 0

            # Central cusp, where the actual cyclotomic branch can differ from the reference.
            m = -xi2*pow(zeta, phase, ell)*m_f % ell
            n = x_plambda * pow(zeta, 2*phase, ell) * m_f % ell
            b = pow(m_f, p, ell)
            p_a = -b*pow(m, -1, ell) % ell
            p_b = zeta*pow(m_f, p-1, ell) % ell
            f_over_r = -delta*n*pow(b, -1, ell) % ell
            assert f_over_r*p_a*pow(delta, -1, ell) % ell == n*pow(m, -1, ell) % ell
            rho = n*n*pow(m*m_f, -1, ell) % ell
            assert pow(rho, p, ell) == y_plus
            s_over_z = (2+phase) % ell
            af_over_e = f_over_r*pow(s_over_z, -p, ell) % ell
            e_a = p_a*pow(z_a, -p, ell) % ell
            e_b = p_b*pow(z_b, -p, ell) % ell
            effective = -af_over_e**2*e_a*e_b*pow(zeta*delta**2, -1, ell) % ell
            correction = ordinary(s_over_z**2*z_a*z_b % ell)
            assert (second(rho)-second(effective)-p*correction) % p**2 == 0
            if depth == 3:
                assert residue_index(ell, p**3, top, y_plus)//p == second(rho)
            else:
                alternate = rho * zeta % ell
                assert (second(alternate)-second(rho)) % p**2 == p*((ell-1)//p**2 % p)
            count += 2
    return count


def level_values(p, ell, xi, layer):
    delta = tuple(pow(t, p**(layer-1), p**layer) for t in range(1, p))
    pi = (1-xi)*(1-pow(xi, -1, ell)) % ell
    prime_numerator = prod(1-pow(xi, t, ell) for t in delta) % ell
    u = pow(pi, p-1, ell)*pow(prime_numerator, -2, ell) % ell
    return prime_numerator, pi, u


def layer_two_corrections(p, ell, xi):
    values = [1, 1, 1]
    for t in range(p):
        shift = pow(xi, pow(1+p, t, p*p), ell)
        for index, entry in enumerate(level_values(p, ell, shift, 2)):
            values[index] = values[index] * pow(entry, -t, ell) % ell
    return values


def layer_three_radicals(p, ell, xi):
    values = [1, 1, 1, 1]
    for t in range(p*p):
        action = pow(1+p, t, p**3)
        shift = pow(xi, action, ell)
        entries = level_values(p, ell, shift, 3)
        moved = pow(shift, p-1, ell)
        moved_pi = (1-moved)*(1-pow(moved, -1, ell)) % ell
        entries += (moved_pi * pow(entries[1], -1, ell) % ell,)
        for index, entry in enumerate(entries):
            values[index] = values[index] * pow(entry, pow(action, -1, p**3), ell) % ell
    return values


def check_fixed_tower_examples():
    p, e = 5, 4
    values_seen = set()
    for ell, index in ((827_501, 3), (10_697_501, 0)):
        assert isprime(ell) and (ell-1) % p**4 == 0
        ref3 = pow(2, (ell-1)//p**3, ell)
        digits = []
        for label in range(1, p):
            xi3 = pow(ref3, label, ell)
            xi2 = pow(xi3, p, ell)
            zeta = pow(xi2, p, ell)
            assert zeta != 1 and pow(zeta, p, ell) == 1
            nominal_p, pi, u = level_values(p, ell, zeta, 1)
            assert nominal_p == p
            assert all(pow(base, (ell-1)//p**2, ell)==1 for base in (p, pi, u))
            qp, qpi, qu = layer_two_corrections(p, ell, xi2)
            qp_next, _, _ = layer_two_corrections(p, ell, pow(xi2, 1+p, ell))
            p2, _, _ = level_values(p, ell, xi2, 2)
            assert qp_next == qp*p*pow(p2, -p, ell) % ell
            u_digit = residue_index(ell, p, zeta, qu)
            p_digit = residue_index(ell, p, zeta, qp)
            assert u_digit == 0 and p_digit == index*pow(label, -1, p) % p
            assert residue_index(ell, p, zeta, qpi)*e % p == 2*p_digit % p
            for sign in (1, -1):
                y = p*p*pow(pi, sign, ell) % ell
                qy = qp*qp*pow(qpi, sign, ell) % ell
                f2 = residue_index(ell, p**2, xi2, y*pow(qy, p, ell) % ell)
                assert f2 == p*((0 if sign == 1 else 4*p_digit) % p)
            a_p, a_pi, a_u, a_t = layer_three_radicals(p, ell, xi3)
            f_p, f_pi, f_u, f_t = [residue_index(ell, p**3, xi3, a) for a in (a_p,a_pi,a_u,a_t)]
            assert (e*f_pi-2*f_p-f_u) % p**3 == 0
            assert (f_t+p*f_pi) % p**3 == 0
            assert f_t % p**2 == 0
            assert f_t//p**2 == -2*p_digit*pow(e, -1, p) % p
            digits.append(p_digit)
        values_seen.add(index == 0)
        print(f"p={p}, ell={ell}, Q_P digits in four labels={digits}.")
    assert values_seen == {False, True}


def check_reconstruction():
    count = 0
    for p in (5, 7, 11, 37):
        e = p-1
        half = pow(2, -1, p)
        for la, lb, lc, ta, tb, fixed_c in product(range(3), repeat=6):
            tc = (half*(la+ta+lb+tb)-lc) % p
            g = half*(lb+tb-la-ta) % p
            effective = (13+la+lb+lc) % p**2
            observed_2 = (effective+p*(2*fixed_c+e*half*(tb-ta))) % p**2
            assert (observed_2-effective) % p == 0
            obtained_g = ((observed_2-effective)//p-2*fixed_c+e*half*(lb-la))*pow(e,-1,p) % p
            assert obtained_g == g
            obtained_a = (ta+tb-(2*obtained_g-lb+la))*half % p
            obtained_b = (ta+tb+(2*obtained_g-lb+la))*half % p
            obtained_c = (half*(la+obtained_a+lb+obtained_b)-lc) % p
            assert (obtained_a, obtained_b, obtained_c) == (ta, tb, tc)
            count += 1
    return count


def check_linear_cofactors():
    count = 0
    for p, depth, multiply in product((5, 7, 11), (2, 3), (1, 2)):
        ell, top = local_prime(p, depth)
        residue_zeta = pow(top, p**(depth-1), ell)
        for w in (1, p, 2*p):
            precision = p*w + 1
            modulus = ell**precision
            zeta = lift_simple_root(residue_zeta, lambda u: u**p-1,
                                    lambda u: p*u**(p-1), ell, precision)
            f = multiply * ell**w
            d = lift_simple_root(-residue_zeta % ell, lambda u: u**p+1+f**p,
                                 lambda u: p*u**(p-1), ell, precision)
            lam = (1-zeta) % modulus
            factor = (d+zeta+lam*f) % modulus
            assert factor % ell**w == 0 and factor % ell**(w+1) != 0
            norm = (p*(d+f) + p*zeta*pow(lam, -1, modulus)*(d+1)) % modulus
            assert norm * lam % modulus == p * factor % modulus
            count += 1
    return count


def check_linear_local_coefficients():
    count = 0
    for p in (5, 7, 11, 13, 17):
        ring = fmpz_mod_poly_ctx(p**2)
        lam = ring([0, 1])
        relation = ring([(-1)**i * comb(p, i+1) for i in range(p)])
        for d, u in product(range(1, p), (1, 2, p-1)):
            coefficient = u * pow(d, -1, p) % p
            difference = (p*u*lam + coefficient*d*(1-lam)*lam**p) % relation
            for i, entry in enumerate(difference.coeffs()):
                a = int(entry)
                if a:
                    depth = i+(p-1)*(1 if a % p == 0 else 0)
                    assert depth >= p+1
            count += 1
    return count


if __name__ == "__main__":
    print(f"Checked {check_barlow_roots()} central and side-root cases.")
    check_fixed_tower_examples()
    print(f"Checked {check_reconstruction()} weighted logarithm reconstructions.")
    print(f"Checked {check_linear_cofactors()} norm valuations and "
          f"{check_linear_local_coefficients()} local leading coefficients.")

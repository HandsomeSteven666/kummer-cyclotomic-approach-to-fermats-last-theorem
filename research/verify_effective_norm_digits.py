"""Check the finite-field readings and depth-four effective norm equations."""

from itertools import product
from math import prod

from sympy import isprime, nthroot_mod, primerange, primitive_root

from verify_anchored_rational_norm import log_mod
from verify_effective_cross_gauss import residue_index
from verify_effective_side_gauss_transfer import p_ray_value


def root_digit(p, ell, zeta, radicand):
    assert (ell - 1) % p**3 == 0
    assert pow(radicand, (ell - 1) // p**2, ell) == 1
    residue = pow(radicand, (ell - 1) // p**3, ell)
    return next(i for i in range(p) if pow(zeta, i, ell) == residue)


def check_finite_roots():
    deep_count = shallow_count = 0
    for p in (5, 7, 11, 13, 17):
        shallow = next(k * p**2 + 1 for k in range(2, 1_000, 2)
                       if k % p and isprime(k * p**2 + 1))
        deep = next(k * p**3 + 1 for k in range(2, 1_000, 2) if isprime(k * p**3 + 1))
        for ell in (shallow, deep):
            generator = int(primitive_root(ell))
            xi2 = pow(generator, (ell - 1) // p**2, ell)
            zeta = pow(xi2, p, ell)
            for digit in range(p):
                root = pow(generator, digit, ell)
                radicand = pow(root, p**2, ell)
                roots = [root * pow(xi2, j, ell) % ell for j in range(p)]
                assert all(pow(x, p**2, ell) == radicand for x in roots)
                readings = {residue_index(ell, p, zeta, x) for x in roots}
                if ell == deep:
                    assert readings == {root_digit(p, ell, zeta, radicand)} == {digit}
                    deep_count += 1
                else:
                    assert readings == set(range(p))
                    shallow_count += 1
    return deep_count, shallow_count


def check_local_ratios():
    p, e = 5, 4
    count = 0
    for ell in (3_678_751, 50_796_751, 5_277_751):
        assert isprime(ell) and (ell - 1) % p**3 == 0
        g = int(primitive_root(ell))
        base = pow(g, (ell - 1) // p**3, ell)
        for phase, seed in product(range(1, p), range(1, p)):
            xi2 = pow(base, p * phase, ell)
            zeta = pow(xi2, p, ell)
            root = pow(g, seed, ell)
            t = pow(g, seed + 1, ell)
            root_p2 = pow(root, p**2, ell)
            # Central residue state with (-m/v)^p = zeta.
            v = t
            m = -xi2 * v % ell
            a, b = pow(m, p, ell), pow(v, p, ell)
            wa = -b * pow(m, -1, ell) % ell
            wb = -a * pow(v, -1, ell) % ell
            z_a, z_b = root * t % ell, t
            ea = wa * pow(z_a, -p, ell) % ell
            eb = wb * pow(z_b, -p, ell) % ell
            uc = pow(zeta, -1, ell) * pow(eb, p, ell) * pow(ea, -p, ell) % ell
            assert uc == root_p2
            # Normalize the central endpoint with synthetic unit parts.
            a_over_e = pow(g, 2 * seed + 1, ell)
            s_over_z = pow(g, 3 * seed, ell)
            u1 = -pow(v, p * e, ell) * pow(a_over_e, p, ell) * pow(s_over_z, p**2, ell) % ell
            h = -u1 * pow(eb, e * p, ell) * pow(a_over_e, -p, ell) % ell
            target = s_over_z * pow(m, e, ell) * pow(z_b, -e, ell) % ell
            assert h == pow(target, p**2, ell)
            assert root_digit(p, ell, zeta, h) == residue_index(ell, p, zeta, target)
            a_j = pow(g, 2 * seed + 2, ell)
            s_j = pow(g, 3 * seed + 2, ell)
            u_j = -pow(v, p * e, ell) * pow(a_j, p, ell) * pow(s_j, p**2, ell) % ell
            v_star = u_j * pow(u1, -1, ell) * pow(a_over_e, p, ell) * pow(a_j, -p, ell) % ell
            assert v_star == pow(s_j * pow(s_over_z, -1, ell), p**2, ell)
            # Side residue state with (-n/M_F)^p = p*zeta.
            x = int(nthroot_mod(p * zeta % ell, p, ell))
            assert pow(x, p, ell) == p * zeta % ell
            c = pow(t, p, ell)
            d = -zeta * c % ell
            n = -x * t % ell
            r = -c * pow(n, -1, ell) % ell
            w_f = -d * pow(t, -1, ell) % ell
            e_c_over_e_f = r * pow(w_f, -1, ell) * pow(root, p, ell) % ell
            ud = p * zeta * pow(e_c_over_e_f, p, ell) % ell
            assert ud == root_p2
            count += 1
    return count


def check_shallow_phases():
    p, e = 5, 4
    ell = next(q for q in primerange(101, 20_000) if (q - 1) % 25 == 0
               and (q - 1) % 125 != 0 and pow(p, (q - 1) // p, q) == 1)
    g = int(primitive_root(ell))
    xi2 = pow(g, (ell - 1) // 25, ell)
    k = (ell - 1) // 25
    zeta = pow(xi2, p, ell)
    x0 = int(nthroot_mod(p * zeta % ell, p, ell))
    total = 0
    for digit in range(p):
        root = pow(g, digit, ell)
        # Hold the effective ratios fixed as the degree-p branch changes.
        eb_over_ea = pow(xi2, p + 1, ell) * pow(root, p, ell) % ell
        ec_over_ef = pow(zeta * x0, -1, ell) * pow(root, p, ell) % ell
        for shift in range(p):
            actual_xi2 = pow(xi2, 1 + p * shift, ell)
            central = pow(actual_xi2, -(p + 1), ell) * eb_over_ea % ell
            side = zeta * x0 * pow(zeta, shift, ell) * ec_over_ef % ell
            assert pow(central, p, ell) == pow(side, p, ell) == pow(root, p**2, ell)
            assert residue_index(ell, p**2, xi2, central) == p * ((digit - k * shift) % p)
            assert residue_index(ell, p**2, xi2, side) == p * ((digit + k * shift) % p)
            for kappa in (-e // 2, e // 2):
                gauss_unit = pow(xi2, kappa, ell) * pow(root, -p, ell) % ell
                ref = residue_index(ell, p**2, xi2, gauss_unit)
                actual = residue_index(ell, p**2, actual_xi2, gauss_unit)
                assert (actual - ref) % p**2 == p * (-k * kappa * shift % p)
            total += 1
    return ell, total


def check_p_correction(shallow):
    p, order = 5, 25
    teichmuller = [pow(t, p, order) for t in range(1, p)]
    total = 0
    for ell in (shallow, 3_678_751, 5_277_751, 50_796_751):
        xi2 = pow(int(primitive_root(ell)), (ell - 1) // order, ell)
        zeta = pow(xi2, p, ell)
        x = int(nthroot_mod(p * zeta % ell, p, ell))
        p_index = residue_index(ell, order, xi2, p)
        assert p_index % p == 0
        assert residue_index(ell, p, zeta, zeta * x % ell) == (
            p_index // p + (ell - 1) // order
        ) % p
        readings = set()
        for s in range(p):
            root = pow(xi2, 1 + p * s, ell)
            q_p = 1
            for shift in range(p):
                action = pow(1 + p, shift, order)
                unit = prod((1 - pow(root, t * action, ell)) % ell for t in teichmuller) % ell
                q_p = q_p * pow(unit, -shift, ell) % ell
            correction = residue_index(ell, p, zeta, q_p)
            ray_value = p_ray_value(p, ell, root)
            assert ray_value % p == 0
            assert (ray_value // p - p_index // p - correction) % p == 0
            readings.add(correction)
            total += 1
        assert len(readings) == 1
    return total


def check_recovery():
    count = 0
    for p in (5, 7, 11, 13):
        e = p - 1
        half = pow(2, -1, p)
        for l_a, l_b, t_a, t_b in product(range(4), repeat=4):
            r_a = log_mod((1 + p**3 * l_a) * (1 + p**2 * t_a)**p, p, 4) // p**3
            r_b = log_mod((1 + p**3 * l_b) * (1 + p**2 * t_b)**p, p, 4) // p**3
            c_a, c_b = e * t_b % p, e * t_a % p
            c_c = -half * (c_a + c_b) % p
            inverses = ((-2 * c_c - c_b, c_b), (c_a, -2 * c_c - c_a), (c_a, c_b))
            for a_digit, b_digit in inverses:
                t_sum = (a_digit + b_digit) * pow(e, -1, p)
                g = half * (l_b - l_a + (a_digit - b_digit) * pow(e, -1, p)) % p
                l_c = (l_a + l_b) % p
                t_c = (half * (l_a + l_b + t_sum) - l_c) % p
                r_c = log_mod((1 + p**3 * l_c) * (1 + p**2 * t_c)**p, p, 4) // p**3
                assert (a_digit - c_a) % p == (b_digit - c_b) % p == 0
                assert (2 * g - r_b + r_a) % p == 0
                assert (2 * r_c - r_a - r_b) % p == 0
                count += 1
    return count


def check_support_example():
    p = 5
    primes = (3_678_751, 50_796_751, 5_277_751)
    weights = (1, 3, 2)
    assert all(isprime(ell) and ell % 125 == 1 for ell in primes)
    ea, eb, ec = (ell**w for ell, w in zip(primes, weights))
    ratios = ((p * ec**p, eb**p), (p * ec**p, ea**p), (eb**p, ea**p))
    l_a, l_b, l_c = ((part - 1) // 125 % p for part in (ea, eb, ec))
    for phases, expected, expected_g in (
        ((1, 1, 1), (4, 2, 0), 0),
        ((1, 1, 4), (4, 2, 2), 0),
        ((2, 1, 2), (2, 2, 3), 1),
    ):
        digits = []
        for ell, w, phase, ratio, sign in zip(primes, weights, phases, ratios, (1, 1, -1)):
            zeta0 = pow(int(primitive_root(ell)), (ell - 1) // p, ell)
            zeta = pow(zeta0, phase, ell)
            rational = ratio[0] * pow(ratio[1], -1, ell) % ell
            value = rational * pow(zeta, sign, ell) % ell
            digit = root_digit(p, ell, zeta, value)
            assert digit == (sign * (ell - 1) // p**3
                             + root_digit(p, ell, zeta0, rational) * pow(phase, -1, p)) % p
            digits.append(w * digit % p)
        assert tuple(digits) == expected
        c_a, c_b, c_c = digits
        cycle = (c_a + c_b + 2 * c_c) % p
        g = (l_b - l_a - (c_a - c_b)) * pow(2, -1, p) % p
        assert g == expected_g
        print(f"Support phases={phases}, C={expected}, cycle={cycle}, g={g}.")
        if cycle == 0 and g:
            t_a, t_b = (-c_b) % p, (-c_a) % p
            t_c = ((l_a + t_a + l_b + t_b) * pow(2, -1, p) - l_c) % p
            assert (t_a, t_b, t_c) == (3, 3, 0)


def main():
    deep, shallow = check_finite_roots()
    print(f"Checked {deep} deep root readings and {shallow} shallow ambiguities.")
    print(f"Checked {check_local_ratios()} local effective-ratio and endpoint identities.")
    ell, count = check_shallow_phases()
    print(f"Checked {count} phase shifts at the shallow prime {ell}.")
    print(f"Checked {check_p_correction(ell)} fixed-p correction readings.")
    print(f"Checked {check_recovery()} two-row reconstructions.")
    check_support_example()


if __name__ == "__main__":
    main()

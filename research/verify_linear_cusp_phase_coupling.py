"""Check the linear cuspidal root, its normalization, and the joint Gauss row."""

from itertools import product
from math import prod

from sympy import isprime, nthroot_mod, primitive_root

from verify_effective_cross_gauss import jacobi_counts, jacobi_normalized, residue_index
from verify_side_angular_ray_and_branch_transfer import lift_simple_root


def cusp_polynomial(p, modulus, zeta, x, y, z):
    e = p - 1
    zetas = [pow(zeta, t, modulus) for t in range(p)]
    return sum(
        (-1)**k * pow(zeta, -k * (k + 1) // 2, modulus) * pow(-x, k, modulus)
        * prod((-y - zetas[t] * z) % modulus for t in range(1, e - k + 1))
        for k in range(p)
    ) % modulus


def cyclotomic_half_product(p, ell, zeta):
    d = (p - 1) // 2
    return (-1)**(d * p - d * (d + 1) // 2) * prod(1 - pow(zeta, t, ell) for t in range(1, d + 1)) % ell


def gauss_at_cusp(p, ell, zeta, exponent):
    return sum(pow(zeta, exponent * t - t * (t + 1) // 2, ell) for t in range(p)) % ell


def check_off_phases():
    total = 0
    for p in (5, 7, 11, 13, 17):
        ell = next(1 + k * p**2 for k in range(2, 1_000, 2) if isprime(1 + k * p**2))
        base = pow(int(primitive_root(ell)), (ell - 1) // p, ell)
        d = (p - 1) // 2
        for phase in range(1, p):
            zeta = pow(base, phase, ell)
            s0 = gauss_at_cusp(p, ell, zeta, 0)
            assert s0 * gauss_at_cusp(p, ell, pow(zeta, -1, ell), 0) % ell == p
            l_value = cyclotomic_half_product(p, ell, zeta)
            eta = (-1)**d * l_value * s0 * pow(p, -1, ell) % ell
            assert pow(eta, p, ell) == 1
            for r in range(p):
                x = -pow(zeta, r, ell) % ell
                s_r = cusp_polynomial(p, ell, zeta, x, 1, 0)
                assert s_r == gauss_at_cusp(p, ell, zeta, r)
                value = eta * p * pow(x, d, ell) * pow(l_value * s_r, -1, ell) % ell
                assert value == pow(zeta, -r * r * pow(2, -1, p), ell)
                total += 1
    return total


def check_diagonal_cusp():
    p, e, d = 5, 4, 2
    omega = [0] + [pow(t, p**2, p**3) for t in range(1, p)]
    q = [0] + [(t - omega[t]) // p for t in range(1, p)]
    assert q[1] == 0
    q[-1] += d - sum(q)
    total = 0
    for ell in (13_451, 15_901, 38_851, 3_678_751):
        base = pow(int(primitive_root(ell)), (ell - 1) // p, ell)
        for phase, w in product(range(1, p), (1, 2)):
            zeta = pow(base, phase, ell)
            precision = p * w + 1
            modulus = ell**precision
            zeta_lift = lift_simple_root(zeta, lambda u: u**p - 1, lambda u: p*u**(p-1), ell, precision)
            x = ell**w
            y = lift_simple_root(-zeta % ell, lambda u: u**p + 1 + x**p,
                                 lambda u: p*u**(p-1), ell, precision)
            assert (y + zeta_lift) % ell**(p*w) == 0
            assert (y + zeta_lift) % modulus != 0
            b_norm = cusp_polynomial(p, modulus, zeta_lift, x, y, 1)
            assert b_norm % x**e == 0 and b_norm // x**e % ell == 1

            actual_u = prod(
                pow((x + pow(zeta, t, ell)) % ell, q[t], ell)
                for t in range(1, p)
            ) * prod(
                pow((y + pow(zeta, t, ell)) % ell, q[t], ell)
                for t in range(2, p)
            ) % ell
            s0 = gauss_at_cusp(p, ell, zeta, 0)
            l_value = cyclotomic_half_product(p, ell, zeta)
            eta = (-1)**d * l_value * s0 * pow(p, -1, ell) % ell
            omega_prime = s0 * pow(zeta, -d - sum(t*q[t] for t in range(1, p)), ell) * prod(
                pow((1 - pow(zeta, t-1, ell)) % ell, -q[t], ell) for t in range(2, p)
            ) % ell
            c_xz = -pow(y, p, ell) * pow(x + 1, -1, ell) % ell
            for delta in (0, 1):
                m = int(nthroot_mod(pow(p, delta, ell) * (y + 1) % ell, p, ell))
                # The exact norm root is -x/M locally. After division by
                # that root, the canceled factor in B is M^e P^p.
                from_start = eta * c_xz * p**(delta+1) * pow(
                    l_value * (b_norm // x**e) * actual_u * pow(m, e, ell), -1, ell
                ) % ell
                assert from_start == p**delta * omega_prime * pow(m, -e, ell) % ell
                total += 1
    return total


def check_joint_row():
    p, j = 5, 3
    targets = (15_901, 38_851)
    for source, expected in ((1_080_251, (0, 1)), (47_251, (0, 0))):
        assert isprime(source) and (source-1) % p**3 == 0
        counts = jacobi_counts(p, source)
        for ell, digit in zip(targets, expected):
            ref = pow(int(primitive_root(ell)), (ell-1)//p**2, ell)
            for s_source, s_target in product(range(1, p), repeat=2):
                xi2 = pow(ref, s_target, ell)
                zeta = pow(xi2, p, ell)
                value = jacobi_normalized(p, source, ell, zeta, s_source, j, counts)
                index = residue_index(ell, p**2, xi2, value)
                assert index % p == 0
                assert index // p == digit * pow(s_source, -j, p) * pow(s_target, j-1, p) % p
    k_values = [(ell-1)//p**2 % p for ell in targets]
    assert k_values == [1, 4] and sum(k_values) % p == 0
    print(f"Shallow target {targets}: incompatible rows (0, unit) and (0, 0) in all labels.")


def check_side_tower_depth():
    total = 0
    for p, h in product((5, 7, 11, 13), (4, 5, 7)):
        modulus = p**(2*h + 1)
        j = p - 2
        omega = [pow(k, p**(2*h), modulus) for k in range(1, 6)]
        for a, s_unit, c_unit in product((1, 2, 3), (1, 2), (1, 3)):
            b = -a + p**(p*h - 1)*s_unit
            c = p**h*c_unit
            args = [c * pow(d, -1, modulus) % modulus for d in (a, b)]
            log_values = [
                sum((-1)**(k+1) * pow(omega[k-1], j, modulus) * pow(arg, k, modulus)
                    * pow(k, -1, modulus) for k in range(1, 6) if k % p) % modulus
                for arg in args
            ]
            assert all(v % p**h == 0 and v % p**(h+1) != 0 for v in log_values)
            expected = -pow(omega[1], j, modulus) * args[0]**2
            assert (sum(log_values) - expected) % modulus == 0
            assert sum(log_values) % modulus % (p**(2*h)) == 0
            assert sum(log_values) % modulus != 0
            total += 1
    return total


def main():
    print(f"Checked {check_off_phases()} off-support cusp phases.")
    print(f"Checked {check_diagonal_cusp()} normalized local integer-root factors.")
    print(f"Checked {check_side_tower_depth()} joint tower depths.")
    check_joint_row()


if __name__ == "__main__":
    main()

"""Check the Gauss transpose and rank tests at shallow effective primes."""

from itertools import product
from math import comb, prod

from sympy import isprime, nthroot_mod, primitive_root

from verify_effective_cross_gauss import (
    jacobi_counts,
    jacobi_normalized,
    own_odd_digit,
    residue_index,
)
from verify_single_effective_gauss_compatibility import unit_exponents


def prime_root(p, ell, level):
    assert (ell - 1) % p**level == 0
    return pow(int(primitive_root(ell)), (ell - 1) // p**level, ell)


def ordinary_matrix(primes, phases, weight, counts):
    p = 5
    roots = [pow(prime_root(p, ell, 1), s, ell) for ell, s in zip(primes, phases)]
    rows = []
    for source_index, source in enumerate(primes):
        row = []
        for target_index, target in enumerate(primes):
            zeta = roots[target_index]
            if weight == 1:
                value = 0 if source == target else residue_index(source, p, roots[source_index], target)
            elif source == target:
                value = own_odd_digit(p, target, zeta, weight)
            else:
                unit = jacobi_normalized(p, source, target, zeta, phases[source_index], weight, counts[source])
                value = residue_index(target, p, zeta, unit)
            row.append(value)
        rows.append(row)
    return rows


def local_weight_two_coefficient(generator):
    """Leading coefficient of the weight-two projection in the lambda-adic log."""
    p = 5
    a, b = generator
    ratio = b * pow(a + b, -1, p) % p
    half = pow(2, -1, p)
    return sum(pow(t, -2, p) * (ratio * comb(t, 2) - ratio**2 * t**2 * half)
               for t in range(1, p)) % p


def direct_projection(p, ell, zeta, generator, weight, diagonal):
    a, b = generator
    h = (pow(zeta, p, ell**2) - 1) // ell
    lift = (zeta - ell * h * pow(p * zeta**(p - 1), -1, ell)) % ell**2
    assert pow(lift, p, ell**2) == 1
    value = 1
    for t in range(1, p):
        part = (a + b * pow(lift, t, ell**2)) % ell**2
        if diagonal and t == 1:
            assert part % ell == 0 and part // ell != 0
            part //= ell
        assert part % ell != 0
        value = value * pow(part % ell, pow(t, -weight, p), ell) % ell
    return value


def check_even_principal_generators():
    p = 5
    primes = (11, 31, 61)
    generators = ((2, 1), (2, -1), (3, 1))
    roots = [-a * pow(b, -1, ell) % ell for ell, (a, b) in zip(primes, generators)]
    phases = [
        next(k for k in range(1, p) if pow(prime_root(p, ell, 1), k, ell) == root)
        for ell, root in zip(primes, roots)
    ]
    odd = ordinary_matrix(primes, phases, 3, {ell: jacobi_counts(p, ell) for ell in primes})
    circle_coefficient = local_weight_two_coefficient((1, 1))
    assert circle_coefficient != 0
    total = 0
    for source, (ell, generator) in enumerate(zip(primes, generators)):
        a, b = generator
        assert sum((-b)**t * a**(p - 1 - t) for t in range(p)) == ell
        power = -local_weight_two_coefficient(generator) * pow(circle_coefficient, -1, p) % p
        for target, (nu, zeta) in enumerate(zip(primes, roots)):
            even = direct_projection(p, nu, zeta, generator, 2, source == target)
            unit = direct_projection(p, nu, zeta, (1, 1), 2, False)
            even = even * pow(unit, power, nu) % nu
            assert residue_index(nu, p, zeta, even) == odd[target][source]
            direct_odd = direct_projection(p, nu, zeta, generator, 3, source == target)
            assert residue_index(nu, p, zeta, direct_odd) == odd[source][target]
            total += 1
    return total


def central_diagonal(p, ell, phase):
    xi2 = pow(prime_root(p, ell, 2), phase, ell)
    zeta = pow(xi2, p, ell)
    lambdas = [0] + [(1 - pow(zeta, t, ell)) % ell for t in range(1, p)]
    assert all(pow(x, (ell - 1) // p, ell) == 1 for x in lambdas[1:])
    indexes = [0] + [residue_index(ell, p**2, xi2, x) for x in lambdas[1:]]
    digits = {}
    for k in (1, 2, 3):
        d = unit_exponents(p, k)
        numerator = sum(d[t] * (indexes[t - 1] - indexes[t]) for t in range(2, p))
        assert numerator % p == 0
        digits[k] = numerator // p % p
    return digits


def check_central_pair():
    p = 5
    primes = (13_451, 38_851)
    assert all(isprime(ell) and ell % 25 == 1 and ell % 125 != 1 for ell in primes)
    k1, k2 = ((ell - 1) // 25 % p for ell in primes)
    counts = {ell: jacobi_counts(p, ell) for ell in primes}
    diagonals = {(ell, s): central_diagonal(p, ell, s) for ell in primes for s in range(1, p)}
    odd_only, both = [], []
    for phases in product(range(1, p), repeat=2):
        targets = [diagonals[ell, s] for ell, s in zip(primes, phases)]
        g1 = ordinary_matrix(primes, phases, 1, counts)
        g3 = ordinary_matrix(primes, phases, 3, counts)
        for w1 in range(1, p):
            weights = (w1, -w1 * k1 * pow(k2, -1, p) % p)
            if any((b[3] - b[1] - sum(w * (g3[m][n] - g1[m][n]) for m, w in enumerate(weights))) % p
                   for n, b in enumerate(targets)):
                continue
            odd_only.append((*phases, *weights))
            if all((b[2] - b[3] - sum(w * (g3[n][m] - g3[m][n]) for m, w in enumerate(weights))) % p == 0
                   for n, b in enumerate(targets)):
                both.append((*phases, *weights))
    assert odd_only == [(1, 4, 2, 1), (2, 3, 3, 4), (3, 2, 3, 4), (4, 1, 2, 1)]
    assert not both
    print(f"Central primes {primes}: {len(odd_only)} odd-compatible tuples, {len(both)} after transposition.")


def check_side_label_ratio():
    p, j = 5, 3
    primes = (13_451, 19_801, 15_901)
    assert all(isprime(ell) and ell % 25 == 1 and ell % 125 != 1 for ell in primes)
    counts = {ell: jacobi_counts(p, ell) for ell in primes}
    g = ordinary_matrix(primes, (1, 1, 1), j, counts)
    forward, reverse = (g[0][2], g[1][2]), (g[2][0], g[2][1])
    assert forward == (1, 2) and reverse == (1, 4)
    k1, k2 = ((ell - 1) // 25 % p for ell in primes[:2])
    ratio = -k1 * pow(k2, -1, p) % p
    assert ratio == 1
    a = -forward[0] * pow(ratio * forward[1], -1, p) % p
    b = -reverse[0] * pow(ratio * reverse[1], -1, p) % p
    assert (a, b) == (2, 1)
    assert any(pow(s, -j, p) == a for s in range(1, p))
    assert any(pow(s, j - 1, p) == b for s in range(1, p))
    assert pow(a, j - 1, p) * pow(b, j, p) % p != 1
    for phases in product(range(1, p), repeat=3):
        actual = ordinary_matrix(primes, phases, j, counts)
        for row in range(3):
            for col in range(3):
                assert actual[row][col] == (g[row][col] * pow(phases[row], -j, p)
                                            * pow(phases[col], j - 1, p)) % p
    print(f"Side primes {primes[:2]} with target {primes[2]}: A={a}, B={b}, incompatible.")


def check_side_diagonal():
    p, e = 5, 4
    total = 0
    for ell in (13_451, 19_801, 3_678_751):
        generator = int(primitive_root(ell))
        zeta0 = pow(generator, (ell - 1) // p, ell)
        for phase, weight in product(range(1, p), (1, 2, 3)):
            zeta = pow(zeta0, phase, ell)
            lambdas = [0] + [(1 - pow(zeta, t, ell)) % ell for t in range(1, p)]
            d = unit_exponents(p, weight)
            d[-1] -= sum(d)
            m_other = pow(generator, phase + weight, ell)
            c = pow(m_other, p, ell)
            side = -zeta * c % ell
            w_other = -side * pow(m_other, -1, ell) % ell
            local_product = prod(pow((side + pow(zeta, t, ell) * c) % ell, d[t] - 1, ell)
                                 for t in range(2, p)) % ell
            u = lambdas[1] * pow(p, -1, ell) * prod(
                pow(lambdas[t - 1], d[t], ell) for t in range(2, p)
            ) % ell
            assert local_product == -u * pow(c, -e, ell) % ell
            t_over_w = int(nthroot_mod(local_product, p, ell))
            s_over_z = pow(generator, phase + 2 * weight, ell)
            z_other = pow(generator, 2 * phase + weight, ell)
            a_over_e = t_over_w * pow(s_over_z, -p, ell) % ell
            e_other = w_other * pow(z_other, -p, ell) % ell
            augmented = -u * pow(a_over_e * e_other, -p, ell) % ell
            assert augmented == pow(s_over_z * z_other, p**2, ell)
            total += 1
    return total


def check_upper_phase():
    p, source = 5, 1_080_251
    targets = (15_901, 38_851)
    counts = jacobi_counts(p, source)
    digits = []
    for ell in targets:
        xi2 = prime_root(p, ell, 2)
        zeta = pow(xi2, p, ell)
        unit = jacobi_normalized(p, source, ell, zeta, 1, 3, counts)
        symbol = residue_index(ell, p**2, xi2, unit)
        assert symbol % p == 0
        digits.append(symbol // p)
    k1, k2 = ((ell - 1) // p**2 % p for ell in targets)
    assert (k1, k2) == (1, 4) and digits == [0, 1]
    assert all((rho1 - rho2) % p == 1 for rho1, rho2 in product(range(p), repeat=2)
               if (k1 * rho1 + k2 * rho2) % p == sum(digits))
    print(f"Odd-root phase difference at {targets}: {sum(digits)} mod {p}.")


def main():
    print(f"Checked {check_even_principal_generators()} independent even/odd generator evaluations.")
    print(f"Checked {check_side_diagonal()} local side normalizations.")
    check_central_pair()
    check_side_label_ratio()
    check_upper_phase()


if __name__ == "__main__":
    main()

"""Check the residue lift, the finite extension criterion, and real unit log vectors."""

from itertools import product
from math import prod

from flint import fmpz_mod_poly_ctx, fq_default_ctx
from sympy import isprime, n_order

from verify_anchored_rational_norm import residue_prime, residue_root, valuation


def check_inert_residues(p, f):
    ell = residue_prime(p, 2, f)
    q = ell**f
    residue_size = q**p
    field = fq_default_ctx(ell, f * p)
    xi_three = residue_root(field, residue_size, p**3, p)
    xi_two = xi_three**p
    zeta = xi_two**p
    norm_exponent = (residue_size - 1) // (q - 1)
    symbol_exponent = (residue_size - 1) // (p**3)
    k = (q - 1) // (p * p)
    assert norm_exponent % (p**3) == p
    assert xi_three**norm_exponent == xi_two

    checks = 0
    for cusp_sign in (-1, 1):
        kappa = cusp_sign * ((p - 1) // 2)
        gamma_power = q ** pow(kappa * k, -1, p)
        assert gamma_power % (p**3) == (1 + p * p * pow(kappa, -1, p)) % (p**3)
        for exponent, phase in product((0, 1, p - 1), (0, 1, p - 1)):
            z = xi_three ** (p * exponent + p * p * phase)
            assert z**norm_exponent == zeta**exponent
            assert (z**norm_exponent) ** ((q - 1) // (p * p)) == (
                z**symbol_exponent
            ) ** p
            moment = prod(z ** (i * gamma_power**i) for i in range(p))
            expected = p * p * ((p - 1) // 2) * exponent * k
            assert moment**symbol_exponent == xi_three**expected
            checks += 1
        for beta in (xi_two, zeta, (field.gen() + 1) ** norm_exponent):
            assert beta**q == beta
            assert beta**symbol_exponent == beta ** ((q - 1) // (p * p))
    return checks


def check_extension_criterion(p):
    count = 0
    for length in range(1, 6):
        for quotient_length in range(length + 1):
            for old, adjustment in product((0, 1, p, p + 1, p * p - 1), range(p)):
                if p**length * old % (p * p):
                    continue
                inertia = (p**quotient_length * old + p * p * adjustment) % (p**3)
                if p ** (length - quotient_length) * inertia % (p**3):
                    continue
                exists = any(
                    p**length * value % (p**3) == 0
                    and (p**quotient_length * value - inertia) % (p**3) == 0
                    for value in (old + p * p * digit for digit in range(p))
                )
                obstruction = (inertia - p**quotient_length * old) % (p**3)
                assert exists == (quotient_length == 0 or obstruction == 0)
                count += 1
    return count


def difference(vector, p):
    return tuple((vector[(i + 1) % len(vector)] - value) % p
                 for i, value in enumerate(vector))


def calculate_period_logs(p, ell):
    assert isprime(ell)
    assert valuation(ell - 1, p) >= 3 and pow(p, (ell - 1) // p, ell) == 1
    f = int(n_order(p, ell))
    field_size = p**f
    field = fq_default_ctx(p, f)
    ring = fmpz_mod_poly_ctx(p * p)
    modulus = ring([int(coefficient) for coefficient in field.modulus().coeffs()])
    for offset in range(p):
        residue = (field.gen() + offset) ** ((field_size - 1) // ell)
        if residue != 0 and residue != 1:
            break
    else:
        raise AssertionError((p, ell, f))

    lifted = ring([int(coefficient) for coefficient in residue.to_list()])
    zeta = lifted.pow_mod(field_size, modulus)
    assert zeta != 1 and zeta.pow_mod(ell, modulus) == 1
    subgroup_order = (ell - 1) // p
    for candidate in range(2, ell):
        quotient_generator = pow(candidate, subgroup_order, ell)
        if quotient_generator != 1:
            break
    cosets = {pow(quotient_generator, i, ell): i for i in range(p)}

    periods = [ring([1]) for _ in range(p)]
    zeta_power = zeta
    for exponent in range(1, ell):
        index = cosets[pow(exponent, subgroup_order, ell)]
        periods[index] = periods[index] * (1 - zeta_power) % modulus
        zeta_power = zeta_power * zeta % modulus
    assert zeta_power == 1
    assert all(period.degree() == 0 for period in periods)
    values = tuple(int(period[0]) for period in periods)
    assert prod(values) % (p * p) == ell % (p * p)

    logs = tuple((pow(value, p - 1, p * p) - 1) // p for value in values)
    assert sum(logs) % p == 0
    unit_logs = difference(logs, p)
    rank = 0
    while any(unit_logs):
        unit_logs = difference(unit_logs, p)
        rank += 1
        assert rank < p
    canonical = min(logs[i:] + logs[:i] for i in range(p))
    return canonical, rank


def main():
    residue_checks = sum(check_inert_residues(p, f)
                         for p, f in product((5, 7, 11, 13), (1, 2)))
    group_checks = sum(check_extension_criterion(p) for p in (5, 7, 11, 13))
    print(f"{residue_checks} inert residue and norm-unit checks, "
          f"{group_checks} finite extension checks passed")
    expected = {
        251: ((0, 0, 2, 0, 3), 3),
        21001: ((0, 2, 3, 3, 2), 2),
        28001: ((0, 3, 3, 1, 3), 3),
    }
    for ell, target in expected.items():
        result = calculate_period_logs(5, ell)
        assert result == target, (ell, result)
        print(f"p=5 conductor={ell} period logs={result[0]} unit log rank={result[1]}")

    ell = 28001
    fifth_powers = (pow(value, (ell - 1) // 5, ell) for value in range(2, ell))
    zeta = next(value for value in fifth_powers if value != 1)
    assert zeta != 1 and pow(zeta, 5, ell) == 1
    assert all(pow(1 - pow(zeta, i, ell), (ell - 1) // 5, ell) == 1
               for i in range(1, 5))


if __name__ == "__main__":
    main()

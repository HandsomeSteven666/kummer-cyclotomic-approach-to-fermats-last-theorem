"""Check Jacobi evaluation and two-weight cross-prime residue examples."""

from math import comb, prod

from flint import fq_default_ctx
from sympy import isprime, n_order, primitive_root

from verify_effective_side_gauss_transfer import p_ray_value
from verify_maximal_central_power_exclusion import bernoulli_mod
from verify_second_case_cofactor_spectra import rank_mod
from verify_single_effective_gauss_compatibility import (
    check_conductor,
    factorial_blocks,
    gauss_exponents,
    unit_exponents,
)


def labels(p, conductor):
    generator = int(primitive_root(conductor))
    index = 1
    result = bytearray(conductor) if p <= 256 else [0] * conductor
    for count in range(conductor - 1):
        result[index] = count % p
        index = index * generator % conductor
    return result


def jacobi_counts(p, conductor):
    characters = labels(p, conductor)
    result = [[0] * p for _ in range(p - 2)]
    for s, counts in enumerate(result, 1):
        for x in range(2, conductor):
            counts[(characters[x] + s * characters[conductor + 1 - x]) % p] += 1
        assert sum(counts) == conductor - 2
    return result


def jacobi_normalized(p, conductor, ell, root, source_phase, j, counts):
    """Return the normalized odd factor modulo p^2-th powers in F_ell."""
    order = p**2
    weights = unit_exponents(p, j)
    denominator = sum(t * weights[t] for t in range(1, p)) % p**3
    assert denominator % p == 0 and denominator % order != 0
    factor = pow(denominator // p, -1, order)
    exponents = [(1 - factor * sum(weights[s + 1 :])) % order for s in range(1, p - 1)]
    prime_to_p = pow(p - 1, -1, order)
    result = 1
    for t in range(1, p):
        powers = [pow(root, -t * k * pow(source_phase, -1, p), ell) for k in range(p)]
        jacobi_values = [sum(n * power for n, power in zip(histogram, powers)) % ell
                         for histogram in counts]
        assert all(jacobi_values)
        preimage = conductor * prod(pow(value, exponent, ell)
                                    for value, exponent in zip(jacobi_values, exponents)) % ell
        result = result * pow(preimage, weights[t] * prime_to_p % order, ell) % ell
    return result


def residue_index(ell, order, root, value):
    residue = pow(value, (ell - 1) // order, ell)
    return next(i for i in range(order) if pow(root, i, ell) == residue)


def direct_gauss(p, conductor, ell, xi3, source_phase, j):
    """Evaluate the original Gauss expression at a small split test prime."""
    degree = int(n_order(ell, conductor))
    field = fq_default_ctx(ell, degree)
    for shift in range(200):
        additive = (field.gen() + shift) ** ((ell**degree - 1) // conductor)
        if additive and additive != 1:
            break
    else:
        raise AssertionError((ell, conductor))
    assert additive**conductor == 1
    zeta = pow(xi3, p**2, ell)
    characters = labels(p, conductor)
    weights = unit_exponents(p, j)
    normalizer = sum(t * weights[t] for t in range(1, p)) % p**3
    valuation = 1 if j != 1 else 0
    assert normalizer % p**valuation == 0
    order = p**(2 + valuation)
    result = 1
    for t in range(1, p):
        gauss = sum((additive**x * pow(zeta, -t * characters[x] * pow(source_phase, -1, p), ell)
                     for x in range(1, conductor)), field.zero())
        radicand = gauss**p
        assert radicand and radicand**ell == radicand
        result = result * pow(int(radicand.to_list()[0]), weights[t] % order, ell) % ell
    index = residue_index(ell, order, pow(xi3, p**(3 - (2 + valuation)), ell), result)
    assert index % p**valuation == 0
    return (index // p**valuation * pow(normalizer // p**valuation, -1, p**2)) % p**2


def even_unit_ray_value(p, ell, xi2, i):
    order = p**2
    weights = unit_exponents(p, i)
    teichmuller = [pow(t, p, order) for t in range(1, p)]
    radicand = 1
    for shift in range(p):
        action = pow(1 + p, shift, order)
        vertical_unit = prod(pow((1 - pow(xi2, action * d, ell)) % ell, weights[t] % order, ell)
                             for t, d in enumerate(teichmuller, 1)) % ell
        radicand = radicand * pow(vertical_unit, pow(action, -1, order), ell) % ell
    return residue_index(ell, order, xi2, radicand)


def own_odd_digit(p, ell, zeta, j):
    weights, scale = gauss_exponents(p, (j,))[j]
    factorials = factorial_blocks(p, ell)
    return scale * sum(weights[t] * residue_index(ell, p, zeta, factorials[t])
                       for t in range(1, p)) % p


def check_jacobi_digits():
    total = 0
    for p, conductor, ell, js in ((5, 11, 251, (3,)), (5, 31, 751, (3,)),
                                  (7, 29, 1373, (3, 5))):
        assert isprime(ell) and (ell - 1) % p**3 == 0
        counts = jacobi_counts(p, conductor)
        xi3 = pow(int(primitive_root(ell)), (ell - 1) // p**3, ell)
        for phase in range(1, p):
            for j in js:
                direct = direct_gauss(p, conductor, ell, xi3, phase, j)
                value = jacobi_normalized(p, conductor, ell, pow(xi3, p**2, ell), phase, j, counts)
                assert residue_index(ell, p**2, pow(xi3, p, ell), value) == direct
                total += 1
    return total


def check_shallow_jacobi_digits():
    p, conductor = 5, 11
    base_root = pow(int(primitive_root(conductor)), 2, conductor)
    phase = next(s for s in range(1, p) if pow(base_root, s, conductor) == conductor - 2)
    assert sum((-2)**t for t in range(p)) == conductor
    counts = jacobi_counts(p, conductor)
    weights = unit_exponents(p, 3)
    total = 0
    for ell in (101, 151, 401):
        assert isprime(ell) and (ell - 1) % 25 == 0 and (ell - 1) % 125 != 0
        xi2 = pow(int(primitive_root(ell)), (ell - 1) // 25, ell)
        for shift in range(1, p):
            zeta = pow(xi2, p * shift, ell)
            from_divisor = prod(pow((2 + pow(zeta, t, ell)) % ell, weights[t] % 25, ell)
                                for t in range(1, p)) % ell
            from_sums = jacobi_normalized(p, conductor, ell, zeta, phase, 3, counts)
            assert pow(from_divisor, (ell - 1) // 25, ell) == pow(from_sums, (ell - 1) // 25, ell)
            total += 1
    return total


def check_central_rows():
    total = 0
    for p in (5, 7, 11, 37, 59, 67, 101, 157):
        evens = tuple(range(2, p - 2, 2))
        irregular = {i for i in evens if not bernoulli_mod(i, p)}
        assert not any(p - 1 - i in irregular for i in irregular)
        regular = set(evens) - irregular
        exponents = sorted(regular | {p - i for i in regular})
        rows = []
        for s in exponents:
            actual = [
                sum(pow(t, -s, p) * ((t - 1)**k - t**k) for t in range(2, p)) % p
                for k in evens
            ]
            expected = [(1 - (-1)**s * comb(k, s) * (k > s)) % p for k in evens]
            assert actual == expected
            rows.append(actual)
            total += len(evens)
        assert rank_mod(rows, p) == len(evens)
    return total


def check_conductor_pair():
    p, central, side = 5, 3_678_751, 48_613_751
    assert isprime(central) and isprime(side)
    _, _, allowed = check_conductor(p, central)
    assert len(allowed) == 16
    for ell, ray_digit in ((central, 10), (side, 0)):
        assert ell % 125 == 1
        xi2 = pow(int(primitive_root(ell)), (ell - 1) // 25, ell)
        zeta = pow(xi2, p, ell)
        assert all(pow((1 - pow(zeta, t, ell)) % ell, (ell - 1) // 25, ell) == 1
                   for t in range(1, p))
        assert pow(p, (ell - 1) // 25, ell) == 1
        assert own_odd_digit(p, ell, zeta, 3) == 0
        assert p_ray_value(p, ell, xi2) == 0
        assert even_unit_ray_value(p, ell, xi2, 2) == ray_digit
    assert pow(side, (central - 1) // p, central) == pow(central, (side - 1) // p, side) == 1
    counts = jacobi_counts(p, central)
    xi2_side = pow(int(primitive_root(side)), (side - 1) // 25, side)
    zeta_side = pow(xi2_side, p, side)
    digits = tuple(
        residue_index(side, 25, xi2_side, jacobi_normalized(p, central, side, zeta_side, phase, 3, counts))
        for phase in range(1, p)
    )
    assert digits == (15, 5, 20, 10)
    print(f"p={p}, central={central}, side={side}: cross digits={digits}; F_2={10, 0}.")


def main():
    comparisons = check_jacobi_digits()
    shallow = check_shallow_jacobi_digits()
    print(f"Checked {comparisons} Gauss comparisons and {shallow} shallow principal-ideal comparisons.")
    print(f"Checked {check_central_rows()} entries in central circular-unit rows.")
    check_conductor_pair()


if __name__ == "__main__":
    main()

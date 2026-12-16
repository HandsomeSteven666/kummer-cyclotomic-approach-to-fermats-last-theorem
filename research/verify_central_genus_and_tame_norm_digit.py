"""Recheck the third digit, the norm moment, and the central residue matrix."""

from itertools import product
from math import comb, prod

from flint import fq_default_ctx, nmod_mat
from sympy import isprime

from verify_anchored_rational_norm import (
    log_mod,
    residue_prime,
    residue_root,
    valuation,
)


def check_local_digits(p, r, f):
    ell = residue_prime(p, r, f)
    q = ell**f
    degree = p if r == 2 else 1
    residue_size = q**degree
    field = fq_default_ctx(ell, f * degree)
    order = p**3
    xi_three = residue_root(field, residue_size, order, p)
    xi_two = xi_three**p
    zeta = xi_three ** (p * p)
    exponent_three = (residue_size - 1) // order
    exponent_two = (q - 1) // (p * p)
    count = 0
    if r == 2:
        norm_exponent = (residue_size - 1) // (q - 1)
        assert xi_two**norm_exponent == zeta
        assert xi_two**exponent_three == xi_three ** ((q - 1) // p)

    for beta_power, tau, phase in product((0, 1, p * p - 1), (0, 1, p - 1), (0, 1, p - 1)):
        if r == 2:
            beta = xi_two**beta_power
            alpha = xi_three ** (p * (beta_power + tau) + p * p * phase)
            assert alpha**norm_exponent == beta**p * zeta**tau
            assert beta**exponent_three == xi_three ** (p * beta_power * exponent_two)
            assert (alpha**exponent_three)**p == (beta**p * zeta**tau)**exponent_two
            expected = p * beta_power * exponent_two + tau * ((q - 1) // p)
            expected += p * p * phase * exponent_two
            assert alpha**exponent_three == xi_three**expected
        else:
            beta = xi_three**beta_power
            branch_values = [xi_three**phase] * (p - 1)
            last_power = p * beta_power + p * p * tau - (p - 1) * phase
            branch_values.append(xi_three**last_power)
            assert prod(branch_values) == beta**p * zeta**tau
            expected = p * beta_power * exponent_three + tau * ((q - 1) // p)
            assert prod(value**exponent_three for value in branch_values) == xi_three**expected
        count += 1
    return count


def check_weighted_digits(p):
    e = p - 1
    data = [(r, f, residue_prime(p, r, f)) for r, f in ((2, 1), (2, 2), (3, 1))]
    k_one, k_two, _ = [(ell**f - 1) // (p * p) for _, f, ell in data]
    modulus = p**4
    checks = 0
    for first, extra, third in product((1, p, p - 1), (-1, 0, 1), (-1, 1, p)):
        second = -2 * first * k_one * pow(k_two, -1, p)
        weights = (first, second + p * extra, third)
        rational = prod(pow(ell, w, modulus) for (_, _, ell), w in zip(data, weights)) % modulus
        logarithm = log_mod(pow(rational, e, modulus), p, 4)
        assert logarithm % p**3 == 0
        for tau, phase_one, phase_two in product((0, 1, p - 1), (0, 1, p - 1), (0, 1, p - 1)):
            phase_digits = (phase_one, phase_two, 0)
            norm_part = sum(
                (e // f) * w * (ell**f - 1) for (_, f, ell), w in zip(data, weights)
            )
            residue_part = sum(
                (e // f) * phase * w
                for (_, f, _), phase, w in zip(data, phase_digits, weights)
            )
            direct = (tau * (norm_part // p) + p * p * residue_part) % p**3
            assert direct == p * p * ((tau * (logarithm // p**3) + residue_part) % p)
            checks += 1
    return checks


def check_group_ring_and_moment(p):
    blocks = 0
    for n in range(1, 2 * p + 1):
        torsion_length = min(n, p - 1)
        coefficients = [
            sum(j * comb(j, i) for j in range(i, p)) % p
            for i in range(torsion_length)
        ]
        assert coefficients == [(-1 if i == p - 2 else 0) % p for i in range(torsion_length)]
        assert any(coefficients) == (n >= p - 1)
        blocks += 1

    moments = 0
    for degree, origin in product(range(1, p), range(p)):
        ideal = [(i + 1)**degree for i in range(p)]
        delta = [ideal[i - 1] - ideal[i] for i in range(p)]
        assert sum(delta) == 0
        assert sum(i * delta[(i + origin) % p] for i in range(p)) % p == sum(ideal) % p
        moments += 1
    return blocks, moments


def residue_index(value, p, ell):
    exponent = (ell - 1) // p
    powers = (pow(candidate, exponent, ell) for candidate in range(2, ell))
    zeta = next(root for root in powers if root != 1)
    residue = pow(value, exponent, ell)
    return next(i for i in range(p) if pow(zeta, i, ell) == residue)


def central_matrix(p, primes, weights):
    length = len(primes)
    matrix = [[0] * length for _ in range(length)]
    for i, source in enumerate(primes):
        assert isprime(source) and valuation(source - 1, p) >= 3
        assert pow(p, (source - 1) // p, source) == 1
        for j, target in enumerate(primes):
            if i != j:
                matrix[i][j] = residue_index(source, p, target)
        matrix[i][i] = -sum(a * b for a, b in zip(matrix[i], weights)) * pow(weights[i], -1, p) % p
        assert sum(a * b for a, b in zip(matrix[i], weights)) % p == 0
    return matrix


def main():
    primes = (5, 7, 11, 13)
    local = sum(check_local_digits(p, r, f) for p, r, f in product(primes, (2, 3, 4), (1, 2)))
    weighted = sum(check_weighted_digits(p) for p in primes)
    block_moment_counts = [check_group_ring_and_moment(p) for p in primes]
    blocks = sum(count[0] for count in block_moment_counts)
    moments = sum(count[1] for count in block_moment_counts)
    print(f"{local} local digit readings, {weighted} weighted sums, "
          f"{blocks} class block counts and {moments} norm moments passed")

    for central_primes, expected_rank in (((251, 61001), 0), ((251, 28001), 1)):
        matrix = central_matrix(5, central_primes, (1, 2))
        rank = nmod_mat(matrix, 5).rank()
        assert rank == expected_rank
        print(f"p=5 conductor primes {central_primes}: matrix {matrix}, rank {rank}")


if __name__ == "__main__":
    main()

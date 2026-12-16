"""Finite checks of the cusp residues and the depth-three row criterion."""

from itertools import combinations
import json
from math import comb, isqrt, prod
from pathlib import Path


def projection(p, weight):
    coefficients = [0] * p
    for j in range(1, (p + 1) // 2):
        lifted = pow(j, -p * weight, p * p)
        coefficients[j] = lifted
        coefficients[p - j] = lifted if weight % 2 == 0 else -lifted
    if weight % 2 == 0:
        adjustment = sum(coefficients) // 2
        coefficients[2] -= adjustment
        coefficients[p - 2] -= adjustment
    return coefficients


def ratio_exponents(exponents):
    result = [0] * len(exponents)
    for j in range(2, len(exponents)):
        result[j - 1] += exponents[j]
        result[j] -= exponents[j]
    return result


def quotient_row(l, k, p):
    return sum(comb(l, exponent) for exponent in (k, p - k) if l > exponent)


def moment(exponents, l, p):
    return sum(coefficient * pow(j, l, p) for j, coefficient in enumerate(exponents)) % p


def split_prime(p):
    ell = 1 + p * p
    while ell % 2 == 0 or any(ell % d == 0 for d in range(3, isqrt(ell) + 1, 2)):
        ell += p * p
    return ell


def multiply_powers(values, exponents, ell, start=1):
    return prod(pow(values[j], exponents[j], ell) for j in range(start, len(values))) % ell


def evaluate_cusp(p, ell, zeta, coefficients):
    e = p - 1
    powers = [pow(zeta, j, ell) for j in range(p)]
    lambdas = [(1 - value) % ell for value in powers]
    units = {i: multiply_powers(lambdas, d, ell) for i, d in coefficients.items()}
    assert prod(lambdas[1:]) % ell == p
    assert units[1] in (powers[e // 2], -powers[e // 2] % ell)
    assert units[3] in (1, ell - 1)
    moments = 0
    cusp_checks = 0

    quadratic_weights = coefficients[p - 3]
    q_quad = [u - v for u, v in zip(coefficients[3], quadratic_weights)]
    q_quad_value = multiply_powers(lambdas, ratio_exponents(q_quad), ell)
    assert q_quad_value == multiply_powers(
        [(1 - pow(zeta, -j, ell)) % ell for j in range(p)],
        ratio_exponents(q_quad),
        ell,
    )
    for l in range(2, p - 2, 2):
        assert moment(ratio_exponents(q_quad), l, p) == comb(l, 3) % p
        moments += 1

    for k in range(2, p - 2, 2):
        i = p - k
        assert units[i] in (1, ell - 1)
        difference = [u - v for u, v in zip(coefficients[k], coefficients[i])]
        circle_exponents = ratio_exponents(difference)
        q_value = multiply_powers(lambdas, circle_exponents, ell)
        for l in range(2, p - 2, 2):
            assert moment(circle_exponents, l, p) == -quotient_row(l, k, p) % p
            moments += 1

        for row, coordinates in enumerate(((0, -zeta, 1), (1, 0, -zeta), (-zeta, 1, 0))):
            a, b, c = coordinates
            forms = (
                [(b + value * c) % ell for value in powers],
                [(c + value * a) % ell for value in powers],
                [(a + value * b) % ell for value in powers],
            )
            delta = int(row == 2)
            assert forms[row][1] == 0
            assert prod(value for j, value in enumerate(forms[row]) if j != 1) % ell == (
                p * pow(zeta, -1, ell)
            ) % ell
            own = multiply_powers(forms[row], difference, ell, start=2)
            own = own * pow(units[k] * pow(units[i], -1, ell), -delta, ell) % ell
            assert own == q_value * pow(units[k] * pow(units[i], -1, ell), 1 - delta, ell) % ell
            if row != 2:
                assert multiply_powers(forms[2], coefficients[k], ell) == 1
            else:
                assert multiply_powers(forms[0], coefficients[i], ell) == 1
                assert multiply_powers(forms[1], coefficients[i], ell) == 1

            # Evaluate the p-th power of the quotient after cancellation at j=1.
            special = units[p - 3] * pow(units[3], -delta, ell)
            special *= multiply_powers(forms[row], q_quad, ell, start=2)
            for other in range(3):
                if other != row:
                    special *= pow(multiply_powers(forms[other], quadratic_weights, ell), -1, ell)
            assert special % ell == q_quad_value * pow(units[3], 1 - delta, ell) % ell
            cusp_checks += 1

    u_exponents = ratio_exponents(coefficients[1])
    e_exponents = u_exponents.copy()
    e_exponents[1] += e
    for j in range(1, p):
        e_exponents[j] -= 1
    for l in range(2, p - 2, 2):
        assert moment(e_exponents, l, p) == l
        moments += 1
    # With y=1 at the cusp, alpha_1/z^p reduces to -zeta/p.
    other_forms = [(value - zeta) % ell for value in powers]
    normalized = -zeta * pow(p, -1, ell) * multiply_powers(
        other_forms, coefficients[1], ell, start=2
    ) * pow(lambdas[1], p, ell)
    assert normalized % ell == units[1] * multiply_powers(lambdas, e_exponents, ell) % ell
    return moments, cusp_checks


def determinant(rows, p):
    matrix = [[entry % p for entry in row] for row in rows]
    value = 1
    for col in range(len(matrix)):
        pivot = next((r for r in range(col, len(matrix)) if matrix[r][col]), None)
        if pivot is None:
            return 0
        if pivot != col:
            matrix[col], matrix[pivot] = matrix[pivot], matrix[col]
            value = -value
        leading = matrix[col][col]
        value = value * leading % p
        for r in range(col + 1, len(matrix)):
            factor = matrix[r][col] * pow(leading, -1, p) % p
            matrix[r] = [(a - factor * b) % p for a, b in zip(matrix[r], matrix[col])]
    return value % p


def check_rank(p):
    count = 0
    for size in range(1, 5):
        for indices in combinations(range(6, p - 2, 2), size):
            rows = [list(indices), [comb(l, 2) for l in indices], [comb(l, 3) for l in indices]]
            rows.append([quotient_row(l, 4, p) for l in indices])
            expected = True
            if size == 4 and p - 3 in indices:
                expected = (1 - prod(l + 3 for l in indices[:-1]) * pow(24, -1, p)) % p != 0
            assert (determinant(rows[:size], p) != 0) == expected
            count += 1
    return count


def check_published_spectra():
    source = Path(__file__).with_name("second_case_depth_sparse_checks.json")
    table = json.loads(source.read_text(encoding="utf-8"))
    spectra = {}
    for p, index, _ in table["residues_mod_p_squared"]:
        spectra.setdefault(p, []).append(index)
    assert table["bound"] == 500_000
    assert len(spectra) == table["irregular_primes"]

    larger_spectra = 0
    for p, indices in spectra.items():
        size = len(indices)
        assert len(set(indices)) == size
        rows = [indices, [comb(l, 2) for l in indices], [comb(l, 3) for l in indices]]
        if size >= 4:
            assert size < min(indices) and max(indices) < p - size
            for weight in range(4, size + 1):
                k = p - weight if weight % 2 else weight
                assert k not in indices
                rows.append([quotient_row(l, k, p) for l in indices])
            larger_spectra += 1
        assert determinant(rows[:size], p)
    return len(spectra), larger_spectra


def main():
    moments = 0
    cusp_checks = 0
    rank_checks = 0
    for p in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47):
        coefficients = {i: projection(p, i) for i in range(1, p - 1)}
        for i, d in coefficients.items():
            assert d[1] == 1 and sum(d) == 0
            assert all(d[j] % (p * p) == pow(j, -p * i, p * p) for j in range(1, p))
        ell = split_prime(p)
        roots = (pow(a, (ell - 1) // p, ell) for a in range(2, ell))
        zeta = next(root for root in roots if root != 1)
        for j in (1, 2, p - 1):
            moment_checks, residue_checks = evaluate_cusp(p, ell, pow(zeta, j, ell), coefficients)
            moments += moment_checks
            cusp_checks += residue_checks
        rank_checks += check_rank(p)
    spectra, larger_spectra = check_published_spectra()
    print(f"Fourier coefficients: {moments}; cusp residues: {cusp_checks}; rank cases: {rank_checks}")
    print(f"Published spectra: {spectra}; spectra with at least four indices: {larger_spectra}")


if __name__ == "__main__":
    main()

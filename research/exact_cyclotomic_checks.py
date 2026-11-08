"""Exact finite arithmetic certificates; no FLT theorem or floating point input."""
from fractions import Fraction
from math import comb
from pathlib import Path
import json


def bernoulli(n):
    values = [Fraction(1)]
    for m in range(1, n + 1):
        values.append(-sum((comb(m + 1, k) * values[k]
                           for k in range(m)), Fraction()) / (m + 1))
    return values


def determinant(matrix):
    """Bareiss fraction-free determinant, including row pivoting."""
    a = [row[:] for row in matrix]
    n, previous, sign = len(a), 1, 1
    for k in range(n - 1):
        pivot = next((i for i in range(k, n) if a[i][k]), None)
        if pivot is None:
            return 0
        if pivot != k:
            a[k], a[pivot] = a[pivot], a[k]
            sign = -sign
        value = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                numerator = a[i][j] * value - a[i][k] * a[k][j]
                assert numerator % previous == 0
                a[i][j] = numerator // previous
            a[i][k] = 0
        previous = value
    return sign * a[-1][-1]


def rref_mod(matrix, p):
    a = [[x % p for x in row] for row in matrix]
    pivots, r = [], 0
    for c in range(len(a[0])):
        row = next((i for i in range(r, len(a)) if a[i][c]), None)
        if row is None:
            continue
        a[r], a[row] = a[row], a[r]
        inverse = pow(a[r][c], -1, p)
        a[r] = [x * inverse % p for x in a[r]]
        for i in range(len(a)):
            if i != r:
                factor = a[i][c]
                a[i] = [(x - factor * y) % p for x, y in zip(a[i], a[r])]
        pivots.append(c)
        r += 1
        if r == len(a):
            break
    return a, pivots


def determinant_by_fractions(matrix):
    """Independent rational Gaussian elimination for the integer certificate."""
    a = [[Fraction(x) for x in row] for row in matrix]
    total = Fraction(1)
    for k in range(len(a)):
        row = next((i for i in range(k, len(a)) if a[i][k]), None)
        if row is None:
            return Fraction(0)
        if row != k:
            a[row], a[k] = a[k], a[row]
            total = -total
        pivot = a[k][k]
        total *= pivot
        for i in range(k + 1, len(a)):
            factor = a[i][k] / pivot
            for j in range(k, len(a)):
                a[i][j] -= factor * a[k][j]
    return total


def one_null_vector(matrix, p):
    reduced, pivots = rref_mod(matrix, p)
    free = next(c for c in range(len(matrix[0])) if c not in pivots)
    vector = [0] * len(matrix[0])
    vector[free] = 1
    for row, pivot in enumerate(pivots):
        vector[pivot] = -reduced[row][free] % p
    return vector


def certificate(p=37):
    h = (p - 1) // 2
    # Column n is psi_n-conjugate(psi_n), coordinates on sigma_a^-1, 1<=a<=h.
    matrix = [[2 * (((n + 1) * a // p) - (n * a // p)) - 1
               for n in range(1, h + 1)] for a in range(1, h + 1)]
    det = determinant(matrix)
    fraction_det = determinant_by_fractions(matrix)
    assert fraction_det == det
    minor_det = determinant([row[1:] for row in matrix[1:]])
    assert minor_det % p != 0
    _, pivots = rref_mod(matrix, p)
    vector = one_null_vector(matrix, p)
    product = [sum(x * y for x, y in zip(row, vector)) for row in matrix]
    assert det != 0 and any(vector) and all(x % p == 0 for x in product)
    eigenvalues = {
        str(i): [sum((b * a // p) * pow(pow(a, i, p), -1, p)
                     for a in range(1, p)) % p for b in range(2, p)]
        for i in range(p - 1)
    }
    values = bernoulli(p - 3)
    irregular = [k for k in range(2, p - 2, 2)
                 if values[k].numerator % p == 0]
    # A separate denominator check certifies the eigenspace zero at i=5.
    i = 5
    integer_sum = sum(a * pow(a, -i, p * p) for a in range(1, p)) % (p * p)
    assert integer_sum == 0
    return {
        "p": p,
        "bernoulli_32": str(values[32]),
        "irregular_indices": irregular,
        "fueter_minus_matrix": matrix,
        "determinant_over_Z": det,
        "independent_fraction_elimination_determinant": str(fraction_det),
        "nonzero_17_by_17_minor": {
            "deleted_row_1based": 1, "deleted_column_1based": 1,
            "minor_determinant": minor_det, "minor_determinant_mod_37": minor_det % p,
        },
        "rank_over_Q": h,
        "rank_of_coordinate_reduction_mod_p": len(pivots),
        "kernel_vector_mod_p": vector,
        "integer_product_Mc": product,
        "integer_vector_Mc_div_p": [x // p for x in product],
        "odd_characters_zero_for_all_tested_theta_b": [
            int(i) for i, row in eigenvalues.items()
            if int(i) % 2 and not any(row)],
        "theta_b_eigenvalues_b_2_through_p_minus_1": eigenvalues,
        "sum_a_times_a_inverse_power5_mod_p_squared": integer_sum,
        "two_power_p_minus_1_mod_p_squared": pow(2, p - 1, p * p),
        "scope": "Exact arithmetic only. Neither class group computation nor an FLT proof.",
    }


def local_lifts():
    p, y, z = 7, 30, 31
    rows = []
    for m in range(2, 13):
        modulus = p ** m
        residual = (1 + pow(y, p, modulus) - pow(z, p, modulus)) % modulus
        assert residual == 0
        rows.append({"m": m, "x": 1, "y": y, "z": z, "residual": residual})
        modulus *= p
        candidates = [y + t * p ** (m - 1) for t in range(p)
                      if (1 + pow(y + t * p ** (m - 1), p, modulus)
                          - pow(z, p, modulus)) % modulus == 0]
        assert len(candidates) == 1
        y = candidates[0]
    return rows


if __name__ == "__main__":
    out = Path(__file__).resolve().parent
    result = {"p37": certificate(), "local_lifts_p7": local_lifts()}
    target = out / "exact_certificates.json"
    target.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    p37 = result["p37"]
    print(json.dumps({k: p37[k] for k in (
        "p", "bernoulli_32", "irregular_indices", "determinant_over_Z",
        "rank_over_Q", "rank_of_coordinate_reduction_mod_p",
        "kernel_vector_mod_p", "odd_characters_zero_for_all_tested_theta_b")}, indent=2))
    print("Certificate:", target)

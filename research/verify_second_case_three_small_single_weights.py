"""Exact finite verification of the three-column separation used for small spectra."""

from math import comb

import numpy as np
from flint import nmod_mat
from sympy import primerange

from verify_fifth_layer_functions import irregular_indices


def binomial_column(p, g, h):
    """C_h as a periodic vector indexed by Z/g."""
    column = np.zeros(g, dtype=np.int64)
    column[1:h] = [2 * comb(2 * h, 2 * i) % p for i in range(1, h)]
    return column


def determinant_three(rows):
    (a, b, c), (d, e, f), (u, v, w) = rows
    return a * (e * w - f * v) - b * (d * w - f * u) + c * (d * v - e * u)


def exact_rank_test(columns, t, p, g):
    """Test whether the highest column increases rank, including zero lower columns."""
    allowed = np.array([i for i in range(1, g) if i != t], dtype=np.int64)
    entries = np.column_stack(
        [(column[(t - allowed) % g] - column[allowed]) % p for column in columns]
    )
    full = nmod_mat(entries.tolist(), p)
    lower = nmod_mat(entries[:, 1:].tolist(), p)
    return full.rank() > lower.rank()


def check_prime(p, indices):
    g = (p - 1) // 2
    a, b, c = sorted(((p + 1 - k) // 2 for k in indices), reverse=True)
    upper = min(457, g - 1)
    columns = {}
    # Factorials permit exact binomial evaluation in constant time per entry.
    factorial = [1] * p
    for i in range(1, p):
        factorial[i] = factorial[i - 1] * i % p
    inv_factorial = [pow(value, -1, p) for value in factorial]
    for h in range(c + 1, upper + 1):
        column = np.zeros(g, dtype=np.int64)
        column[1:h] = [
            2 * factorial[2 * h] * inv_factorial[2 * i] * inv_factorial[2 * h - 2 * i] % p
            for i in range(1, h)
        ]
        columns[h] = column
    # A separate direct binomial construction checks the indexing and endpoints.
    for h in {a + 1, b + 1, c + 1, upper}:
        if h in columns and not np.array_equal(columns[h], binomial_column(p, g, h)):
            raise ArithmeticError((p, h, "binomial coefficients"))

    # The 3x3 determinant for i=1,2,3 usually certifies all three columns at once.
    # Its six integer products are safe in signed 64-bit arithmetic here.
    t_values = np.arange(g, dtype=np.int64)
    total = 0
    for n in range(a + 1, upper + 1):
        triple = [columns[h] for h in (n, n + b - a, n + c - a)]
        rows = [
            [(column[(t_values - i) % g] - column[i]) % p for column in triple]
            for i in (1, 2, 3)
        ]
        certified = determinant_three(rows) % p != 0
        certified[1:4] = False  # Row i=t is excluded.
        certified[n] = True     # L_{n,n}=0, so the claim excludes this t.
        for t in np.flatnonzero(~certified):
            if not exact_rank_test(triple, int(t), p, g):
                raise ArithmeticError((p, n, int(t), "highest column is in the lower span"))
        total += g - 1
    return (p, tuple(indices), (a, b, c), upper - a, total)


def main():
    passed = []
    triples = []
    for p in primerange(5, 3658):
        indices = irregular_indices(p)
        if len(indices) != 3:
            continue
        triples.append(p)
        if (p + 1 - min(indices)) // 2 <= 457:
            result = check_prime(p, indices)
            passed.append(result)
            print(*result, flush=True)
    print("All three-index primes up to 3657:", triples)
    print("Eligible spectra:", len(passed))
    print("Tests with n <= 457:", sum(r[-1] for r in passed))


if __name__ == "__main__":
    main()

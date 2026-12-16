"""Exact samples for the mixed-carry rows and their boundary."""

from fractions import Fraction
from math import gcd

from verify_first_case_primitive_denominators import (
    derivative_value,
    fermat_quotient,
    has_order,
    is_prime,
    mixed_rows,
    ordinary_row,
    rank,
    reflection_and_distribution_rows,
    units,
)


def cut_points(a, n):
    points = {Fraction(j, a) for j in range(a + 1)}
    points.update(Fraction(k, n) for k in range(n + 1))
    return sorted(points)


def step_value(p, a, n, tau, u, x):
    return pow(tau, -(a * x // 1), p) * pow(u, -(n * x // 1), p) % p


def jump_values(p, a, n, tau, u):
    points = cut_points(a, n)
    values = [
        step_value(p, a, n, tau, u, (left + right) / 2)
        for left, right in zip(points, points[1:])
    ]
    return values[-1], [
        (x, left - right)
        for x, left, right in zip(points[1:-1], values, values[1:])
    ]


def carry_row(p, n, a, tau, u):
    v = pow(tau, a, p) * pow(u, n, p) % p
    inverse = pow(p, -1, n)
    row = []
    for j in units(n):
        k = -j * inverse % n
        endpoint = (k * p + j) // n
        row.append(
            pow(v, endpoint, p) * pow(u, -k, p) * pow(tau, -(a * k // n), p) % p
        )
    return row


def verify_carry_formulas():
    count = 0
    for p, n in ((13, 5), (29, 8), (53, 22), (73, 9)):
        for a in range(1, n):
            for tau, u in ((2, 2), (p - 1, 2), (4, p - 1), (2, pow(2, -1, p))):
                v = pow(tau, a, p) * pow(u, n, p) % p
                direct = sum(
                    pow(tau, a * x % p, p) * pow(u, n * x % p, p) * pow(x, -1, p)
                    for x in range(1, p)
                ) % p
                prefix = [0]
                for x in range(1, p):
                    prefix.append((prefix[-1] + pow(v, x, p) * pow(x, -1, p)) % p)
                final_weight, jumps = jump_values(p, a, n, tau, u)
                recovered = final_weight * prefix[-1]
                for x, jump in jumps:
                    end = (p * x.numerator - 1) // x.denominator
                    recovered += jump * prefix[end]
                    if v != 1:
                        d, l = x.denominator, x.numerator
                        j = -p * l % d
                        endpoint = end + 1
                        formula = prefix[-1] * pow(1 - v, -1, p) - (
                            d * pow(v, endpoint, p) * derivative_value(p, v, j, d)
                        )
                        assert formula % p == prefix[end]
                assert recovered % p == direct

                if gcd(a, n) == 1:
                    m = p * pow(a, -1, n) % n
                    h = (p - a * m) // n
                    companion = pow(u, m, p) * pow(tau, -h, p) % p
                    common_factor = pow(tau, 1 - a * m, p) * pow(u, -m * n, p)
                    expected = []
                    for j in units(n):
                        beta = j * pow(m, -1, n) % n
                        alpha = m + (j - m * beta) // n
                        expected.append(
                            common_factor * pow(v, alpha, p) * pow(companion, beta, p) % p
                        )
                    assert carry_row(p, n, a, tau, u) == expected
                count += 1
    print(f"{count} exact mixed-carry formulas, including coincident cuts")


def verify_rank():
    examples = (
        (53, 22, (-1, 1, -1, -1, -1, 1, 1, 1, -1, 1), 9, 10),
        (457, 8, (1, 109, -109, -1), 3, 3),
        (28126121, 20, (-1, 7732625, 7732625, 1, -1, -7732625, -7732625, 1), 7, 7),
    )
    for p, n, vector, old_rank, new_rank in examples:
        assert is_prime(p)
        orbit = (p - 1, 2, pow(2, -1, p))
        assert all(pow(u, n, p) != p - 1 for u in orbit)
        rows = [ordinary_row(n, m) for m in range(1, 2 * n) if gcd(m, n) == 1]
        for u in orbit:
            rows.extend(mixed_rows(p, n, u))
        rows.extend(reflection_and_distribution_rows(n))
        assert rank(rows, p) == old_rank
        assert all(sum(a * b for a, b in zip(row, vector)) % p == 0 for row in rows)
        for a in range(1, n):
            for tau in orbit:
                for u in orbit:
                    if pow(tau, a, p) * pow(u, n, p) % p == p - 1:
                        rows.append(carry_row(p, n, a, tau, u))
        assert rank(rows, p) == new_rank
        print(f"p={p}, n={n}: rank {old_rank} -> {new_rank}")

    row = carry_row(53, 22, 4, 2, 2)
    assert row == [11, 6, 37, 25, 4, 26, 19, 20, 35, 48]
    assert sum(a * b for a, b in zip(row, examples[0][2])) % 53 == 7
    assert fermat_quotient(53, 2) == 36


def verify_half_sums():
    for p, n in ((31, 5), (31, 10), (31, 15), (43, 7), (73, 9), (8191, 26)):
        assert is_prime(p)
        assert pow(2, n, p) in (1, p - 1)
        rows = list(reflection_and_distribution_rows(n))
        for a in range(1, n):
            if pow(-1, a, p) * pow(2, n, p) % p == p - 1:
                rows.append(carry_row(p, n, a, p - 1, 2))
        assert rank(rows, p) == len(units(n))
    assert has_order(2, 13, 8191)

    p, f = 87211, 81
    assert is_prime(p) and has_order(2, 54, p) and has_order(2, 54, f)
    character = {pow(2, i, f): pow(2, -i, p) for i in range(54)}
    assert character[f - 1] == p - 1
    assert character[1 + f // 3] != 1
    assert sum(character[r] for r in units(f) if 2 * r < f) % p == 0
    print("Six half-interval rank samples and the conductor-81 exception")


def verify_target_row():
    p, ell, n, v = 109, 11, 5, 8
    assert has_order(v, 12, p) and (p + ell) % (n * 12) == 0
    assert pow(v, ell, p) != v and fermat_quotient(p, 2) == 67
    target = [pow(v, j * pow(n, -1, ell) % ell, p) for j in units(n)]
    assert carry_row(p, n, n - 1, pow(v, -1, p), v) == target == [33, 101, 68, 76]
    print("The carry row matches the specified Fermat-quotient target")


def verify_degenerate_boundary():
    p, ell, quotient = 13, 7, 3

    def perturbation(x):
        denominator = x.denominator
        exponent = 0
        while denominator % ell == 0:
            denominator //= ell
            exponent += 1
        if exponent == 0:
            return 0
        return -(exponent + pow(ell - 1, -1, p)) * quotient

    checked = 0
    parameters = [t for t in range(2, p) if pow(t, ell - 1, p) == 1]
    for a, n in ((1, 7), (3, 7), (2, 14), (4, 28), (7, 14), (21, 42),
                 (49, 7), (14, 49), (21, 63), (42, 98)):
        for tau in parameters:
            for u in parameters:
                if pow(tau, a, p) * pow(u, n, p) % p == 1:
                    _, jumps = jump_values(p, a, n, tau, u)
                    assert sum(jump * perturbation(x) for x, jump in jumps) % p == 0
                    checked += 1
    print(f"{checked} ordinary harmonic rows preserve the degenerate perturbation")


if __name__ == "__main__":
    verify_carry_formulas()
    verify_rank()
    verify_half_sums()
    verify_target_row()
    verify_degenerate_boundary()

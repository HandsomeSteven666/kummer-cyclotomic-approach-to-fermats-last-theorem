"""Exact checks for resonant rows and the denominator moment obstruction."""

from functools import lru_cache
from math import comb, gcd

from flint import nmod_mat
from sympy import Poly, Symbol, bernoulli


def verify_partial_fractions():
    x = Symbol("x")
    for n in range(2, 17):
        for m in range(1, n):
            if gcd(n, m) != 1:
                continue
            first = sum((j * pow(m, -1, n) % n) * x**j for j in range(n))
            second = sum((j * pow(n, -1, m) % m) * x**j for j in range(m))
            geom = sum(x**i for i in range(n)) * sum(x**j for j in range(m))
            identity = (
                -m * (1 - x**m) * first - n * (1 - x**n) * second
                + geom + (n * m - 1) * (1 - x) * geom - n * m
            )
            assert Poly(identity, x).is_zero


def verify_rank_example():
    p, n, t = 37, 18, 36
    labels = [j for j in range(1, n) if gcd(j, n) == 1]
    orbit = (2, 19, 36)
    assert pow(2, n, p) == p - 1
    assert all(pow(2, i, p) != 1 for i in range(1, 2 * n))
    assert fermat_quotient(p, 2) == 1

    def ordinary_row(m):
        alpha = [(j * pow(n, -1, m) - 1) % m + 1 for j in labels]
        return [pow(t, exponent, p) for exponent in alpha]

    def mixed_row(m, u):
        beta = [j * pow(m, -1, n) % n for j in labels]
        return [value * pow(u, b, p) % p for value, b in zip(ordinary_row(m), beta)]

    old = [ordinary_row(m) for m in range(1, 2 * n) if gcd(m, n) == 1]
    old += [mixed_row(m, u) for m in labels for u in orbit]
    kernel = [-1, 1, 1, -1, -1, 1]
    assert nmod_mat(old, p).rank() == 5
    assert all(sum(a * b for a, b in zip(row, kernel)) % p == 0 for row in old)

    new = [j * pow(2, j, p) % p for j in labels]
    assert new == [2, 12, 8, 32, 10, 10]
    assert sum(a * b for a, b in zip(new, kernel)) % p == 23
    selected = [ordinary_row(m) for m in (1, 5, 7)]
    selected += [mixed_row(1, 2), mixed_row(5, 2), new]
    assert nmod_mat(selected, p).det() == 20
    print("p=37, n=18: standard rank 5, augmented rank 6")


def fermat_quotient(p, a):
    return (pow(a, p - 1, p * p) - 1) // p


def valuation(number, prime):
    exponent = 0
    while number % prime == 0:
        number //= prime
        exponent += 1
    return exponent


def perturbation(p, ell, quotient, denominator, index):
    degree = valuation(denominator // gcd(denominator, index), ell)
    if degree == 0:
        return 0
    return (degree + pow(ell - 1, -1, p)) * quotient * pow(denominator, -1, p) % p


@lru_cache(maxsize=None)
def harmonic_prefix(p):
    result = [0]
    for a in range(1, p):
        result.append((result[-1] + pow(a, -1, p)) % p)
    return result


def bernoulli_reading(p, denominator, index):
    label = index * pow(denominator, -1, p) % p
    if label == 0:
        return 0
    return -pow(denominator, -1, p) * harmonic_prefix(p)[label - 1] % p


def moment(p, t, r, degree, reading):
    return sum(j**degree * pow(t, j, p) * reading(r, j) for j in range(1, r)) % p


def verify_denominator_perturbation():
    p, ell, t = 13, 3, 12
    quotient = fermat_quotient(p, ell)
    assert quotient != 0
    nu = next(j for j in range(1, p) if pow(t, j, p) == 1)
    f = next(j for j in range(1, p) if pow(ell, j, p) == 1)
    bigger = nu * ell**f
    assert (nu, f, bigger) == (2, 3, 54)

    def delta(r, j):
        return perturbation(p, ell, quotient, r, j)

    for r in range(2, 100):
        if r % p == 0:
            continue
        assert sum(delta(r, j) for j in range(r)) % p == valuation(r, ell) * quotient % p
        for s in range(1, r):
            if gcd(s, r) == 1:
                inverse = pow(s, -1, r)
                assert sum(
                    pow(t, j * inverse % r, p) * delta(r, j) for j in range(1, r)
                ) % p == 0
        if pow(t, r, p) == 1:
            assert moment(p, t, r, 1, delta) == 0
        for m in (2, 3, 4, 6, 9, 18):
            for j in range(r):
                residual = sum(delta(r * m, j + r * i) for i in range(m)) - delta(r, j)
                assert residual % p == valuation(m, ell) * quotient * pow(r, -1, p) % p

    def actual(r, j):
        return bernoulli_reading(p, r, j)

    def remainder(r, j):
        return actual(r, j) - delta(r, j)

    target = 2 * f * t * pow(1 - t, -2, p) * quotient % p
    assert target != 0
    assert moment(p, t, bigger, 2, actual) == moment(p, t, nu, 2, actual)
    assert moment(p, t, bigger, 2, delta) == -target % p
    assert (moment(p, t, bigger, 2, remainder) - moment(p, t, nu, 2, remainder)) % p == target
    assert moment(p, t, ell, 1, delta) == -quotient * t * pow(1 - t, -1, p) % p

    # Raw reflection of opposite denominators, before imposing either zero row.
    p, ell, t, nu, half_order = 5, 3, 4, 2, 2
    quotient = fermat_quotient(p, ell)
    second_shifts = []
    for a in (0, 1):
        r, partner = nu * ell**a, nu * ell**(a + half_order)
        lower_moments = [moment(p, t, r, degree, actual) for degree in (0, 1, 2)]
        predicted = lower_moments[2] - 2 * r * lower_moments[1] + r * r * lower_moments[0]
        assert moment(p, t, partner, 2, actual) == predicted % p
        second_shifts.append(moment(p, t, partner, 2, delta) - moment(p, t, r, 2, delta))
    assert (second_shifts[1] - second_shifts[0]) % p == (
        -4 * (ell + 1) * t * quotient * pow(1 - t, -2, p) % p
    ) != 0

    # Check that the perturbation is the group mean when ell is really minimal.
    p, ell = 1093, 3
    quotient = fermat_quotient(p, ell)
    assert fermat_quotient(p, 2) == 0 and quotient == 312
    for denominator in (6, 18, 54):
        for b in range(2, denominator + 1):
            if denominator % b != 0:
                continue
            indices = [j for j in range(1, denominator) if denominator // gcd(j, denominator) == b]
            assert sum(
                bernoulli_reading(p, denominator, j)
                - perturbation(p, ell, quotient, denominator, j) for j in indices
            ) % p == 0
    print("denominator perturbation: first moments vanish, second comparison is nonzero")


def verify_moment_expansion():
    for p in (7, 13, 17):
        coefficients = [bernoulli(k, 0) for k in range(p - 1)]
        b = [int(c.p) * pow(int(c.q), -1, p) % p for c in coefficients]
        for t in range(2, p):
            f = [
                sum(pow(t, a, p) * pow(a, k, p) for a in range(p))
                * pow(1 - t, -1, p) % p
                for k in range(p + 1)
            ]
            assert f[p - 1] == 0 and f[p] == f[1]
            for r in range(1, 3 * p):
                if r % p == 0 or pow(t, r, p) != 1:
                    continue
                for j in range(r):
                    value = pow(r, -1, p) * sum(
                        comb(p - 1, k) * b[k] * pow(j * pow(r, -1, p), p - 1 - k, p)
                        for k in range(p - 1)
                    )
                    assert value % p == bernoulli_reading(p, r, j)

                def extended_value(shift):
                    return sum(
                        (-1)**k * pow(r, k - 1, p) * b[k] * f[p - 1 - k + shift]
                        for k in range(p - 1)
                    ) % p

                first = f[p - 1] + r * f[p - 2] - r * extended_value(0)
                second = (
                    f[p] + 2 * r * f[p - 1] + r * r * f[p - 2]
                    - 2 * r * extended_value(1) - r * r * extended_value(0)
                )
                for degree, expected in ((1, first), (2, second)):
                    actual = moment(p, t, r, degree, lambda size, j: bernoulli_reading(p, size, j))
                    assert actual == expected % p
    print("ordinary Bernoulli data: first and second moment formulas verified")


if __name__ == "__main__":
    verify_partial_fractions()
    verify_rank_example()
    verify_denominator_perturbation()
    verify_moment_expansion()

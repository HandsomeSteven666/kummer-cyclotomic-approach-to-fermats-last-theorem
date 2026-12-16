"""Verify the integer resultants and local ranks for the three-side theorem."""

from functools import reduce
from itertools import combinations
from math import gcd, isqrt, prod

from flint import fmpz_poly, nmod_mat, nmod_poly
from sympy import Poly, Rational, Symbol, bernoulli, expand, factorial, factorint

from verify_four_real_norms_and_ramification import logarithm, normalized_unit


def coefficient_polynomials(nmax):
    y = Symbol("y")
    values = [1, y - Rational(1, 12)] + [
        -(2 * n - 1) * bernoulli(2 * n) / factorial(2 * n) for n in range(2, nmax + 1)
    ]
    h = [0]
    for n in range(1, nmax + 1):
        convolution = sum(j * h[j] * values[n - j] for j in range(1, n))
        h.append(expand(values[n] - convolution / n))
        # At y=1 the extra factor is cosh(3W/2)/cosh(W/2).
        exact = bernoulli(2 * n) * ((2**(2*n) - 1) * (3**(2*n) - 1) - 2)
        assert h[n].subs(y, 1) == exact / (2 * n * factorial(2 * n))
        primitive = Poly(h[n], y).clear_denoms(convert=True)[1].primitive()[1]
        yield fmpz_poly([int(v) for v in reversed(primitive.all_coeffs())])


def three_resultants(H):
    u = fmpz_poly([0, 1])
    a, b, c = fmpz_poly(), fmpz_poly(), fmpz_poly()
    for coefficient in reversed(H.coeffs()):
        a, b, c = c + int(coefficient), a - 3 * c, b + u * c
    # Also check the polynomial remainder after specializing U independently.
    for parameter in (0, 1, 13, -37):
        divisor = fmpz_poly([-1, 3, -parameter, 1])
        assert H % divisor == fmpz_poly([a(parameter), b(parameter), c(parameter)])
    return reduce(gcd, (int(a.resultant(b)), int(b.resultant(c)), int(c.resultant(a))))


def is_prime_trial(q):
    if q == 2:
        return True
    return q > 2 and q % 2 and all(q % d for d in range(3, isqrt(q) + 1, 2))


def check_certificates():
    expected = {
        6: {2: 702, 3: 360, 5: 144, 7: 90, 11: 36, 13: 19},
        12: {2: 10950, 3: 5400, 5: 2325, 7: 1500, 11: 751, 13: 604,
             17: 375, 19: 300, 23: 150, 47: 1},
    }
    H = fmpz_poly([1])
    for n, polynomial in enumerate(coefficient_polynomials(12), 1):
        assert polynomial.degree() == n
        H *= polynomial
        if n not in expected:
            continue
        assert three_resultants(H) == prod(q**e for q, e in expected[n].items())
        harmonic = sum(H[i] * 4**(H.degree() - i) for i in range(H.degree() + 1))
        assert gcd(int(harmonic), int(H(-2))) == 23
        value = abs(int(H(1)))
        factors = {int(q): int(e) for q, e in factorint(value).items()}
        assert value == prod(q**e for q, e in factors.items())
        assert all(is_prime_trial(q) for q in factors)
        if n == 6:
            assert sorted(q for q in factors if q >= 19 and q % 3 == 1) == [
                19, 97, 439, 691, 997, 112279,
            ]
        candidates = {q for q in factors | expected[n] if q >= (19 if n == 6 else 29)}
        candidates.add(23)
        assert all(pow(2, q - 1, q * q) != 1 for q in candidates)
        print(f"N={n}: degree {H.degree()}, pairwise-resultant gcd {expected[n]},"
              f" harmonic gcd 23, H(1) factorization {factors}")


def actual_series(p, y):
    """Use pi=zeta-1 directly and take local logs of the raw norm ratios."""
    g = (p - 1) // 2
    precision = p - 2
    pi = nmod_poly([0, 1], p)
    one = nmod_poly([1], p)
    rows = []
    for i in range(1, g + 1):
        zeta_i = (one + pi)**i
        denominator = ((zeta_i - one) // pi)**2
        unit = i*i * (zeta_i * denominator.inverse_series_trunc(precision) + y * pi**2)
        unit = unit.truncate(precision)
        assert unit[0] == 1
        log_unit = (unit.derivative() * unit.inverse_series_trunc(precision))
        log_unit = log_unit.truncate(precision - 1).integral()
        rows.append([int(log_unit[j]) for j in range(1, precision)])
    # The normalization by pi^2 is common to all factors, so it cancels here.
    return [[(v - w) % p for v, w in zip(row, rows[0])] for row in rows]


def check_local_ranks():
    for p in (7, 13, 17, 29, 37):
        g = (p - 1) // 2
        for y in {t*(1-t) % p for t in range(p)}:
            h = logarithm(normalized_unit(p, y, g - 1), p)
            active = [n for n, value in enumerate(h) if value]
            rows = actual_series(p, y)
            assert nmod_mat(rows, p).rank() == len(active)
            # Compare the first nonzero pi degree with the predicted break.
            for i, j in combinations(range(g), 2):
                first = next((k for k, (a, b) in enumerate(zip(rows[i], rows[j]), 1)
                              if a != b), None)
                expected = next((2*n for n in active
                                 if pow(i + 1, 2*n, p) != pow(j + 1, 2*n, p)), None)
                assert first == expected
            if p == 17 and y == 9:
                assert all((a - b - c + d) % p == 0 for a, b, c, d in
                           zip(rows[0], rows[1], rows[7], rows[3]))
    for n in (1, 2, 3, 4, 5, 6, 12):
        # Strict majorant of both tails in the nearest-zero proof.
        assert 4 * (36 + 25) < 36 * 25
        assert 4*n*(7*n + 5) <= 32*(n + 1)**2
    print("Direct pi-series ranks and first nonzero degrees agree for all tested parameters.")


if __name__ == "__main__":
    check_certificates()
    check_local_ranks()

"""Exact constant checks and directed real-ball checks for the central ratio."""

from fractions import Fraction
from math import comb

from flint import arb, ctx, fmpz_poly


def check_exact_constants():
    assert 2 * 22**5 > 25**5
    assert 75 * 100**5 > 64 * 101**5
    assert 5 * 7**5 < 10**5
    assert 2 * 5**5 < 6**5
    assert 5 * 8**5 > 11**5
    assert Fraction(67, 66) > Fraction(101, 100)
    lower = Fraction(6, 25) * Fraction(9, 10) ** 3 - Fraction(1, 10)
    assert lower > Fraction(1, 100)
    assert Fraction(1, 4) + Fraction(4, 9) + Fraction(1, 9) < 1
    assert Fraction(4, 15) + Fraction(1, 4) + Fraction(1, 15) < Fraction(2, 3)
    assert Fraction(2, 3) * Fraction(21, 20)**4 < 1


def mixed_branch_maximum_certificates():
    denominator = 10**20
    numerators = {5: 14869835499703500679, 7: 10408951367381233764,
                  9: 8005973889230616987}
    for p, n in numerators.items():
        assert (denominator+n)**p < 2*denominator**p < (denominator+n+1)**p
        assert n*2**(p-1) > denominator

        def power(endpoint, sign, constant):
            coeffs = [endpoint*comb(p, j)*2**(p-j) for j in range(p+1)]
            coeffs[-1] += sign*endpoint
            coeffs[0] += 2*denominator*constant
            assert min(coeffs) >= 0
            return fmpz_poly(coeffs)**p

        lower = power(n, -1, 1)-power(n+1, 1, 1)+power(n, 1, -1)
        assert all(lower[j] > 0 for j in range(p*(p-1)+1))
        print("Strict mixed-branch coefficient bounds:", p, p*(p-1)+1)


def positive_chart(p, ratio):
    """Use b/a as a parameter, including the two ends of the symmetric half."""
    if ratio == 0:
        return (arb(p) ** (p - 1)).root(p) / 2
    log_a = -(ratio**p).log1p() / p
    a = log_a.exp()
    b = ratio * a
    one_minus_a = -log_a.expm1()
    x = (arb(p) ** (p - 1)).root(p) * (one_minus_a.root(p) + (1 - b).root(p))
    return x / (2 * (a + b).root(p))


def mixed_chart(p, a_abs):
    """Stabilize the small gap at both ends, then check the original roots."""
    if a_abs == 0:
        return (arb(p) ** (p - 1)).root(p) / 2 - 1, arb(1)
    if a_abs <= 1:
        b_minus_one = ((a_abs**p).log1p() / p).expm1()
        gap = 1 - a_abs + b_minus_one
        b_abs = 1 + b_minus_one
    else:
        gap = a_abs * ((a_abs ** (-p)).log1p() / p).expm1()
        b_abs = a_abs + gap
        b_minus_one = b_abs - 1
    numerator = (1 + a_abs).root(p) - b_minus_one.root(p)
    x = p * numerator / (2 * (p * gap).root(p))
    return (x - 1) * b_abs**2, b_abs


def main():
    check_exact_constants()
    mixed_branch_maximum_certificates()
    ctx.prec = 512
    count = 0
    for p in (5, 7, 9, 11, 31, 37, 101):
        for i in range(33):
            x = positive_chart(p, arb(i) / 32)
            assert x - 1 > arb(1) / 100 and x - 1 < 14 * p
            count += 1
        for value in [arb(i) / 32 for i in range(97)] + [arb(10), arb(100), arb(1000)]:
            scaled_gap, height = mixed_chart(p, value)
            assert scaled_gap > arb(1) / 100 and scaled_gap < 14 * p
            if height >= 3:
                coefficient = arb((p - 1) * (2 * p - 1)) / (6 * p**2)
                assert abs(scaled_gap - coefficient) * height**2 < 1
            count += 1
    print(f"Exact constant inequalities and {count} directed real-ball checks passed.")


if __name__ == "__main__":
    main()

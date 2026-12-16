"""Exact resultants and residue tests for the two side norms in section 1.9."""

from sympy import Poly, Rational, cancel, isprime, rem, resultant, symbols


def fixed_bound(p):
    x, y = symbols("x y")
    degree = p - 1

    def polynomial(z):
        return (1 + z)**p + (1 - z)**p - 1

    w = (x - y) / 2
    relation = polynomial((x + y) / 2) + 1 - (1 - w)**p
    element = cancel((polynomial(x) + polynomial(y) - 2 * relation) / w)
    monic = Poly(polynomial(x) / (2 * p), x).as_expr()
    first = resultant(monic.subs(x, y), element, y)
    determinant = Rational(resultant(monic, rem(first, monic, x), x))
    assert determinant
    numerator, denominator = abs(int(determinant.p)), int(determinant.q)
    p_order = 0
    for prime in (2, p):
        while numerator % prime == 0:
            numerator //= prime
            p_order += prime == p
        while denominator % prime == 0:
            denominator //= prime
            p_order -= prime == p
    assert denominator == 1 and p_order == degree * (2 - degree)
    return numerator


def check_fifth_power_coset(prime):
    x = symbols("x")
    polynomial = Poly(1 + 20*x**2 + 10*x**4, x, modulus=prime)
    exponent = (prime - 1) // 5
    base = Poly(x, x, modulus=prime)
    power = Poly(1, x, modulus=prime)
    for bit in bin(exponent)[2:]:
        power = (power * power).rem(polynomial)
        if bit == "1":
            power = (power * base).rem(polynomial)
    assert (power - pow(10, exponent, prime)).gcd(polynomial).degree() == 0


if __name__ == "__main__":
    candidates = (241, 306511, 275066161)
    assert all(isprime(q) and q % 5 == 1 for q in candidates)
    assert fixed_bound(5) == candidates[0] * candidates[1] * candidates[2]**2
    for prime in candidates:
        check_fifth_power_coset(prime)
    assert fixed_bound(7) % 5 == 0
    assert all(((1 + x)**7 + (1 - x)**7 - 1) % 5 == 0 for x in (-2, 2))
    print("Exact determinant checks passed for p=5,7. All three p=5 cosets excluded.")

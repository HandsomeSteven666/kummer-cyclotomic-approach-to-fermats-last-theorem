"""Integer polynomial certificates for the central projection at p=5 (and p=7)."""

from math import factorial

from sympy import Poly, Symbol, ZZ, gcd


def fiber_coefficients(p):
    t, w = Symbol("t"), Symbol("w")
    plus = Poly((1+t)**p + (1-t)**p, t).as_expr()
    minus = Poly((1+t)**p - (1-t)**p, t).as_expr()
    ring = ZZ.poly_ring(w)
    one = Poly(1, t, domain=ring)
    even = Poly(w*plus, t, domain=ring)
    odd = Poly(w*minus, t, domain=ring)
    fiber = (one+odd)**p + (one-odd)**p + (even-one)**p
    assert all(monomial[0] % 2 == 0 for monomial in fiber.monoms())
    return [Poly(fiber.nth(i), w, domain=ZZ) for i in range(fiber.degree(), -1, -2)]


def check_certificate(p):
    coefficients = fiber_coefficients(p)
    leading = coefficients[0]
    variable = leading.gens[0]
    m = (p-1)//2
    assert len(coefficients)-1 == p*m
    scaled = [Poly(1, variable, domain=ZZ)]
    common = None
    residues = []
    for n in range(1, m+4):
        term = sum(
            ((p+1)*i - p*n) * coefficients[i] * scaled[n-i] *
            (p*leading)**(i-1) * (factorial(n-1)//factorial(n-i))
            for i in range(1, n+1)
        )
        scaled.append(term)
        if n <= m:
            continue
        primitive = term.primitive()[1]
        degree = primitive.degree()
        while True:
            shared = gcd(primitive, leading)
            if shared.degree() == 0:
                break
            primitive = primitive.exquo(shared)
        primitive = primitive.primitive()[1]
        residues.append(primitive)
        common = primitive if common is None else gcd(common, primitive)
        print("p, n, degree before/after removing leading zeros, remaining gcd:",
              p, n, degree, primitive.degree(), common.degree())
        if common.degree() == 0:
            break
    assert common.degree() == 0
    assert len(residues) == 2
    prime, expected = {5: (7, 6), 7: (19, 2)}[p]
    assert all(polynomial.LC() % prime for polynomial in residues)
    assert residues[0].resultant(residues[1]) % prime == expected
    assert leading == (2**p * p) * Poly(
        variable**(p-1) * (p**(p-1)*variable + 1), variable, domain=ZZ)
    print("resultant mod", prime, "=", expected)
    print("leading factor:", leading.factor_list())


if __name__ == "__main__":
    for exponent in (5, 7):
        check_certificate(exponent)

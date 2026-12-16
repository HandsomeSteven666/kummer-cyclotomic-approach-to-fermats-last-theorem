"""Check the local-coordinate coefficients using actual solutions modulo p^m."""

from math import comb


def unit_root(value, p, digits):
    """The unique rational p-adic unit root modulo p^digits, if it exists."""
    root = value % p
    assert root and (pow(root, p, p**2) - value) % p**2 == 0
    for level in range(1, digits):
        step = p**level
        modulus = p**(level + 2)
        remainder = (value - pow(root, p, modulus)) % modulus
        assert remainder % (p * step) == 0
        correction = remainder // (p * step) * pow(root, 1-p, p) % p
        root += correction * step
    assert (pow(root, p, p**(digits + 1)) - value) % p**(digits + 1) == 0
    return root


def quotient(numerator, denominator, modulus):
    return numerator * pow(denominator, -1, modulus) % modulus


def exact_valuation(value, p, exponent):
    assert value % p**exponent == 0 and value % p**(exponent + 1) != 0


def diagonal(p, h, scale):
    digits = 2*h + 4
    modulus = p**digits
    g = (p-1)//2
    a, b = 1 + scale*p**h, 1
    c = unit_root(-1 - pow(a, p, p*modulus), p, digits)
    kappa = unit_root(4, p, digits)
    points = []
    for i, j, k in ((a, b, c), (b, c, a), (c, a, b)):
        x = quotient(kappa*j*k, i*i, modulus)
        y = quotient(pow(j, p, modulus)-pow(k, p, modulus),
                     pow(i, p, modulus), modulus)
        assert (y*y + pow(x, p, modulus) - 1) % modulus == 0
        points.append((x, y))
    (xa, ya), (xb, yb), (xc, yc) = points
    z_difference = (quotient(ya, pow(xa-1, g+1, modulus), modulus)
                    + quotient(yb, pow(xb-1, g+1, modulus), modulus))
    exact_valuation(z_difference, p, h)
    exact_valuation(yc, p, h+1)
    exact_valuation(xc-1, p, 2*h+1)


def integrate_finite(w, differential, p, digits):
    """Integrate (1-4w^p)^(-1/2) f(w) from the cusp of positive sign."""
    modulus = p**digits
    total = 0
    for i, coeff in enumerate(differential):
        for j in range(digits+1):
            degree = i+p*j+1
            if degree > 2*digits:
                break
            denominator = degree
            removed = 1
            while denominator % p == 0:
                denominator //= p
                removed *= p
            numerator = pow(w, degree, modulus*removed)
            assert numerator % removed == 0
            total += (numerator//removed * coeff * comb(2*j, j)
                      * pow(denominator, -1, modulus))
    return total % modulus


def second_case(p, height, a, scale):
    digits = 2*height+3
    modulus = p**digits
    c = scale*p**height
    b = unit_root(-pow(a, p, p*modulus) - pow(c, p, p*modulus), p, digits)
    wa, wb = quotient(b*c, a*a, modulus), quotient(a*c, b*b, modulus)
    g = (p-1)//2
    leading = 4
    if pow(4, p-1, p*p) == 1:
        leading = unit_root(4, p, digits)
    cutoff = min(g-1, 2*digits)
    omega = [comb(g-1, i)*(-leading)**i for i in range(cutoff+1)]
    for form, special in ((omega, True), ([0, 1], False)):
        xa = -integrate_finite(wa, form, p, digits)
        xb = integrate_finite(wb, form, p, digits)
        z = xa-xb
        y = a*z+6*c*xa
        exact_valuation(z, p, 2*height)
        if special:
            assert y % p**(2*height+1) == 0
        else:
            exact_valuation(y, p, 2*height)


if __name__ == "__main__":
    diagonal_cases = [(p, h, scale) for p in (1093, 3511)
                      for h in range(1, 5) for scale in (1, 2, 5)]
    for case in diagonal_cases:
        diagonal(*case)
    cusp_cases = [(p, h, a, scale) for p in (5, 7, 11, 37, 1093, 3511)
                  for h in range(1, 5) for a, scale in ((1, 1), (2, 3))]
    for case in cusp_cases:
        second_case(*case)
    print(f"Diagonal local points: {len(diagonal_cases)}. "
          f"Second-case local points: {len(cusp_cases)}. All checks passed.")

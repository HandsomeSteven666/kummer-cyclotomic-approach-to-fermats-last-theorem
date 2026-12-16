"""Exact cusp jets and independent finite-precision local Fermat points."""

from math import comb, factorial, prod
import sympy as sp


def coefficients(n):
    return 12*n*n-n-1, 12*n*n-11*n+1, 10-14*n, -48*n*n+38*n-10


def sixth(n):
    return ((1-2*n)*(1-n)*(3-32*n+63*n*n+218*n**3-360*n**4),
            60*n**5)


def jets():
    n = sp.Symbol("n", positive=True)
    r = 1/n
    u, w, b, c = coefficients(n)

    def choose(k):
        return prod(r-i for i in range(k))/sp.Integer(factorial(k))

    def jet(k, linear, quadratic):
        return sum(choose(k-j)*comb(k-j, j)*linear**(k-2*j)*quadratic**j
                   for j in range(k//2+1))

    polys = [(1, 0), (-1, 0), (-1, 1), (1, 1), (0, 1), (0, 0)]
    weights = (u, u, w, w, b, c)
    matrix = sp.Matrix([[jet(k, *poly) for poly in polys] for k in range(8)])
    num, den = sixth(n)
    for k in range(8):
        target = num/den if k == 6 else 0
        assert sp.factor(sum(matrix[k, i]*weights[i] for i in range(6))-target) == 0
    # Two odd moments, three even moments, and the sixth-order term give rank six.
    select = matrix.extract([0, 1, 2, 3, 4, 6], range(6))
    assert sp.factor(select.subs(n, 59).det()) != 0
    return 8


def valuation(x, q):
    assert x != 0
    k = 0
    while x % q == 0:
        x //= q
        k += 1
    return k


def principal_root(target, n, q, digits):
    """Root congruent to 1, modulo q**digits, verifying its full power."""
    depth = valuation(n, q)
    modulus = q**(digits+depth)
    if depth == 0:
        # Principal units of Z/q^digits have exponent dividing q^digits.
        x = pow(target, pow(n, -1, q**digits), q**digits)
    else:
        assert n == q**depth and q > 2
        x = 1
        for k in range(1, digits):
            lift = q**(k+depth)
            delta = (target-pow(x, n, q*lift)) % (q*lift)
            assert delta % lift == 0
            next_digit = (delta//lift)*pow(pow(x, n-1, q), -1, q) % q
            x += next_digit*q**k
    assert x % q == 1 and pow(x, n, modulus) == target % modulus
    return x


def test_point(p, d, q, k, unit):
    n = p**d
    num, den = sixth(n)
    w = valuation(num, q)-valuation(den, q)
    if q == p:
        assert w == -5*d
        expected, exact = 6*k-5*d, True
    else:
        assert w >= 0
        if q == 3:
            assert w >= 1
        expected, exact = 6*k+min(2*k, w), w < 2*k
    digits = expected+3
    # Keep b past its first nontrivial digit, even if the six roots use less.
    bdigits = max(digits+valuation(n, q)+1, p*k+3)
    z = q**k*unit
    b = -principal_root(1+z**p, p, q, bdigits)
    assert valuation(1+b, q) == p*k-int(q == p)
    a = 1
    coords = [a, b, z]
    mid, quad = [], []
    for i, cur in enumerate(coords):
        left, right = coords[(i+1) % 3], coords[(i+2) % 3]
        mid.append(principal_root(cur*cur-left*right, n, q, digits))
        quad.append(principal_root(left*left+left*right+right*right, n, q, digits))
    u, wcoef, bcoef, ccoef = coefficients(n)
    value = (u*sum(mid[:2])+wcoef*sum(quad[:2])+bcoef*mid[2]+ccoef*quad[2]) % q**digits
    actual = digits if value == 0 else valuation(value, q)
    assert actual >= expected and (not exact or actual == expected)
    return exact


def six_line_support():
    """All directions at a split prime, with actual local multiplicities 1, 2, 3."""
    p, q, digits = 59, 709, 5
    modulus = q**digits
    generator = int(sp.primitive_root(q))
    group_size = (q-1)*q**(digits-1)
    rho = pow(generator, group_size//3, modulus)
    zeta = pow(generator, group_size//p, modulus)
    assert pow(rho, 3, modulus) == pow(zeta, p, modulus) == 1
    assert rho % q != 1 and zeta % q != 1
    directions = [(1, y) for y in range(p)]+[(0, 1), (0, 0)]
    tested = 0
    for x, y in directions:
        for multiplicity in (1, 2, 3):
            b = (rho*pow(zeta, y, modulus)+q**multiplicity) % modulus
            c = 1
            a = pow(rho, 2, modulus)*pow(zeta, x+y, modulus) % q
            target = (-pow(b, p, modulus)-1) % modulus
            for k in range(1, digits):
                step = q**k
                digit = ((target-pow(a, p, q*step)) % (q*step))//step
                a += step*(digit*pow(p*pow(a, p-1, q), -1, q) % q)
            assert pow(a, p, modulus) == target
            bp = pow(b, p, modulus)
            assert valuation((bp*bp+bp+1) % modulus, q) == multiplicity
            forms = (a*a+a*b+b*b, b*b+b*c+c*c, c*c+c*a+a*a,
                     a*a-b*c, b*b-c*a, c*c-a*b)
            lines = (x, y, -x-y, 2*x+y, y-x, -x-2*y)
            for form, line in zip(forms, lines):
                assert valuation(form % modulus, q) == (multiplicity if line % p == 0 else 0)
            g = sp.gcd(a+b+c, a*b+b*c+c*a)
            assert valuation(g, q) == (multiplicity if x == y == 0 else 0)
            tested += 1
    return tested


def main():
    assert 48*3**6 < 2**16 and 192*2**6+12*96 < 2**16
    assert 3**3 < 2**59
    assert 59**4 > 48*2**17 and 59**9 > 48*2**34
    assert 2**149 > (2**17*149**7)**2
    assert 2**(59**2) > (2**17*59**7)**2 and 139**3 < 20**5
    print(f"symbolic coefficients verified through order {jets()-1}")
    print(f"split-prime phase and multiplicity cases: {six_line_support()}")
    wild, tame, tame_exact = 0, 0, 0
    for p in (59, 61, 67):
        for d in (1, 2, 3):
            for k in (2*d+1, 2*d+2):
                for unit in (1, 2):
                    assert test_point(p, d, p, k, unit)
                    wild += 1
            for q in (2, 3, 5, 7, 709):
                for k in (1, 2, 3):
                    for unit in (1, q+1):
                        tame_exact += test_point(p, d, q, k, unit)
                        tame += 1
    print(f"wild exact valuations: {wild}")
    print(f"tame lower bounds: {tame}; predicted exact: {tame_exact}")


if __name__ == "__main__":
    main()

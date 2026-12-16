"""Exact polynomial, finite-field and ramified-place checks for (2)--(10)."""

from itertools import combinations
from math import prod

from sympy import Poly, ZZ, cyclotomic_poly, primerange, resultant, symbols


x = symbols("x")
q = Poly(x**2 + x + 1, x, domain=ZZ)


def forms(p):
    nu = 1 if p % 6 == 5 else 2
    f = Poly((x + 1)**p - x**p - 1, x, domain=ZZ)
    b = f.exquo(Poly(p*x*(x + 1), x, domain=ZZ))
    v = b.exquo(q**nu)
    assert v.rem(q).as_expr() == (1 if nu == 1 else (p - 1)//6)
    assert v.gcd(v.diff()).degree() == 0
    return b, v


def evaluate(form, a, b, modulus):
    total = 0
    for (i,), coeff in form.terms():
        total += int(coeff) * pow(a, i, modulus) * pow(b, form.degree() - i, modulus)
    return total % modulus


def vp(a, p):
    assert a
    n = 0
    while a % p == 0:
        a //= p
        n += 1
    return n


def local_depth(poly, phi, p):
    # x = 1 + (xi - 1); basis sizes are distinct modulo p-1.
    coefficients = poly.rem(phi).shift(1).terms()
    return min((p-1)*vp(int(coef), p) + degree for (degree,), coef in coefficients if coef)


def ramified(p, h, v):
    e = p - 1
    c = p**h
    a, b = 1, -1 - p**(p*h - 1)
    d = a + b + c
    # The chosen triple meets the asserted local precision.
    assert vp(a**p + b**p + c**p, p) > p*h
    modulus = p**(2*h)
    for form in (q, v):
        degree = form.degree()
        values = [evaluate(form, u, w, modulus) for u, w in [(b, c), (a, c), (a, b)]]
        assert values == [(1 + t*degree*c//2) % modulus for t in [-1, 1, 0]]
    phi = Poly(cyclotomic_poly(p, x), x)
    phase = Poly(x**4, x)
    principal = Poly(prod(d - (1-x)*i for i in (a, b, c)), x)
    conjugate = Poly(prod(d - (1-x**(p-1))*i for i in (a, b, c)), x)
    denominator = (phase * conjugate).rem(phi)
    difference = (principal - denominator).rem(phi)

    depth = local_depth(denominator, phi, p)
    assert local_depth(difference, phi, p) - depth == 2*e*h - 1
    error = Poly(a*b*(1-x), x)*difference - Poly(d*d*(1+x), x)*denominator
    assert error.rem(phi).is_zero or local_depth(error, phi, p) >= 2*e*h + 1 + depth


def first_case_product(p, k, cubic):
    # Check the exact normalized product and its digit for each valuation pattern.
    # These auxiliary integers test (12) without assuming an integer Fermat point.
    a, b, d = 1, 1, p**k
    if cubic:
        rho = next(t for t in range(2, p) if (t*t+t+1) % p == 0)
        b = pow(rho, p**(k+1), p**(k+1)) + p**(k//2)
    c = d-a-b
    s2 = a*b+b*c+c*a
    s = vp(s2, p)
    assert s == (k//2 if cubic else 0)
    phi = Poly(cyclotomic_poly(p, x), x)
    principal = Poly(prod(d-(1-x)*t for t in (a, b, c)), x)
    conjugate = Poly(prod(d-(1-x**(p-1))*t for t in (a, b, c)), x)
    denominator = (Poly(-x**3, x)*conjugate).rem(phi)
    difference = (principal-denominator).rem(phi)
    depth = local_depth(denominator, phi, p)
    predicted = (p-1)*(k+s)-1
    assert local_depth(difference, phi, p)-depth == predicted
    error = Poly((1-x)*a*b*c, x)*difference + Poly(d*s2*(1+x), x)*denominator
    assert error.rem(phi).is_zero or local_depth(error, phi, p) >= depth+predicted+2


def hensel(root, ell, precision, function, derivative):
    modulus = ell
    assert function(root) % ell == 0
    inverse = pow(derivative(root), -1, ell)
    for _ in range(1, precision):
        digit = -(function(root)//modulus)*inverse % ell
        root += digit*modulus
        modulus *= ell
        assert function(root) % modulus == 0
    return root


def irregular_examples():
    p = 37
    _, v = forms(p)
    examples = [
        (6143, (1492, 4652, 3642), (35, 64, 1), (p, 1, 1), 3338, 1203, 34),
        (8363, (6435, 1929, 4289), (78, 47, 1), (1, 1, 1), 1517, 3271, 24),
        (17317, (4960, 11889, 2536), (98, 264, 1), (1, 1, p), 12428, 9704, 13),
    ]
    for ell, coords, roots, gamma, mark, derivative, symbol in examples:
        a, b, c = coords
        ratio = a*pow(b, -1, ell) % ell
        assert vp(ell-1, p) == 1
        assert int(v.diff().eval(ratio)) % ell == derivative
        assert (ratio**2+ratio+1) % ell
        marks = [(1-sum(coords)*pow(t, -1, ell)) % ell for t in coords]
        assert [pow(r, p, ell) == 1 for r in marks] == [False, False, True]
        assert marks[-1] == mark
        eta = prod(pow(1-pow(mark, j, ell), pow(j, -2, p), ell) for j in range(1, p)) % ell
        assert pow(eta, (ell-1)//p, ell) == pow(mark, symbol, ell)
        for w in [1, 2, 4]:
            precision = w+1
            modulus = ell**precision
            alpha = hensel(ratio, ell, precision, lambda t: int(v.eval(t)), lambda t: derivative)
            a1 = b*(alpha + ell**w) % modulus
            c1 = hensel(c, ell, precision, lambda t: a1**p+b**p+t**p, lambda t: p*t**(p-1))
            assert vp(evaluate(v, a1, b, modulus), ell) == w
            for root, g, side in zip(roots, gamma, [b+c1, a1+c1, a1+b]):
                hensel(root, ell, precision, lambda t: t**p-g*side, lambda t: p*t**(p-1))


def overlap_bound(p):
    phi = Poly(cyclotomic_poly(p, x), x)
    bound = 1
    for j in range(2, p):
        numerator = sum(sign * Poly(1-x**k, x).pow(p) for sign, k in [
            (1, j), (1, (1-j) % p), (-1, 1)
        ]).rem(phi)
        norm = abs(int(resultant(phi.as_expr(), numerator.as_expr(), x)))
        assert norm
        bound *= norm
    return bound


def finite_points(p, b_form, v_form, bound):
    counts = [0, 0, 0, 0]  # normalized points, marked rows, noncubic rows, overlaps
    for ell in primerange(p + 1, 1500):
        if (ell - 1) % p:
            continue
        roots = {}
        for c in range(1, ell):
            roots.setdefault(pow(c, p, ell), []).append(c)
        b_values = [int(b_form.eval(i)) % ell for i in range(ell)]
        v_values = [int(v_form.eval(i)) % ell for i in range(ell)]
        for a in range(1, ell):
            for c in roots.get((-1-pow(a, p, ell)) % ell, ()):
                d = (a+1+c) % ell
                if not d:
                    continue
                counts[0] += 1
                coords = [a, 1, c]
                marks = []
                cubic_rows = 0
                for i, coord in enumerate(coords):
                    ratio = coords[(i+1) % 3]*pow(coords[(i+2) % 3], -1, ell) % ell
                    marked = b_values[ratio] == 0
                    r = (1-d*pow(coord, -1, ell)) % ell
                    assert marked == (r != 1 and pow(r, p, ell) == 1)
                    if not marked:
                        continue
                    cubic = (ratio**2+ratio+1) % ell == 0
                    assert cubic != (v_values[ratio] == 0)
                    assert not cubic or (ell-1) % (3*p) == 0
                    cubic_rows += cubic
                    marks.append(i)
                    counts[1] += 1
                    counts[2] += not cubic
                assert cubic_rows <= 1
                for _ in combinations(marks, 2):
                    assert bound % ell == 0
                    counts[3] += 1
    return counts


if __name__ == "__main__":
    totals = [0, 0, 0, 0]
    for p in [5, 7, 11, 13, 17, 19]:
        b, v = forms(p)
        for h in [1, 2, 4]:
            ramified(p, h, v)
        for k in [2, 4]:
            first_case_product(p, k, False)
            if p % 6 == 1:
                first_case_product(p, k, True)
        counts = finite_points(p, b, v, overlap_bound(p))
        totals = [a+b for a, b in zip(totals, counts)]
        print(p, counts)
    assert all(totals)
    print("totals (points, marked rows, noncubic rows, overlapping pairs)", totals)
    irregular_examples()
    print("p=37: three marked branches, their characters and nine Hensel lifts verified")

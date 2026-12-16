"""Independent integer checks for the dyadic Newton polygons and interval moments."""

from fractions import Fraction
from math import comb, factorial, isqrt

from flint import fmpz_poly as Poly
from sympy import primerange


def valuation_two(value):
    value = abs(int(value))
    assert value
    return (value & -value).bit_length() - 1


def lower_hull(poly):
    points = [(i, valuation_two(a)) for i, a in enumerate(poly.coeffs()) if a]
    hull = []
    for x, y in points:
        while len(hull) >= 2:
            u, v = hull[-2]
            i, j = hull[-1]
            if (j-v)*(x-i) < (y-j)*(i-u):
                break
            hull.pop()
        hull.append((x, y))
    return hull, points


def expected_roots(n):
    m = n-1
    r = m.bit_length()-1
    roots = [Fraction(1)]*((1 << (r+1))-1-m)
    for j in range(r):
        if m & (1 << j):
            width = 1 << (j+1)
            roots.extend([Fraction(width-1, width)]*width)
    return sorted(roots+[Fraction(0)]+[-s for s in roots], reverse=True)


def check_polygons():
    z = Poly([0, 1])
    field = 1+z+z*z
    deriv = field
    for n in range(2, 257):
        deriv = field*(z*deriv.derivative()-(n-1)*deriv)
        if n % 2:
            continue
        h, rem = divmod(deriv, z**3-1)
        assert not rem and h.degree() == 2*n-3
        hull, points = lower_hull(h)
        actual = []
        for (x, y), (u, v) in zip(hull, hull[1:]):
            width = u-x
            actual.extend([Fraction(y-v, width)]*width)
            on_edge = [i-x for i, a in points
                       if x <= i <= u and (a-y)*width == (v-y)*(i-x)]
            # The binary face polynomial after stripping its initial monomial
            # is (1+X)**width. Lucas' formula gives its odd coefficients.
            assert on_edge == [i for i in range(width+1) if i & width == i]
        assert actual == expected_roots(n)
        if n <= 40:
            a, b, c = [z**k*Poly(h.coeffs()[k::3])(z**3) for k in range(3)]
            conjugate_product = a*a+b*b+c*c-a*b-a*c-b*c
            norm = h.resultant(conjugate_product)
            e = len(actual)
            # Sorted in decreasing order. In the double sum, the later
            # entry of a pair gives its minimum, including tied entries.
            minimum_sum = sum((2*i+1)*s for i, s in enumerate(actual))
            assert valuation_two(norm) == 4*e*valuation_two(factorial(n-1))+2*minimum_sum
    print("128 even orders through 256: all faces, multiplicities and residues")
    print("20 integer resultant norms through order 40: exact dyadic valuations")


def check_cumulant_series():
    for n in range(2, 35, 2):
        m = n-1
        # Compute the cumulant coefficients from Stirling's recurrence.
        stirling = [1]+[0]*n
        for k in range(1, n+1):
            for j in range(k, 0, -1):
                stirling[j] = j*stirling[j]+stirling[j-1]
            stirling[0] = 0
        exact = [Fraction((-1)**h*2**(m-h)*factorial(h)*stirling[h+1], factorial(m))
                 for h in range(m+1)]
        # Independently expand b(y)**(-m-1) by its logarithmic derivative.
        b = [Fraction((-2)**i, i+1) for i in range(m+1)]
        a = [Fraction(1)]
        for k in range(1, m+1):
            a.append(sum((-m*i-k)*b[i]*a[k-i] for i in range(1, k+1))/k)
        series = [sum(2**i*a[i]*(-1)**(m-i)*comb(2*(m-i)-h, m-i-h)
                      for i in range(m-h+1)) for h in range(m+1)]
        assert exact == series
        # At rho=0 the predicted factorization is over the binary residue field.
        width = (1 << m.bit_length())-1-m
        shift = m-width
        assert all(v.denominator % 2 for v in exact)
        assert [i for i, v in enumerate(exact) if v.numerator % 2] == [
            shift+j for j in range(width+1) if j & width == j]
    print("17 cumulant polynomials through order 34: independent rational series identities")


def check_intervals():
    count = 0
    for p in primerange(7, 1000):
        d, h = p//6, p//3
        weights = [pow(a, -2, p) for a in range(1, h+1)]
        values = [1]*h
        first = None
        four_power = 1
        for j in range(1, (p-1)//2):
            four_power = four_power*4 % p
            values = [v*w % p for v, w in zip(values, weights)]
            moment = sum(values) % p
            assert sum(values[:d]) % p == (1+four_power)*moment % p
            if moment and first is None:
                first = j
            count += 1
        assert first is not None and first <= isqrt(2*d-1)
    print(f"{count} even-order halving identities and first nonzero bounds for primes 7..997")
    p = 205129
    weights = [pow(a, -2, p) for a in range(1, p//3+1)]
    assert (sum(weights) % p, sum(w*w for w in weights) % p) == (0, 111177)
    print("p=205129: first nonzero index 2, S_4=111177")


def check_shift_argument():
    # Search interval lengths independently of floor(p/6) to include nontrivial
    # zero prefixes, such as p=41, d=4.
    nontrivial = 0
    for p in primerange(7, 160):
        for d in range(1, (p-1)//2):
            weights = [pow(a, -2, p) for a in range(1, d+1)]
            values = weights[:]
            L = 0
            while not sum(values) % p:
                L += 1
                values = [v*w % p for v, w in zip(values, weights)]
            if 2*d+1+L >= p or L == 0:
                continue
            assert (L+1)**2 <= 2*d-1
            nontrivial += 1
    print(f"{nontrivial} independent interval examples with a positive zero prefix")


if __name__ == "__main__":
    check_cumulant_series()
    check_polygons()
    check_intervals()
    check_shift_argument()

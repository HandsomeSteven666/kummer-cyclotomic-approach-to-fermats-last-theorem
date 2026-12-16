"""Exact local checks for the three rational radicals -a_i/(a_j+a_k)."""

from fractions import Fraction
from itertools import product

from sympy import Matrix, symbols, simplify


def ord3_unit(x):
    assert x
    h = 0
    while x % 3 == 0:
        x //= 3
        h += 1
    return h, x


def cubic_class_at_three(x):
    a, u = ord3_unit(x.numerator)
    b, v = ord3_unit(x.denominator)
    residue = u * pow(v, -1, 9) % 9
    logs = {r: i for i in range(3) for r in (pow(4, i, 9), -pow(4, i, 9) % 9)}
    return (a-b) % 3, logs[residue]


def radicals(coords):
    return [Fraction(-a, sum(coords)-a) for a in coords]


def check_wild(p):
    units = (1, 2, 4, 5, 7, 8)
    for values in product(units, repeat=3):
        if sum(pow(a, p, 9) for a in values) % 9:
            continue
        target = 7 if p % 3 == 2 else 1
        for d in radicals(values):
            assert (d.numerator * pow(d.denominator, -1, 9)) % 9 == target

    # Choose two local coordinates and solve for the remaining unit to
    # three digits beyond the known order of the sum of the two units.
    for h, a0, b in product((1, 2, 3), units, units):
        modulus = 3**(p*h+3)
        a = 3**h * a0
        c = pow((-a**p - b**p) % modulus,
                pow(p, -1, 2*(modulus//3)), modulus)
        assert (a**p+b**p+c**p) % modulus == 0
        assert ord3_unit(b+c)[0] == p*h
        d = radicals((a, b, c))
        classes = list(map(cubic_class_at_three, d))
        assert classes[0][0] == (1-p)*h % 3
        if h == 1:
            assert set(classes[1:]) == {(0, 1), (0, 2)}
        else:
            assert classes[1:] == [(0, 0), (0, 0)]
        if p % 3 == 1:
            assert classes[0] == cubic_class_at_three(Fraction(p))


def check_other_primes():
    for p, ell in product((5, 7, 11), (2, 5, 7, 13, 19, 31)):
        for (a, b, c) in product(range(ell), repeat=3):
            coords = (a, b, c)
            if sum(x != 0 for x in coords) < 2:
                continue
            if sum(pow(x, p, ell) for x in coords) % ell:
                continue
            g, n, h = a+b+c, a*b*c, a*b+b*c+c*a
            if n % ell == 0:
                for x in coords:
                    if x == 0:
                        continue
                    base = -x * pow(g-x, -1, ell) % ell
                    assert pow(base, p, ell) == 1
            elif g % ell == 0:
                assert all(-x*pow(g-x, -1, ell) % ell == 1 for x in coords)
            elif h % ell == 0:
                assert all((-x*n - x**3*(g-x)) % ell == 0 for x in coords)


if __name__ == "__main__":
    a, b, c = symbols("a b c")
    h = a*b+b*c+c*a
    assert simplify(-a*(a*b*c) - a**3*(b+c) + a*a*h) == 0
    assert Matrix([[-1,1,1],[1,-1,1],[1,1,-1]]).det() == 4
    for p in (5, 7, 11, 13, 17, 19):
        check_wild(p)
    check_other_primes()
    print("Verified side sums, mixed signs, cases at 3, and the marked tame primes.")

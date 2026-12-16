"""Exact examples for the norm identities, the finite-field degrees and the descent."""

from itertools import product
from math import gcd, lcm
import warnings

from sympy import Poly, Rational, n_order, primerange, resultant, symbols
from sympy.utilities.exceptions import SymPyDeprecationWarning


T = symbols("T")


def chi12(degree):
    return 1 if degree % 12 in (1, 11) else -1


def test_relative_norms():
    checks = 0
    for prime in (5, 7, 11, 13):
        for level in range(3):
            old_degree = prime**level
            new_degree = old_degree * prime
            for scale in (Rational(-2, 3), Rational(1), Rational(2)):
                old_root = 3 * scale**2
                difference = 3**((old_degree + 1) // 2) * scale**old_degree
                assert difference**2 == 3 * old_root**old_degree
                power, remainder = divmod((1 - new_degree) // 2, prime)
                polynomial = T**prime - old_root
                values = []
                for sign in (-1, 1):
                    term = sign * chi12(new_degree) * difference * old_root**power
                    value = resultant(polynomial, 1 + T + term * T**remainder, T)
                    expected = 1 + old_root + sign * chi12(old_degree) * difference * old_root**((1-old_degree)//2)
                    assert value == expected
                    values.append(value)
                    checks += 1
                assert values[0] * values[1] == 1 - old_root + old_root**2
    return checks


def p_valuation(integer, prime):
    assert integer > 0
    count = 0
    while integer % prime == 0:
        count += 1
        integer //= prime
    return count


def test_residue_degrees():
    checks = 0
    for prime in (5, 7):
        for q in primerange(7, 145):
            if q == prime:
                continue
            for level in (1, 2):
                degrees = []
                depths = []
                for base in (2, 3):
                    order = int(n_order(base, q))
                    if order % prime == 0:
                        depths.append(p_valuation((q-1)//order, prime))
                    factors = Poly(T**(prime**level)-base, T, modulus=q).factor_list()[1]
                    degrees.append([poly.degree() for poly, _ in factors])
                # Two finite-field factors of degrees a,b meet over degree lcm(a,b).
                joint = [lcm(a, b) for a, b in product(*degrees)]
                predicted = prime**max(0, level-min(depths)) if depths else 1
                assert min(joint) == gcd(*joint) == predicted
                checks += 1
    return checks


def test_descent_and_normalization():
    checks = 0
    for a in range(-35, 36):
        for b in range(-35, 36):
            c = -a-b
            if 0 in (a, b, c) or len({a, b, c}) < 3 or gcd(a, b) != 1:
                continue
            v = a*a+a*b+b*b
            first, second, third = b-c, c-a, a-b
            if a*b*c % 3 != 0:
                assert gcd(first, second) == 3
                assert sum(delta % 9 == 0 for delta in (first, second, third)) == 1
                u, w, other = first//3, second//3, third//3
                assert v - (u*u-u*w+w*w) == 2*other**2 > 0
            if a*b > 0:
                assert v-(a*a-a*b+b*b) == 2*a*b > 0
            r = Rational(b, a)
            x, y = (1-r)**2/3, (2+r)**2/3
            target = Rational(v, 3*a*a)
            assert x*y == (1-target)**2
            checks += 1
    return checks


if __name__ == "__main__":
    warnings.filterwarnings("ignore", category=SymPyDeprecationWarning)
    print("Exact relative resultants:", test_relative_norms())
    print("Simultaneous residue degrees from polynomial factors:", test_residue_degrees())
    print("Primitive signed triples for the descent identities:", test_descent_and_normalization())

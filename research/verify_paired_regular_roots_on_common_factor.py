"""Finite local models, weight differences, and the explicit interpolation margins."""

from fractions import Fraction
from math import log
from sympy import nextprime, primitive_root


def hensel(value, target, p, ell, depth):
    modulus = ell
    for _ in range(1, depth):
        next_modulus = modulus * ell
        correction = ((target - pow(value, p, next_modulus)) // modulus
                      * pow(p * pow(value, p - 1, ell), -1, ell)) % ell
        value += modulus * correction
        modulus = next_modulus
    assert pow(value, p, modulus) == target % modulus
    return value


def circle_product(t, xi, k, p, modulus):
    result = 1
    for i in range(1, p):
        exponent = pow(i, k - 1, p)
        result = result * pow(1 + t * pow(xi, i, modulus), exponent, modulus) % modulus
    return result


def local_models(p, ell):
    depth = 5
    modulus = ell**depth
    generator = int(primitive_root(ell))
    generator = pow(generator, ell**(depth - 1), modulus)
    xi = pow(generator, (ell - 1) // p, modulus)
    alpha0 = pow(generator, (ell - 1) // 3, modulus)
    counts = [0, 0, 0]
    for alpha in (alpha0, alpha0**2 % modulus):
        eta = pow(alpha, (2 * pow(p, -1, 3)) % 3, modulus)
        b0 = (pow(alpha, -(p - 1)//2, modulus) * (1 + pow(alpha, p, modulus))
              * pow(1 + alpha, -1, modulus)) % modulus
        for k in range(2, p - 2, 2):
            lhs = circle_product(alpha, xi, k, p, modulus)
            lhs *= circle_product(alpha**2 % modulus, xi, k, p, modulus)
            assert lhs % modulus == pow(b0, p, modulus)
        for e in (1, 2, 3):
            t = (alpha + ell**e) % modulus
            quadratic = t*t + t + 1
            assert quadratic % ell**e == 0 and quadratic % ell**(e+1) != 0
            for i in range(p):
                y0 = alpha**2 * pow(xi, i, modulus) % modulus
                y = hensel(y0 % ell, -1 - pow(t, p, modulus), p, ell, depth)
                if i:
                    assert (t + y + 1) % ell
                    counts[0] += 1
                    continue
                assert (t + y + 1) % ell**e == 0
                root_ratio = (t + y) * pow(1 + y, -1, modulus) % modulus
                for phase in range(p):
                    marked_root = hensel(eta * pow(xi, phase, ell) % ell, root_ratio,
                                         p, ell, depth)
                    assert ((marked_root**2 + marked_root + 1) % ell == 0) == (phase == 0)
                    if phase == 0:
                        assert (marked_root**2 + marked_root + 1) % ell**e == 0
                        counts[1] += 1
                        continue
                    mark = marked_root * pow(eta, -1, ell) % ell
                    assert mark == pow(xi, phase, ell)
                    for k in range(4, p - 2, 2):
                        for ratio in (y, t * pow(y, -1, modulus) % modulus):
                            target = (circle_product(t, xi, k, p, modulus)
                                      * circle_product(ratio, xi, k, p, modulus)) % modulus
                            for j in range(p):
                                root = hensel(b0 * pow(xi, j, ell) % ell,
                                              target, p, ell, depth)
                                assert root % ell**e == b0 * pow(xi, j, ell**e) % ell**e
                                counts[2] += 1
    return counts


def weight_differences(p):
    for k in range(2, p - 2, 2):
        vector = [pow(i, k - 1, p) for i in range(p)]
        for length in (1, 2):
            vector = [(value - vector[i - 1]) % p for i, value in enumerate(vector)]
            assert (len(set(vector)) == 1) == (k == 2)
            if k > 2:
                degree = k - 1 - length
                tail = vector
                for _ in range(degree):
                    tail = [(value - tail[i-1]) % p for i, value in enumerate(tail)]
                assert len(set(tail)) == 1 and tail[0] != 0


def carry_at_rational_ratios(p, ell):
    """Check exact reciprocal carries and the odd eigenvalue at both cube roots."""
    generator = int(primitive_root(ell))
    u = int(primitive_root(p))
    alpha = pow(generator, (ell-1)//3, ell)
    xi = pow(generator, (ell-1)//p, ell)
    h = (p-1)//2
    for k in range(2, p-2, 2):
        e = [pow(i, k-1, p) for i in range(p)]
        nu = pow(u, 1-k, p)
        diff = [nu*e[i] - e[i*pow(u, -1, p) % p] for i in range(p)]
        assert all(value % p == 0 for value in diff)
        coeff = [value // p for value in diff]
        shift = sum(i*coeff[i] for i in range(p)) * pow(nu-u, -1, p) % p
        kappa = pow(xi, shift, ell)

        def carry(ratio):
            value = 1
            for i in range(1, p):
                value = value * pow(1+ratio*pow(xi, i, ell), coeff[i], ell) % ell
            return value

        for ratio in range(2, ell-1):
            if (1+pow(ratio, p, ell)) % ell == 0:
                continue
            inverse = pow(ratio, -1, ell)
            factor = (pow(ratio, -h, ell) * (1+pow(ratio, p, ell))
                      * pow(1+ratio, -1, ell)) % ell
            assert carry(ratio)*carry(inverse) % ell == (
                pow(kappa, nu-u, ell)*pow(factor, nu-1, ell)) % ell
            assert (circle_product(ratio, xi, k, p, ell)
                    * circle_product(inverse, xi, k, p, ell)) % ell == pow(factor, p, ell)
            if ratio in (alpha, alpha**2 % ell):
                assert factor == 1
        for a in range(p):
            for b in range(p):
                assert (2*shift-b+a+shift+b-a) % p == 3*shift % p


def size_margins(p):
    s = int(((p - 1) * log(2.5) / log(p) - 20) // 5)
    b = (5*s + 2) // 4
    c = (5*s + 11) // 2
    assert 4*b + 13 <= 5*s + 15 and 2*c + 7 <= 5*s + 18
    for weights in (0, b):
        for generators in ((1, 2) if weights == 0 else (2,)):
            degree = p**(weights + generators)
            length = p**(b+6)
            mean = (p-1) * (generators + weights * (p-1)) // 2
            cols = degree * (length+1-mean)
            retained = cols - (cols+p**(b+3)-1) // p**(b+3)
            assert Fraction(degree*(length+1), retained) < 1+Fraction(3, p**(b+3))
    degree = p**(c+2)
    mean = (p-1) * (2+c*(p-1)) // 2
    retained = 19 * (degree * (p**3 + 1 - mean)) // 20
    assert Fraction(degree*(p**3+1), retained) < Fraction(9, 8)
    return s, b, c


if __name__ == '__main__':
    for p, ell in ((5, 31), (7, 43), (11, 67), (13, 79), (17, 103)):
        weight_differences(p)
        carry_at_rational_ratios(p, ell)
        print(p, ell, local_models(p, ell))
    for start in (10000, 10020, 13700, 19300, 25500):
        p = int(nextprime(start))
        print(p, size_margins(p))

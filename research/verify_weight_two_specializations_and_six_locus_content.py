"""Check normalized Fermat-curve functions in finite rings, and their integer content."""

from itertools import product
from fractions import Fraction
from math import gcd, prod

from sympy import isprime, primitive_root

from verify_paired_regular_roots_on_common_factor import hensel


def polynomial_root(x, z, xi, p, modulus):
    # The symmetric polynomial b(x,z)/p, without adjoining a further radical.
    result = 0
    for a in range(p):
        coefficient = (-1)**a * pow(xi, -a*(a+1)//2, modulus)
        factors = prod(z - pow(xi, j, modulus) for j in range(1, p-a))
        result += coefficient * pow(x, a, modulus) * (factors % modulus)
    return result * pow(p, -1, modulus) % modulus


def fermat_factor(x, xi, p, modulus):
    return prod(pow(1 - x*pow(xi, i, modulus), i, modulus)
                for i in range(1, p)) % modulus


def reciprocal(x, p, modulus):
    h = (p-1)//2
    return ((-1)**h * pow(x, -h, modulus)
            * sum(pow(x, i, modulus) for i in range(p))) % modulus


def normalized_centre(x, xi, p, modulus):
    h = (p-1)//2
    v = int(primitive_root(p))
    inv_v = pow(v, -1, p)
    conjugate = pow(xi, inv_v, modulus)

    def initial(root):
        value = fermat_factor(x, root, p, modulus)
        if x == 1:
            value = value * pow((-1)**h * p, -h, modulus) % modulus
        assert pow(value, p, modulus) == fermat_factor(x, root, p, modulus)
        return value

    base, other = initial(xi), initial(conjugate)
    carry = prod(pow(1 - x*pow(xi, i, modulus), v*i//p, modulus)
                 for i in range(1, p)) % modulus
    indices = [s for s in range(p)
               if pow(base*pow(xi, s, modulus), v, modulus)
               == carry * other * pow(conjugate, s, modulus) % modulus]
    assert len(indices) == 1
    return base * pow(xi, indices[0], modulus) % modulus


def finite_centres(p, ell):
    depth = 8
    modulus = ell**depth
    g = int(primitive_root(ell))
    xi = hensel(pow(g, (ell-1)//p, ell), 1, p, ell, depth)
    beta = next(n for n in range(1, ell) if pow(n, p, ell) == 2)
    alpha = hensel(pow(g, (ell-1)//3, ell), 1, 3, ell, depth)
    d = normalized_centre(1, xi, p, modulus)
    d1 = normalized_centre(-1, xi, p, modulus)
    g2 = (-1)**((p-1)//2) * p
    kappa = d*d * pow(g2, -1, modulus) % modulus

    def functions(t, z):
        s = t * pow(z, -1, modulus) % modulus
        h0 = polynomial_root(-t, z, xi, p, modulus)
        f = d*h0 % modulus
        j = (g2*h0 * polynomial_root(s, pow(z, -1, modulus), xi, p, modulus)
             * pow(reciprocal(z, p, modulus), -1, modulus)) % modulus
        return f, j

    counts = [0, 0, 0]
    for e in (1, 2, 3):
        t = ell**e
        z = hensel(1, 1 + pow(t, p, modulus), p, ell, depth)
        f, j = functions(t, z)
        assert (f*pow(d, -1, modulus)-1) % ell**(e+1) == (
            -t*pow(1-xi, -1, modulus)) % ell**(e+1)
        assert (j-1) % ell**(2*e+1) == t*t*pow(1-xi*xi, -1, modulus) % ell**(2*e+1)
        counts[0] += 2

        t = 1 + ell**e
        for i in range(p):
            z = hensel(beta * pow(xi, i, ell) % ell, 1 + pow(t, p, modulus), p, ell, depth)
            s = t * pow(z, -1, modulus) % modulus
            f, j = functions(t, z)
            assert (f*j - d1*d1*kappa*reciprocal(s, p, modulus)) % ell**e == 0
            counts[1] += 1

        for root in (alpha, alpha*alpha % modulus):
            t = root + ell**e
            z = hensel(-root*root % ell, 1 + pow(t, p, modulus), p, ell, depth)
            f, j = functions(t, z)
            assert (f-kappa) % ell**e == (j-kappa) % ell**e == 0
            counts[2] += 2
    return counts


def multiply(left, right):
    result = [0] * (len(left)+len(right)-1)
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            result[i+j] += x*y
    return result


def tame_odd(value, p):
    value = abs(value)
    for q in (2, p):
        while value and value % q == 0:
            value //= q
    return value


def integer_content(p):
    count = 0
    for a, b, c in product(range(-4, 5), repeat=3):
        if not a*b*c*(a-b)*(b-c)*(a-c):
            continue
        pi = multiply(multiply([b, c], [c, a]), [a, b])
        square = multiply(pi, pi)
        coeff = [x-y for x, y in zip(square, square[::-1])]
        while len(coeff) >= p:
            highest = coeff.pop()
            for i in range(len(coeff)-p+1, len(coeff)):
                coeff[i] -= highest
        observed = tame_odd(gcd(*coeff), p)
        symmetric = (a+b+c)*(a*b+b*c+c*a) - 3*a*b*c
        expected = tame_odd((a-b)*(a-c)*(b-c)*gcd(2*a*b*c, symmetric), p)
        assert observed == expected
        count += 1
    return count


def reduced_monomials(p):
    weights = [(i, i**3 % p) for i in range(1, p)]
    for r, s in product(range(p), repeat=2):
        values = [r*i+s*j for i, j in weights]
        reduced = [n % p for n in values]
        assert all(x+y in (0, p) for x, y in zip(reduced, reversed(reduced)))
        assert sum(reduced) % p == 0 and sum(reduced)//p <= (p-1)//2
        if not (r or s):
            continue
        assert any(reduced)
    if p >= 37:
        length = 100*p
        for degree, width, bound in ((p*p, (p-1)//2, Fraction(135, 100)),
                                     (p*p, 5*(p-1)//2, Fraction(2)),
                                     (p, (p-1)//2, Fraction(135, 100))):
            order = 3 * degree * (length + 1 - width) // 4
            assert Fraction(degree * (length+1), order) < bound
        assert 90*p*p*(102*p**3) + 1 < 12000*p**5


if __name__ == "__main__":
    total = [0, 0, 0]
    contents = 0
    for p in (5, 7, 11, 13, 17):
        count = 0
        for ell in range(1+3*p, 300_000, 3*p):
            if isprime(ell) and pow(2, (ell-1)//p, ell) == 1:
                result = finite_centres(p, ell)
                total = [a+b for a, b in zip(total, result)]
                count += 1
                if count == 2:
                    break
        assert count == 2
        contents += integer_content(p)
    print(f"Tangent coefficients: {total[0]}; diagonal specializations: {total[1]}; "
          f"cubic specializations: {total[2]}; integral contents: {contents}.")
    indices = (5, 7, 11, 13, 17, 37, 41, 59, 67)
    for p in indices:
        reduced_monomials(p)
    print(f"Reduced two-root monomials: {sum(p*p for p in indices)}.")

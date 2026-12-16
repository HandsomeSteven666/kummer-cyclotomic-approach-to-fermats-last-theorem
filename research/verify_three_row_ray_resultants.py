"""Finite checks of the signed specialization, relative resultants and thresholds."""

from fractions import Fraction
from math import factorial, gcd, isqrt, log

from sympy import Poly, cyclotomic_poly, resultant, symbols


def prime(n):
    return n >= 2 and all(n % x for x in range(2, isqrt(n) + 1))


def split_example(p):
    """Evaluate all conjugates, at one compatible actual residue of X^p=2."""
    for q in range(2 * p + 1, 1000 * p, p):
        if not prime(q):
            continue
        r = next((r for r in range(2, q) if pow(r, p, q) == 2), None)
        if r is None:
            continue
        modulus = q * q
        r += q * (((2 - r ** p) // q) * pow(p * pow(r, p - 1, q), -1, q) % q)
        z = next(pow(k, q * (q - 1) // p, modulus) for k in range(2, q)
                 if pow(k, q * (q - 1) // p, q) != 1)
        for i in range(1, p):
            xi = pow(z, i, modulus)
            def g(u, v):
                return (u + xi * v) * pow(xi * u + v, -1, modulus) % modulus
            unmatched = (1 - xi * r) * pow(xi - r, -1, modulus) % modulus
            assert g(1, 1) == 1 and g(1, -r) == unmatched
            assert g(-r, 1) * unmatched % modulus == 1
            assert pow(r, p, modulus) == 2
        return q
    raise AssertionError("No split test prime in this search range")


def nested_resultants(p):
    """Use the differences (2,-1) to make the root-unit correction common at 2 and 3."""
    x, t = symbols("x t")
    phi = cyclotomic_poly(p, x)
    numerator = (1 - x * t) ** 4 * (1 - x ** (p - 2) * t) ** 2
    denominator = (1 - x ** (p - 1) * t) ** 4 * (1 - x ** 2 * t) ** 2
    inner_polynomial = Poly(numerator - denominator, t)
    reduced = sum(Poly(coeff, x).rem(Poly(phi, x)).as_expr() * t ** deg[0]
                  for deg, coeff in inner_polynomial.terms())
    # t=2 satisfies t^p=2 (mod 6), and the selected signs give both specializations.
    content = int(Poly(reduced.subs(t, 2), x).content())
    assert gcd(content, 2 ** p - 2) % 6 == 0
    # Reduce coefficients modulo Phi_p after each step to keep the exact elimination small.
    inner = resultant(t ** p - 2, reduced, t)
    inner = Poly(inner, x).rem(Poly(phi, x)).as_expr()
    absolute = abs(int(resultant(phi, inner, x)))
    assert absolute and absolute % (6 ** (p - 1)) == 0
    return absolute.bit_length()


def hasse_ray_top():
    """Compare the Hasse coefficient with the exact finite character component."""
    p, q, r, z, weight = 13, 809173, 88709, 555423, 3
    assert isqrt(q) > p and prime(q) and pow(r, p, q) == 2
    assert pow(z, p, q) == 1 and z != 1 and (q - 1) % p ** 3 != 0
    residues = {pow(z, i, q): i for i in range(p)}
    phases = [residues[pow((1 - r * pow(z, i, q)) % q, (q - 1) // p, q)] for i in range(p)]
    coeff = -sum(phases[i] * pow(i, -weight, p) for i in range(1, p)) % p
    assert coeff == 11
    modulus = p ** 2
    hq = next(pow(k, (q - 1) // modulus, q) for k in range(2, q)
              if pow(k, (q - 1) // p, q) != 1)
    logs = {pow(hq, i, q): i for i in range(modulus)}
    projected_coeff = 0
    for i in range(1, p):
        u = (1 - pow(z, i, q) * r) * pow(pow(z, i, q) - r, -1, q) % q
        head = residues[pow(u, (q - 1) // p, q)]
        assert (head - phases[i] + phases[-i] + i * ((q - 1) // p)) % p == 0
        li = logs[pow(u, (q - 1) // modulus, q)]
        teich = pow(i, p, modulus)
        projected_coeff += li * pow(teich, -weight, modulus)
    projected_coeff = projected_coeff * pow(p - 1, -1, modulus) % modulus
    assert gcd(projected_coeff, p) == 1
    assert projected_coeff * residues[pow(hq, p, q)] % p == 2 * coeff % p
    print(f"p={p}, q={q}: weight {weight} Hasse coefficient {coeff}, finite order {modulus}")


if __name__ == "__main__":
    for p in (5, 7, 11, 19, 37):
        print(f"p={p}: all conjugate signs checked modulo {split_example(p)}^2")
    for p in (5, 7):
        print(f"p={p}: nonzero integer resultant, {nested_resultants(p)} bits")
    hasse_ray_top()
    p = 2 ** 31
    assert factorial(9) * 2 ** 9 * Fraction(8 * p, 7 * (p - 1)) ** 9 < p
    assert factorial(11) * Fraction(8 * p, 7 * (p - 1)) ** 11 < p
    assert p / log(4 * p) - 1 > 2 ** 26
    assert 4 ** (37 - 8) > (4 * 37) ** 8
    assert 5 ** 256 > 4 ** 257 * 257 ** 2
    print("Sparse-rank, small-gap, ray-order and height thresholds checked.")

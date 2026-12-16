"""Check local Smith exponents against global discriminants and Teichmüller orbit depths."""

from fractions import Fraction
from math import comb, lcm

from sympy import Poly, QQ, Symbol, primerange


def coefficients(p):
    n = (p - 3) // 2
    return [Fraction(comb(n - j, 2 * j), 2 * j + 1) for j in range(n // 3 + 1)]


def valuation(a, p):
    if not a:
        raise ValueError("valuation of zero")
    k = 0
    while a % p == 0:
        a //= p
        k += 1
    return k


def ordinary_orbits(p):
    seen = set()
    for t in range(2, p):
        if t in seen:
            continue
        orbit = {s % p for s in (t, 1 - t, pow(t, -1, p), pow(1 - t, -1, p),
                                 (t - 1) * pow(t, -1, p), t * pow(t - 1, -1, p))}
        seen.update(orbit)
        if len(orbit) == 6:
            yield t


def smith_local(coeff, p, precision, include_diagonal=False):
    modulus = p ** precision
    poly = [a.numerator * pow(a.denominator, -1, modulus) % modulus for a in coeff]
    leading_inverse = pow(poly[-1], -1, modulus)
    poly = [a * leading_inverse % modulus for a in poly]
    degree = len(poly) - 1
    column = [(j * poly[j]) % modulus for j in range(1, degree + 1)]
    if include_diagonal:
        shifted = [0] + column[:-1]
        reduced = [(v - column[-1] * a) % modulus for v, a in zip(shifted, poly)]
        column = [(27 * r - 4 * c) % modulus for r, c in zip(reduced, column)]
    columns = []
    for _ in range(degree):
        columns.append(column)
        shifted = [0] + column[:-1]
        column = [(v - column[-1] * a) % modulus for v, a in zip(shifted, poly)]
    matrix = [list(row) for row in zip(*columns)]
    exponents = []
    for start in range(degree):
        best = (precision, start, start)
        for i in range(start, degree):
            for j in range(start, degree):
                entry = matrix[i][j]
                if entry:
                    best = min(best, (valuation(entry, p), i, j))
                    if best[0] == 0:
                        break
            if best[0] == 0:
                break
        v, i, j = best
        if v == precision:
            exponents.extend([precision] * (degree - start))
            break
        exponents.append(v)
        matrix[start], matrix[i] = matrix[i], matrix[start]
        for row in matrix:
            row[start], row[j] = row[j], row[start]
        power = p ** v
        inverse = pow(matrix[start][start] // power, -1, modulus // power)
        for i in range(start + 1, degree):
            factor = matrix[i][start] // power * inverse % (modulus // power)
            for j in range(start, degree):
                matrix[i][j] = (matrix[i][j] - factor * matrix[start][j]) % modulus
    return [v for v in exponents if v]


def check(p):
    precision = 6
    coeff = coefficients(p)
    denom = lcm(*(a.denominator for a in coeff))
    x = Symbol("x")
    poly = Poly.from_list([int(denom * a) for a in reversed(coeff)], x)
    assert denom % p and poly.LC() % p
    discriminant_order = valuation(int(poly.discriminant()), p)
    elementary = smith_local(coeff, p, precision)
    assert all(v < precision for v in elementary)
    diagonal = valuation((pow(2, p - 1, p**(precision + 1)) - 1), p) - 1
    combined = sorted(elementary + ([diagonal] if diagonal else []))
    assert smith_local(coeff, p, precision, include_diagonal=True) == combined
    if p < 100:
        rational_poly = Poly.from_list(list(reversed(coeff)), x, domain=QQ)
        inverse = rational_poly.diff().invert(rational_poly)
        common_denom = lcm(*(int(a.q) for a in inverse.all_coeffs()))
        assert valuation(common_denom, p) == max(elementary, default=0)
        extended_inverse = (Poly(27*x - 4, x, domain=QQ) * rational_poly.diff()).invert(rational_poly)
        full_denom = lcm(*(int(a.q) for a in extended_inverse.all_coeffs()))
        assert valuation(full_denom, p) == max(combined, default=0)
    modulus = p ** (precision + 1)
    roots = []
    for t in ordinary_orbits(p):
        lift_sum = (pow(t, p**precision, modulus) + pow(1 - t, p**precision, modulus) - 1) % modulus
        assert lift_sum, (p, t, "increase precision")
        depth = valuation(lift_sum, p)
        if depth >= 2:
            roots.append((t, depth, lift_sum // p**depth % p))
    assert sorted(h - 1 for _, h, _ in roots) == elementary
    assert discriminant_order == sum(elementary)
    return roots, elementary


if __name__ == "__main__":
    primes = list(primerange(11, 360))
    total = 0
    for p in primes:
        roots, elementary = check(p)
        total += len(roots)
        if p in (59, 79):
            print(f"p={p}, (t, depth, leading digit)={roots}, Smith valuations={elementary}")
    assert check(59) == ([(4, 2, 8), (5, 2, 35)], [1, 1])
    print(f"{len(primes)} primes checked, {total} ordinary orbits with positive Smith valuation")
    p = 1093
    ordinary = smith_local(coefficients(p), p, 4)
    combined = smith_local(coefficients(p), p, 4, include_diagonal=True)
    assert valuation(pow(2, p - 1, p**5) - 1, p) == 2
    assert combined == sorted(ordinary + [1])
    print(f"p={p}, ordinary Smith valuations={ordinary}, including the diagonal={combined}")

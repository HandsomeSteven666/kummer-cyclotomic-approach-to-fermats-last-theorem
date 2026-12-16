"""Integral resultant certificates for the nonzero local difference at t=-1."""

from itertools import combinations
from math import gcd

from sympy import Matrix, Poly, QQ, Rational, cancel, factorint

from verify_reciprocal_phase_rows_and_the_third_digit import local_difference
from verify_six_weight_one_directions import basis, exceptional, ordinary, special, t


def hankel(v):
    return Matrix(3, 4, lambda i, j: v[i + j])


def resultant_gcd(expressions, removed=1):
    """A common root mod a good prime forces that prime to divide this integer."""
    rows = []
    n = 0
    for expression in expressions:
        if expression == 0:
            continue
        poly = Poly(cancel(expression / removed), t, domain=QQ)
        denominator, row = poly.clear_denoms(convert=True)
        assert set(factorint(denominator)) <= {2, 3, 5}
        if row.degree() == 0:
            n = gcd(n, int(row.LC()))
        else:
            rows.append(row)
    for a, b in combinations(rows, 2):
        n = gcd(n, int(a.resultant(b)))
    return n


def mod61(value):
    return int(value.p) * pow(int(value.q), -1, 61) % 61


def certify():
    w = local_difference(False).subs(t, -1)
    m = basis.inv() * w
    assert list(w) == [0, -2, 2, -1, -1, 1]
    assert list(18 * m) == [2, -1, 5, -7, -1, 14]
    assert list(45 * exceptional.inv() * w) == [-2, -34, 2, 36, -36, 0]
    h = hankel(m)
    assert h[:, :3].det() == -Rational(1, 36)
    assert h * Matrix([2, 5, 3, 2]) == Matrix.zeros(3, 1)
    one = []
    roots61 = {}
    for i in range(6):
        residual = hankel(m - t * special[:, i])
        minors = [residual[:, js].det() for js in combinations(range(4), 3)]
        one.append(resultant_gcd(minors, t + 2 if i == 1 else 1))
        if i in (3, 4):
            roots61[i] = [u for u in range(61)
                          if all(mod61(f.subs(t, u)) == 0 for f in minors)]
    assert one == [28, 1, 56, 61, 732, 3087]
    assert roots61 == {3: [15], 4: [46]}
    for i, q0, q1 in [(3, 32, 30), (4, 3, 33)]:
        v = list(map(mod61, m - roots61[i][0] * special[:, i]))
        assert (v[0] * v[2] - v[1]**2) % 61 == 35
        assert all((q0 * v[n] + q1 * v[n+1] + v[n+2]) % 61 == 0
                   for n in range(4))
        assert (q1*q1 - 4*q0) % 61 == 40 and pow(40, 30, 61) == 60
    v = m + 2 * special[:, 1]
    assert list(18 * v) == [2, -1, 5, -7, 17, -31]
    assert v[0] * v[2] - v[1]**2 == Rational(1, 36)
    assert all(-2*v[n] + v[n+1] + v[n+2] == 0 for n in range(4))
    two = []
    for i, j in combinations(range(6), 2):
        matrix = Matrix.hstack(special[:, i], special[:, j], m, ordinary)
        minors = [matrix[rows, :].det(method="domain-ge")
                  for rows in combinations(range(6), 4)]
        two.append(resultant_gcd(minors))
    assert two == [144, 576, 10368, 1296, 648, 144, 5832, 5832, 729,
                   1296, 5184, 648, 116640, 110808, 110808]
    return one, two


if __name__ == "__main__":
    first, second = certify()
    print("One exceptional column:", first)
    print("Two exceptional columns:", second)
    print("The residual quadratics at p=61 have nonsquare discriminant 40.")

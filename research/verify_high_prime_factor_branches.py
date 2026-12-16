"""Check pole branches, a Runge linear system, and the real inequality."""

from math import comb

from flint import nmod_mat, nmod_poly
from sympy import Poly, Rational, cancel, primerange, symbols


def z_rhs(s, p, q, gamma, precision):
    one = nmod_poly([1], q)
    z = nmod_poly([0, 1], q)
    result = nmod_poly([], q)
    for k in range(1, p + 1):
        shift = p * (k - 1)
        if shift >= precision:
            break
        coeff = (-1)**(k + 1) * comb(p, k) * pow(gamma, -k, q) % q
        term = (one + z*s).pow_trunc(p-k, precision-shift)
        result += (coeff * term).left_shift(shift)
    return result.truncate(precision)


def branch(p, q, gamma, beta, e0, s0, precision):
    """Solve the two regular local equations in F_q[[z]]."""
    s = nmod_poly([s0], q)
    e = nmod_poly([e0], q)
    z = nmod_poly([0, 1], q)
    inv_s = pow(p * s0**(p-1), -1, q)
    inv_e = pow(p * e0**(p-1), -1, q)
    for k in range(1, precision):
        difference = z_rhs(s, p, q, gamma, k+1) - s.pow_trunc(p, k+1)
        s[k] = int(difference[k]) * inv_s % q
        e_rhs = beta * (1 + 2*z*s - pow(gamma, -1, q)*z**p)
        e[k] = int((e_rhs - e.pow_trunc(p, k+1))[k]) * inv_e % q
    assert s.pow_trunc(p, precision) == z_rhs(s, p, q, gamma, precision)
    assert e.pow_trunc(p, precision) == e_rhs.truncate(precision)
    return e, s


def marked_branches(p, q, gamma, beta):
    e_values = [e for e in range(1, q) if pow(e, p, q) == beta % q]
    s_values = [s for s in range(1, q) if pow(s, p, q) == p * pow(gamma, -1, q) % q]
    assert len(e_values) == len(s_values) == p
    for e in e_values:
        for s in s_values:
            if gamma == p:
                if e == 1:
                    label = "star" if s == 1 else "B"
                else:
                    label = next(j for j in range(p) if pow(e, j, q) == s)
            else:
                small = (e == 1) if beta == 1 else (e == s)
                label = "small" if small else "large"
            yield e, s, label


def finite_matrix_certificate():
    p, q, t = 5, 31, 1
    d, d_i = p*p, p-1
    b = max(p*(p-1), 1 + ((d-d_i)*t + d*(p*(p-1)//2-1))//d_i)
    precision = b+t
    basis = [(power, u, v) for u in range(p) for v in range(p)
             for power in range((p-1)*u+v, b+1)]
    rows = []
    for e0, s0, label in marked_branches(p, q, p, 1):
        if label == 0:
            continue
        e, s = branch(p, q, p, 1, e0, s0, precision)
        products = {}
        for u in range(p):
            for v in range(p):
                poly = (s.pow_trunc(u, precision) * (-e).pow_trunc(v, precision)).truncate(precision)
                products[u, v] = [int(poly[k]) for k in range(precision)]
        for k in range(precision):
            rows.append([products[u, v][k + power - b] if k + power >= b else 0
                         for power, u, v in basis])
    matrix = nmod_mat(rows, q)
    assert (matrix.nrows(), matrix.ncols()) == (1323, 1325)
    kernel, nullity = matrix.nullspace()
    assert nullity == matrix.ncols() - matrix.nrows() == 2
    vector = nmod_mat([[int(kernel[i, 0])] for i in range(matrix.ncols())], q)
    assert vector.rank() == 1 and (matrix * vector).rank() == 0
    print(f"p={p}, F_{q}: {matrix.nrows()} by {matrix.ncols()}, kernel dimension {nullity}")


def real_inequality():
    # Substitute s=(x+2)/(2x+2), which covers 1/2<s<=1 with x>=0.
    x = symbols("x")
    s = (x+2)/(2*x+2)
    expression = sum(s**j for j in range(5)) - Rational(8, 5)*(1+s**5+(1-s)**5)
    certificate = Poly(cancel(80*(1+x)**5 * expression), x)
    assert certificate.all_coeffs() == [19, 225, 710, 1000, 640, 144]


if __name__ == "__main__":
    real_inequality()
    for p in (5, 7, 11):
        q = next(int(q) for q in primerange(p+1, 20000)
                 if (q-1) % p == 0 and pow(p, (q-1)//p, q) == 1)
        for gamma, beta in ((p, 1), (1, 1), (1, p)):
            counts = {}
            for e, s, label in marked_branches(p, q, gamma, beta):
                branch(p, q, gamma, beta, e, s, 9)
                counts[label] = counts.get(label, 0) + 1
            expected = [1] + [p-1]*(p+1) if gamma == p else [p, p*(p-1)]
            assert sorted(counts.values()) == expected
        print(f"p={p}, q={q}: all {3*p*p} branches verified through degree eight")
    finite_matrix_certificate()

"""Check the two poles, truncated jets, and local logarithm degree bound."""

from math import factorial, isqrt

from flint import nmod_mat, nmod_poly
from sympy import primerange


def exponential(p):
    coeffs = [1]
    for i in range(1, p-1):
        coeffs.append(coeffs[-1]*pow(i, -1, p) % p)
    return nmod_poly(coeffs, p)


def reflect(poly, p):
    return nmod_poly([(-1)**i*int(c) for i, c in enumerate(poly)], p)


def precision(p):
    n = isqrt(p//2)
    width = 2*n+1
    m = p-n-1
    return n, m, m-(m+width-1)//width+1


def log_derivative(p, lam, exp):
    return (lam*exp*(lam*exp-1).inverse_series_trunc(p-2)).truncate(p-2)


def substitute(poly, value, m, p):
    result = nmod_poly([], p)
    for coefficient in reversed(poly.coeffs()):
        result = (result*value).truncate(m)+coefficient
    return result


def check_jet_basis(p, lam, exp):
    n, m, _ = precision(p)
    x = nmod_poly([0, 1], p)
    plus, minus = lam*x-1, lam-x
    common = plus**n * minus**n
    common_exp = substitute(common, exp, m, p)
    qj = log_derivative(p, lam, exp)
    numerator = lam*x
    rows = [common]
    for j in range(n):
        reversal = nmod_poly([int(numerator[j+1-i]) for i in range(j+2)], p)
        pos = numerator*plus**(n-j-1)*minus**n
        neg = reversal*minus**(n-j-1)*plus**n
        assert substitute(pos, exp, m, p) == (common_exp*qj).truncate(m)
        assert substitute(neg, exp, m, p) == (common_exp*reflect(qj, p)).truncate(m)
        rows.extend((pos, neg))
        numerator = x*(numerator.derivative()*plus-(j+1)*lam*numerator)
        qj = qj.derivative()
    width = 2*n+1
    coefficients = [[int(row[i]) for i in range(width)] for row in rows]
    assert nmod_mat(coefficients, p).rank() == width
    base, remaining = divmod(m, width)
    columns = [(i,j) for i in range(width) for j in range(base+(i<remaining))]
    jets = [[0 if s<j else factorial(s)//factorial(s-j)*pow(i, s-j, p) % p
             for i,j in columns] for s in range(m)]
    assert nmod_mat(jets, p).rank() == m
    return width, m


if __name__ == "__main__":
    checks = 0
    for p in primerange(7, 250):
        exp = exponential(p)
        for lam in range(2, p-1):
            assert log_derivative(p, lam, exp).degree()+1 >= precision(p)[2]
            checks += 1
    print("All nonexceptional parameters checked for 7 <= p < 250:", checks)
    for p in (13, 19, 37, 59, 79):
        for lam in (2, 3, p-2):
            pole_rank, jet_rank = check_jet_basis(p, lam, exponential(p))
        print("p, pole-space rank, and Hermite jet rank:", p, pole_rank, jet_rank)
    for p in (1093, 3511):
        degree = log_derivative(p, 2, exponential(p)).degree()+1
        assert pow(2, p-1, p*p) == 1 and degree == p-3
        print("Wieferich exponent, guaranteed and actual local degree:",
              p, precision(p)[2], degree)

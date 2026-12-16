"""Exact finite checks for the multiple-orbit rank and cyclotomic bounds."""

from fractions import Fraction
from math import comb
from sympy import bernoulli, numer


def valuation(n, ell):
    assert n != 0
    n = abs(n)
    order = 0
    while n % ell == 0:
        n //= ell
        order += 1
    return order


def usable(p, count):
    good = set(range(1, 2*count, 2))
    for j in range(count):
        if all(4*r + valuation(j+1, 2) > valuation(j+r+1, 2)
               for r in range(1, (p-1)//2-j)):
            good.add(2*j+2)
    return good


def rows(p, m):
    return [residues for k in range(1, p)
            if sum(residues := tuple(k*b % p for b in (1, m, -1-m))) == p]


def upper(p, m):
    irregular = [k for k in range(2, p-1, 2) if numer(bernoulli(k)) % p == 0]
    a, b, c = 1, m, -1-m
    quotient = sum(x * ((pow(x, p-1, p*p)-1)//p) for x in (a, b, c)) % p
    half = (p-1)//2
    high = set(range(half+1, p-1))
    if pow(-2*a*b*c*quotient, half, p) == 1:
        high.remove(half+1)
        high.add(half)
    return sum(j % 2 == 0 for j in high) + 2*sum((1-k) % (p-1) in high for k in irregular)-1


def local_coordinate(t, p, ell, precision):
    """Recover x=X/Z using the odd-coordinate midpoint and Hensel iteration."""
    scale = p if ell == p else 1
    modulus = ell**precision
    if ell == 2:
        constant = t**p // 2
        coefficients = [(l, comb(p, l)) for l in range(1, p+1, 2)]
    else:
        constant = (t**p // (p*p)) * pow(2, -1, modulus) % modulus
        coefficients = [(1, 1)] + [(l, comb(p, l)*p**(l-2)) for l in range(3, p+1, 2)]
    root = 0
    for _ in range(precision.bit_length()+2):
        value = (constant + sum(c*pow(root, l, modulus) for l, c in coefficients)) % modulus
        if value == 0:
            break
        derivative = sum(l*c*pow(root, l-1, modulus) for l, c in coefficients)
        root = (root - value*pow(derivative, -1, modulus)) % modulus
    else:
        raise AssertionError("Hensel iteration failed")
    s = scale*root
    return -t * pow(1-s, -1, modulus) % modulus


def disk_integral(x, d, b, p, ell, precision):
    """Use the original x-parameter expansion, independently of the midpoint formula."""
    power = Fraction(b-p, p)
    coefficient = Fraction(1)
    total = 0
    modulus = ell**precision
    h = valuation(x, ell)
    for n in range(precision+1):
        degree = d + p*n
        # v_ell(binomial(power,n)) >= 0 when ell=2, >= -2n when ell=p.
        if h*degree - degree.bit_length() - (2*n if ell == p else 0) >= precision:
            break
        term = coefficient/degree
        denom = term.denominator
        loss = valuation(denom, ell)
        numerator = term.numerator * pow(x, degree, modulus*ell**loss)
        assert numerator % ell**loss == 0
        total += (numerator//ell**loss) * pow(denom//ell**loss, -1, modulus)
        coefficient *= (power-n)/(n+1)
    return (-1 if (b-p)%2 else 1)*total % modulus


def check_analytic_columns(p, m, ell, count):
    # Distinct squares that can be very close; test the actual divided differences.
    nodes = [ell**2 * (1 + k*ell**8) for k in range(count)]
    squares = [t*t for t in nodes]
    for ds in rows(p, m):
        for i, d in enumerate(ds):
            odd, even = [], []
            for t in nodes:
                precision = 85
                xp, xm = [local_coordinate(sign*t, p, ell, precision+15) for sign in (1, -1)]
                Ip, Im = [disk_integral(x, d, ds[(i+1)%3], p, ell, precision) for x in (xp, xm)]
                odd.append(Fraction(Ip-Im, 2*t))
                even.append(Fraction(Ip+Im, 2*t*t))
            for offset, column in ((1, odd), (2, even)):
                work = column
                for j in range(count):
                    degree = 2*j + offset
                    value = degree * work[0]
                    assert value.denominator % ell
                    residue = value.numerator * pow(value.denominator, -1, ell) % ell
                    sign = -1 if (d+ds[(i+1)%3]-p) % 2 else 1
                    assert residue == (sign if degree == d else 0) % ell
                    work = [(right-left)/(squares[k+j+1]-squares[k])
                            for k, (left, right) in enumerate(zip(work, work[1:]))]


if __name__ == "__main__":
    examples = [(23,1,2,5,3), (29,1,3,6,5), (31,1,3,6,5), (37,2,5,12,7),
                (59,3,24,17,12), (67,3,29,18,15), (101,4,9,24,23),
                (103,5,8,27,25), (131,7,6,37,32), (157,8,6,43,39)]
    for p, count, m, lower, bound in examples:
        good = usable(p, count)
        assert sum(bool(good.intersection(ds)) for ds in rows(p, m)) == lower
        assert upper(p, m) == bound < lower
        if p >= 6*count + 3:
            total = sum(min(ds) <= 2*count for b in range(1, p-1) for ds in rows(p, b))
            assert total == comb(p-1, 2)-comb(p-6*count-1, 2)
        print(p, count, m, lower, bound)
    for p, m in ((37,5), (59,24)):
        for ell in (2, p):
            check_analytic_columns(p, m, ell, 3)
    print("Checked both local expansions on clustered nodes, rank certificates and composition counts.")

"""Exact rational coefficients for the cyclic Fermat quotient at the wild point."""

from fractions import Fraction
from itertools import permutations
from math import comb, prod


DEGREE = 23


def polynomial(*coefficients):
    return [Fraction(x) for x in coefficients] + [Fraction(0)] * (
        DEGREE + 1 - len(coefficients)
    )


def multiply(left, right):
    return [
        sum(left[j] * right[i-j] for j in range(i+1))
        for i in range(DEGREE+1)
    ]


def divide(top, bottom):
    quotient = []
    for i in range(DEGREE+1):
        known = sum(bottom[j] * quotient[i-j] for j in range(1, i+1))
        quotient.append((top[i] - known) / bottom[0])
    return quotient


def integrate(series):
    return [Fraction(0)] + [series[i-1]/i for i in range(1, DEGREE+1)]


def log_unit(unit):
    derivative = [i*unit[i] for i in range(1, DEGREE+1)] + [Fraction(0)]
    return integrate(divide(derivative, unit))


def remove_even(series, parameter_square):
    result = series[:]
    power = polynomial(1)
    for degree in range(0, 22, 2):
        coefficient = result[degree]/power[degree]
        result = [a-coefficient*b for a, b in zip(result, power)]
        power = multiply(power, parameter_square)
    return result


def determinant(rows):
    value = Fraction(0)
    for perm in permutations(range(len(rows))):
        inversions = sum(perm[i] > perm[j] for j in range(len(perm)) for i in range(j))
        value += (-1)**inversions * prod(rows[i][j] for i, j in enumerate(perm))
    return value


def check_actual_curve(p, degree):
    """Use F(s)=s^u(1-s)^v directly, with both cyclic wild roots."""
    length = degree + 3
    for center in (x for x in range(p) if (x*x-x+1) % p == 0):
        u, v = center, (1-center) % p
        scale = (2*center-1) % p
        x = scale * pow(center, -1, p) % p
        y = -scale * pow(1-center, -1, p) % p
        first = [comb(u,i)*pow(x,i,p) % p if i <= u else 0 for i in range(length)]
        second = [comb(v,i)*pow(y,i,p) % p if i <= v else 0 for i in range(length)]
        square = [sum(first[j]*second[i-j] for j in range(i+1)) % p
                  for i in range(length)]
        square[0] = 0
        assert square[1] == 0 and square[2] != 0

        def logarithm(coeff):
            derivative = [(i+1)*coeff[i+1] for i in range(degree)]
            out = []
            for i, d in enumerate(derivative):
                known = sum(coeff[j]*out[i-j] for j in range(1,i+1))
                out.append((d-known)*pow(coeff[0], -1, p) % p)
            return [0] + [v*pow(i,-1,p) % p for i, v in enumerate(out, 1)]

        log1 = logarithm([1,1]+[0]*degree)
        logd = logarithm([1,3,3]+[0]*degree)
        logf = logarithm(square[2:])
        trace = [(6*a-4*b-3*c) % p for a,b,c in zip(log1,logd,logf)]
        orbit = [0]*(degree+1)
        for i in range(3, degree+1):
            orbit[i] = (int(i == 3)-3*orbit[i-1]-3*orbit[i-2]) % p
        columns = [orbit, [sum(orbit[j]*orbit[i-j] for j in range(i+1)) % p
                           for i in range(degree+1)], trace]
        power = [1]+[0]*degree
        for i in range(0, degree+1, 2):
            for col in columns:
                scalar = col[i]*pow(power[i], -1, p) % p
                col[:] = [(x-scalar*y) % p for x,y in zip(col,power)]
            power = [sum(power[j]*square[k-j] for j in range(k+1)) % p
                     for k in range(degree+1)]
        assert determinant([[col[i] for col in columns] for i in (3,9,degree)]) % p != 0


def main():
    denominator = polynomial(1, 3, 3)
    parameter_square = integrate(divide(polynomial(0, 3), denominator))
    unit = parameter_square[2:] + [Fraction(0)] * 2
    trace_log = [
        6*x - 4*y - 3*z for x, y, z in
        zip(log_unit(polynomial(1, 1)), log_unit(denominator), log_unit(unit))
    ]
    orbit_jet = divide(polynomial(0, 0, 0, 1), denominator)
    columns = [remove_even(column, parameter_square) for column in
               (orbit_jet, multiply(orbit_jet, orbit_jet), trace_log)]
    assert trace_log[1] == 0 and columns[2][3] == Fraction(14, 5)
    for indices, expected in [
        ((3, 9, 15), Fraction(16*59*2953, 5**7*11**2*17)),
        ((3, 9, 21), Fraction(-762455859106512, 18480859375)),
    ]:
        rows = [[column[i] for column in columns] for i in indices]
        value = determinant(rows)
        assert value == expected
        print(indices, value)
        if indices[-1] == 21:
            assert value.numerator % 2953 == 1676 and value.denominator % 2953 == 2026
    for p in (19, 31, 37, 43, 67, 73, 421, 2953):
        check_actual_curve(p, 21 if p == 2953 else 15)
    print("Both cyclic critical points checked on 8 original reduced curves.")


if __name__ == "__main__":
    main()

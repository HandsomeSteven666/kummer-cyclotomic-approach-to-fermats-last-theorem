"""Arithmetic checks for the oriented trace factors and ray depths."""

from math import comb, gcd

from sympy import primerange, primitive_root

from verify_second_case_side_sum_denominator import principal_root


def valuation(integer, prime):
    assert integer
    order = 0
    while integer % prime == 0:
        integer //= prime
        order += 1
    return order


def add(left, right, sign=1):
    length = max(len(left), len(right))
    return [(left[i] if i < len(left) else 0)
            + sign * (right[i] if i < len(right) else 0) for i in range(length)]


def product(left, right):
    result = [0] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            result[i+j] += a*b
    return result


def lambda_valuation(coefficients, p):
    # Substitute xi = 1-lambda, then reduce by the Eisenstein polynomial.
    in_lambda = [(-1)**j * sum(a * comb(i, j)
                               for i, a in enumerate(coefficients) if i >= j)
                 for j in range(len(coefficients))]
    eisenstein = [(-1)**j * comb(p, j+1) for j in range(p)]
    while len(in_lambda) >= p:
        degree = len(in_lambda) - p
        lead = in_lambda[-1]
        for j, c in enumerate(eisenstein):
            in_lambda[degree+j] -= lead*c
        assert in_lambda.pop() == 0
    return min((p-1)*valuation(a, p)+i for i, a in enumerate(in_lambda) if a)


def minus_depth(num, den, p):
    # Both have the same homogeneous degree in (1,xi).
    other = product(den, num[::-1])
    difference = add(product(num, den[::-1]), other, -1)
    return lambda_valuation(difference, p) - lambda_valuation(other, p)


def second_case(p, h, unit):
    s = unit*p**h
    A = p*h-1
    precision = 3*A+7
    modulus = p**precision
    x = 1-principal_root(1+pow(s, p, modulus), p, precision)
    a = x-1
    assert valuation(x, p) == A
    f = [a, 1]
    plus = [a+s, 1-s]
    minus = [a-s, 1+s]
    for shifted in (plus, minus):
        assert minus_depth(shifted, f, p) == (p-1)*(A+h)-1
    assert minus_depth(product(plus, minus), product(f, f), p) == (p-1)*(A+2*h)-1
    # -F/(xi*jF), with no replacement by the determinant formula.
    assert lambda_valuation(add(f, f[::-1]), p)-lambda_valuation(f[::-1], p) == (p-1)*A-1

    teich = [pow(i, p**(precision-1), modulus) for i in range(1, p)]
    weights = [0]+[pow(i, -1, modulus) for i in teich]
    alpha = pow(-2*sum(i*w for i, w in enumerate(weights)), -1, modulus)

    def projected_log(t):
        # 1-t/lambda = 1+(t/p) sum i*xi^i.  Four terms suffice here.
        increment = [(t//p)*i % modulus for i in range(p)]
        power = [1]+[0]*(p-1)
        value = 0
        for k in range(1, 5):
            square = product(power, increment)
            power = [(square[i]+(square[i+p] if i+p < len(square) else 0)) % modulus
                     for i in range(p)]
            value += (-1)**(k-1)*pow(k, -1, modulus)*sum(w*z for w, z in zip(weights, power))
        assert 5*(A-1)-1 >= precision
        return alpha*value % modulus

    original = projected_log(x)
    assert valuation(original, p)-1 == p*h-3
    defects = []
    for denominator in (1-s, 1+s):
        t = x*pow(denominator, -1, modulus*p) % (modulus*p)
        defect = (projected_log(t)-original) % modulus
        assert valuation(defect, p) == (p+1)*h-2
        defects.append(defect)
    assert valuation(sum(defects) % modulus, p) == (p+2)*h-2


def rational_norms(p):
    count = 0
    modulus = p*p
    for u in range(-13, 14):
        for v in range(-11, 12):
            if u == v or gcd(u*v, p) != 1 or gcd(u, v) != 1:
                continue
            U, V = u**p, v**p
            d = V-U
            n, rem = divmod(U**p+d**p, V)
            assert rem == 0
            other, rem = divmod(V**p-d**p, U)
            assert rem == 0
            digit = ((pow(d, p, modulus)-d) % modulus)//p
            assert n % p == other % p == 1
            assert V*((n-1)//p) % p == digit
            assert U*((other-1)//p) % p == -digit % p
            # Replace the two side units by p-adic Teichmüller lifts.
            # Evaluate the norms as polynomial sums, independently of division.
            four = p**4
            U, V = (pow(t, p**3, four) for t in (u, v))
            d = V-U
            n = sum(pow(U, p-1-i, four)*pow(-d, i, four) for i in range(p))
            other = sum(pow(V, p-1-i, four)*pow(d, i, four) for i in range(p))
            assert (V*(n-1) - (pow(d, p, four)-d)) % four == 0
            assert (U*(other-1) + (pow(d, p, four)-d)) % four == 0
            count += 1
    return count


def finite_phases(p):
    comparisons = collisions = cusp_tests = 0
    for ell in primerange(p+1, 20000):
        if (ell-1) % p:
            continue
        generator = pow(int(primitive_root(ell)), (ell-1)//p, ell)
        roots = {pow(generator, i, ell) for i in range(1, p)}
        for z in roots:
            comparisons += 1
            other = (1-z) % ell
            if other in roots and (ell-1) % (p*p):
                ratio = -other*pow(z, -1, ell) % ell
                if pow(ratio, (ell-1)//p, ell) == 1:
                    assert (2*z-1) % ell == 0 and pow(2, p, ell) == 1
                    collisions += 1
        if cusp_tests >= 18:
            continue
        for depth in (1, 2, 3):
            modulus = ell**(depth+1)
            # Lift the root of unity; a=-z suffices to this precision on the curve.
            z = pow(generator, ell**depth, modulus)
            c = ell**depth
            assert (pow(-z, p, modulus)+1+pow(c, p, modulus)) % modulus == 0
            for phase in (z, pow(z, 2, modulus)):
                f = -z+phase
                values = [f+(1+phase)*c, f+(1-phase)*c, f-(1-phase)*c]
                assert all(gcd(v, modulus) == (c if phase == z else 1) for v in values)
            cusp_tests += 1
    return comparisons, collisions, cusp_tests


if __name__ == "__main__":
    exponents = (5, 7, 11, 13, 17, 19, 37)
    norms = sum(rational_norms(p) for p in exponents)
    phase_counts = [finite_phases(p) for p in exponents]
    local = 0
    for p in exponents:
        for h in (3, 4, 5):
            for unit in (1, -2, 3):
                second_case(p, h, unit)
                local += 1
    print(f"paired norms {norms}; phases, nonsplit collisions, cusp tests "
          f"{tuple(map(sum, zip(*phase_counts)))}; local Fermat families {local}")

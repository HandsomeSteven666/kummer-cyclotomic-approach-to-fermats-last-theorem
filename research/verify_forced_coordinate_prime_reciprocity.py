"""Check the two complete reciprocity examples and the coordinate-prime lifts."""

from math import comb, gcd, isqrt, prod

from verify_third_obstruction_at_coordinate_primes import prime_divisors, square_weight_product


def is_prime(n):
    return n >= 2 and all(n % d != 0 for d in range(2, isqrt(n) + 1))


def valuation(n, ell):
    if n == 0:
        raise ValueError("valuation of zero")
    w = 0
    while n % ell == 0:
        n //= ell
        w += 1
    return w


def character(p, ell, z):
    assert z != 1 and pow(z, p, ell) == 1
    value = prod(pow(1 - pow(z, j, ell), j*j, ell) for j in range(1, p)) % ell
    residue = pow(value, (ell - 1)//p, ell)
    return next(h for h in range(p) if pow(z, h, ell) == residue)


def check_reciprocity():
    p, q = 5, 11
    a, b = 1, 1 + q**p
    examples = [
        (125, {11:1, 101:1, 428531:1, 1414182287801:1}, 1, 4),
        (79435250, {11:5, 211:1, 3671:1, 145991:1, 3948311:1, 34677421:1}, 6, 0),
    ]
    assert valuation(a**p - b**p, q) == p
    for k, factors, depth, expected_outside in examples:
        d = gcd(k*a, b)
        x, y = k*a//d, b//d
        value = sum(x**j * y**(p-1-j) for j in range(p))
        assert prod(ell**w for ell, w in factors.items()) == value
        assert valuation(k**p - 1, q) == depth
        assert k % p**2 == 0 and k % q == 4
        outside = 0
        for ell, w in factors.items():
            assert is_prime(ell) and ell % p == 1
            z = y * pow(x, -1, ell) % ell
            symbol = character(p, ell, z)
            if ell == q:
                assert symbol == 1 and w == min(p, depth)
            else:
                outside += w * symbol
        assert outside % p == expected_outside
        assert (outside + factors[q]) % p == 0
        print(f"k={k}, cyclotomic value={value}, outside character={outside % p}")


def principal_root(unit, p, q, digits):
    """Hensel-lift the p-th root congruent to one modulo q."""
    assert unit % q == 1 and p % q
    root, known = 1, 1
    while known < digits:
        known = min(2 * known, digits)
        modulus = q**known
        derivative = p * pow(root, p-1, modulus)
        root -= (pow(root, p, modulus) - unit) * pow(derivative, -1, modulus)
        root %= modulus
    return root


def check_lifts():
    for p, q in [(5, 11), (7, 29), (37, 149)]:
        for n in (1, p, p+1):
            c = q**n
            digits = p*n + 2
            modulus = q**digits
            b = -principal_root(1 + c**p, p, q, digits)
            m = principal_root(1 + c, p, q, digits)
            t = principal_root(-b - c, p, q, digits)
            assert (1 + pow(b, p, modulus) + pow(c, p, modulus)) % modulus == 0
            assert valuation(1 + b, q) == p*n
            assert (pow(m, p, modulus) - (1 + c)) % modulus == 0
            assert (pow(t, p, modulus) - (-b - c)) % modulus == 0
            assert (pow(-c, p, modulus) - p*(1 + b)) % modulus == 0
            assert valuation(1 + b + 2*c, q) == n
        print(f"p={p}, q={q}, local depths 1, {p}, {p+1} verified")


def determinant(matrix):
    """Fraction-free elimination with exact divisions."""
    mat = [row.copy() for row in matrix]
    sign = previous = 1
    for k in range(len(mat) - 1):
        pivot_row = next((i for i in range(k, len(mat)) if mat[i][k]), None)
        if pivot_row is None:
            return 0
        if pivot_row != k:
            mat[k], mat[pivot_row] = mat[pivot_row], mat[k]
            sign = -sign
        pivot = mat[k][k]
        for i in range(k + 1, len(mat)):
            for j in range(k + 1, len(mat)):
                num = pivot * mat[i][j] - mat[i][k] * mat[k][j]
                assert num % previous == 0
                mat[i][j] = num // previous
        previous = pivot
    return sign * mat[-1][-1]


def check_shared_support():
    for p, factors in [(5, {2:11, 5:10, 1987:1, 7079:1}),
                       (7, {2:15, 7:14, 11:2, 19717:1, 111683683:1})]:
        first = [2*p*comb(p, j) for j in range(p + 1)]
        second = [(-1)**j * x for j, x in enumerate(first)]
        first[1] -= 1
        second[1] += 1
        second[0] -= 2*p
        rows = [[0]*i + coeff[::-1] + [0]*(p-1-i)
                for coeff in (first, second) for i in range(p)]
        assert abs(determinant(rows)) == prod(ell**w for ell, w in factors.items())
        assert all(is_prime(ell) and ell % p != 1 for ell in factors)
        print(f"p={p}, no external common prime in the two unshifted values")


def check_larger_companion():
    rows = [(16843, 370547, 22, 118287, 225048, 5124),
            (2124679, 135979457, 32, 79604129, 46261624, 1987996)]
    for p, q, d, two_d, quotient, outside in rows:
        assert is_prime(p) and is_prime(q) and pow(2, d, q) == two_d
        order = p*d
        assert pow(2, order, q) == 1
        assert all(pow(2, order//t, q) != 1 for t in prime_divisors(order))
        assert (pow(2, q - 1, q*q) - 1)//q == quotient != 0
        z = pow(two_d, -1, q)
        residue = pow(square_weight_product(p, q, z), (q - 1)//p, q)
        assert residue == pow(z, -outside, q) != 1
        assert all(not is_prime(t) for t in range(1 + order, q, order))
        print(f"p={p}, multiplicative order={order}, outside character={outside}")

    p, q, d = 37, 149, 4
    factors = (149, 593, 184481113, 231769777)
    assert prod(factors) == (2**(2*p) + 1)//5
    assert all(is_prime(ell) for ell in factors)
    symbols = [character(p, ell, pow(2, -d, ell)) for ell in factors]
    assert symbols[0] == 34 and sum(symbols) % p == 29
    print(f"p={p}, fixed-value comparison gives outside character={sum(symbols[1:]) % p}")


def simple_lift(start, value, derivative, ell, digits):
    root = start
    modulus = ell
    for _ in range(1, digits):
        assert value(root) % modulus == 0
        correction = (-value(root)//modulus) * pow(derivative(root), -1, ell) % ell
        root += modulus * correction
        modulus *= ell
    assert value(root) % modulus == 0
    return root


def check_transverse_lifts():
    p, d, ell = 7, 4, 2521
    xi, mark, t0 = 650, 2022, 675
    assert is_prime(ell) and pow(xi, -d, ell) == mark
    assert pow(xi, p*d, ell) == 1
    assert all(pow(xi, p*d//t, ell) != 1 for t in prime_divisors(p*d))
    assert character(p, ell, mark) == 3
    for e in (1, 2, 3):
        digits = e + 1
        modulus = ell**digits
        xi_lift = simple_lift(xi, lambda x: x**(p*d) - 1,
                              lambda x: p*d*x**(p*d-1), ell, digits)
        u = xi_lift + ell**e
        w = u - 2
        t = simple_lift(t0, lambda x: x**p + (w-x)**p + 1,
                        lambda x: p*(x**(p-1) - (w-x)**(p-1)), ell, digits)
        c = pow(p*w, -1, modulus)
        a, b = c*t % modulus, c*(w-t) % modulus
        assert (pow(a, p, modulus) + pow(b, p, modulus) + pow(c, p, modulus)) % modulus == 0
        assert p*(a+b) % modulus == 1
        simple_lift(213, lambda x: x**p - a - c, lambda x: p*x**(p-1), ell, digits)
        simple_lift(83, lambda x: x**p - b - c, lambda x: p*x**(p-1), ell, digits)
        assert valuation(pow(u, p*d, modulus) - 1, ell) == e
    print(f"p={p}, transverse prime {ell}: prescribed symbol 3 and depths 1, 2, 3 verified")


if __name__ == "__main__":
    check_reciprocity()
    check_lifts()
    check_shared_support()
    check_larger_companion()
    check_transverse_lifts()

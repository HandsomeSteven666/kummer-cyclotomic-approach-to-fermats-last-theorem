"""Check the small-prime orbit table and the doubling identity in F_(7^3)."""

from itertools import product


def orbit_table(q):
    collisions, minus_one = [], []
    for t in range(1, q - 1):
        coords = 1, t, (-1 - t) % q
        denominator = pow(coords[1] * coords[2], -1, q)
        axes = [x**3 * denominator % q for x in coords]
        if len(set(axes)) < 3:
            collisions.append(t)
        elif q - 1 in axes:
            minus_one.append(t)
        else:
            raise AssertionError((q, t, axes))
    return collisions, minus_one


# Coordinates of F_7[T]/(T^3-2). The nonzero cubes in F_7 are 1 and -1.
ONE = (1, 0, 0)


def mul(a, b):
    coeffs = [0] * 5
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            coeffs[i + j] += x * y
    return tuple((coeffs[i] + (2 * coeffs[i + 3] if i < 2 else 0)) % 7
                 for i in range(3))


def power(a, n):
    result = ONE
    while n:
        if n % 2:
            result = mul(result, a)
        a = mul(a, a)
        n //= 2
    return result


def check_doubling():
    p = 19
    zeta = next(y for a in product(range(7), repeat=3)
                if any(a) and (y := power(a, 18)) != ONE)
    log = {power(zeta, j): j for j in range(p)}
    assert len(log) == p

    def quotient_log(a):
        return log[power(a, 18)]

    def translated(r, t):
        z = power(zeta, t % p)
        return ((r - z[0]) % 7, -z[1] % 7, -z[2] % 7)

    z0 = quotient_log(zeta)
    values = []
    for k in range(6):
        r = pow(3, k, 7)
        w = sum(pow((p - 1) * t, -1, p) * (quotient_log(translated(r, t))
                - quotient_log(translated(r, -t))) for t in range(1, p))
        values.append((w - z0) % p)
    assert all((values[k] + values[-k]) % p == 0 for k in range(6))
    assert all((values[k] + values[(k + 3) % 6] - 2 * values[2*k % 6])
               % p == 0 for k in range(6))
    assert (values[1] - 3 * values[2]) % p == 0
    assert z0 != 0 and any(values)
    return z0, values


def check_isotropic_at_five():
    from flint import fmpz_mod_poly_ctx
    from sympy import Matrix, Rational, cancel
    from verify_reciprocal_phase_rows_and_the_third_digit import F, local_difference, t
    from verify_six_weight_one_directions import exceptional, forms

    u = Matrix([3, -3, 0, 1, -2, 1])
    v = Matrix([0, 3, -3, 1, 1, -2])
    nuisance = Matrix([0, -4, 4, 1, 1, 0])
    rows = Matrix.hstack(u, v, nuisance)
    assert rows[[0, 1, 3], :].det() == 21
    kernel = Matrix([[1, 1, 1, 0, 0, 0], [1, 0, 0, -1, 1, 0],
                     [-3, 2, 0, 8, 0, 7]])
    assert kernel * rows == Matrix.zeros(3, 3)
    assert (kernel * local_difference(False)).applyfunc(lambda x: x.expand()) == Matrix([0, 0, -5*F])
    assert all((r.T * local_difference(True))[0].expand() == 0
               for r in rows[:, :2].T.nullspace())
    assert list(2 * kernel[1, :] * exceptional[:, :3]) == [-1, 0, -1]
    single = Matrix([[1, 0, 0, 0, 0, 0], [0, 1, 0, 4, 0, 10]])
    assert single * Matrix.hstack(nuisance, exceptional[:, 1]) == Matrix.zeros(2)
    expected_single = Matrix([-2*(t-1)*(t+1), -2*(2*t+3)*(3*t+1)])
    assert (single * local_difference(False) - expected_single).applyfunc(
        lambda x: x.expand()) == Matrix.zeros(2, 1)
    ordinary_read = (kernel * Matrix([1/f for f in forms(1, t)])).applyfunc(cancel)
    assert cancel(ordinary_read[0] - F/(t*(t+1))) == 0
    assert cancel(ordinary_read[1] - F/((t-1)*(t+2))) == 0
    delta = 2*F*(13*t*t+13*t-2)/(t*(t-1)*(t+1)*(t+2)*(2*t+1))
    assert cancel(ordinary_read[2] - ordinary_read[2].subs(t, -1-t) - delta) == 0
    special_read = kernel * exceptional
    assert 6*special_read[:2, :] == Matrix([[0, 0, 0, 9, 9, -9], [-3, 0, -3, 4, 4, -1]])
    assert special_read[2, 1] == Rational(13, 2)

    ring = fmpz_mod_poly_ctx(5)
    z = ring.gen()
    total = 0
    for p in (7, 13, 19, 31, 61, 67, 97):
        cyclo = ring([1] * p)
        iz = pow(z, p-1, cyclo)
        for c in (2, 3):
            def linear(a, b):
                return ((a-b*z) * (a-b*iz).inverse_mod(cyclo)) % cyclo

            def side(a, b):
                numerator = a*a + a*b*z + b*b*z*z
                denominator = a*a + a*b*iz + b*b*iz*iz
                return (numerator * denominator.inverse_mod(cyclo)) % cyclo

            root = (linear(1, c) * iz) % cyclo
            both = (root * root.compose_mod(z**3, cyclo)) % cyclo
            expected = [z*z, z*z*both.inverse_mod(cyclo), z*z*both,
                        z*root, z*root, z]
            actual = [side(1, 1), side(1, c), side(c, 1),
                      linear(1, c), linear(1, c), linear(c*c, 1)]
            assert actual == [value % cyclo for value in expected]
            total += 1
    return total


if __name__ == '__main__':
    expected = {5: ([1, 2, 3], []), 7: ([1, 2, 3, 4, 5], []),
                11: ([1, 5, 9], [2, 3, 4, 6, 7, 8])}
    for q, result in expected.items():
        assert orbit_table(q) == result
        print(q, result)
    print('F_(7^3) at p=19, [zeta], X(3^k):', check_doubling())
    print('Six identities in F_5[z]/Phi_p(z), sign and prime cases:',
          check_isotropic_at_five())

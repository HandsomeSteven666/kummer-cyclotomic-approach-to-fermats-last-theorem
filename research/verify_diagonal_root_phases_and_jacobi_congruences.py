"""Exact local arithmetic for the diagonal specialization and the Jacobi audit."""

from itertools import product

from sympy import primerange, primitive_root

from verify_paired_regular_roots_on_common_factor import circle_product, hensel


def check_diagonal(p, ell):
    depth = 4
    modulus = ell**depth
    g = int(primitive_root(ell))
    xi = hensel(pow(g, (ell - 1) // p, ell), 1, p, ell, depth)
    beta = next(b for b in range(1, ell) if pow(b, p, ell) == 2)
    y0 = hensel(-beta % ell, -2, p, ell, depth)
    checks = 0
    for e, k in product((1, 2, 3), range(2, p - 2, 2)):
        t = 1 + ell**e
        y = hensel(y0 % ell, -1 - pow(t, p, modulus), p, ell, depth)
        ratio = y * pow(t, -1, modulus) % modulus
        factors = [(t + pow(xi, i, modulus) * y) % modulus for i in range(1, p)]
        cleared = pow(t, -(p - 1) // 2, modulus)
        polynomial = circle_product(y, xi, k, p, modulus)
        for i, factor in enumerate(factors, 1):
            assert factor % ell
            cleared = cleared * factor % modulus
            polynomial *= pow(factor, p - pow(i, k - 1, p), modulus)
            polynomial %= modulus
        first = circle_product(t, xi, k, p, modulus)
        pair = (circle_product(y, xi, k, p, modulus)
                * pow(circle_product(ratio, xi, k, p, modulus), -1, modulus)) % modulus
        assert polynomial == pair * pow(cleared, p, modulus) % modulus
        d = circle_product(1, xi, k, p, modulus)
        assert d*d % modulus == 1
        for j in range(p):
            phase = pow(xi, j, modulus)
            first_root = hensel(d * phase % ell, first, p, ell, depth)
            pair_root = hensel(phase % ell, pair, p, ell, depth)
            assert (first_root - d*phase) % ell**e == 0
            assert (pair_root - phase) % ell**e == 0
            assert pow(pair_root * cleared, p, modulus) == polynomial
            checks += 1
    return checks


def check_rational_cusp(p, ell):
    # t has valuation one. Keep additional precision for (1+y)/t^p.
    depth = p + 4
    modulus = ell**depth
    xi = hensel(pow(int(primitive_root(ell)), (ell - 1)//p, ell), 1,
                p, ell, depth)
    t = ell
    y = hensel(ell-1, -1-t**p, p, ell, depth)
    assert (y+1) % ell**p == 0 and (y+1) % ell**(p+1) != 0
    poly = sum(pow(-y, j, modulus) for j in range(p)) % modulus
    assert (poly * (1+y) + t**p) % modulus == 0
    small = ell**3
    central_first = (1+t)*pow(t+y, -1, small) % small
    central_second = -p * pow(poly*(1+t), -1, small) % small
    peripheral = -(1+t)**2 * poly * pow(p*(t+y), -1, small) % small
    assert [central_first % ell, central_second % ell, peripheral % ell] == [ell-1, ell-1, 1]
    cleared_peripheral = (-p**(p-1) * (1+t)**2 * poly * pow(t+y, p-1, small)) % small
    assert cleared_peripheral == pow(p*(t+y), p, small)*peripheral % small
    for k in range(4, p-2, 2):
        delta = circle_product(-1, xi, k, p, small)
        assert delta**2 % small == pow((-1)**((p-1)//2)*p, p, small)
        for b in range(p):
            target = circle_product(t, xi, k, p, small)
            target *= pow(circle_product(y, xi, k, p, small), b, small)
            target *= circle_product(t * pow(y, -1, small) % small, xi, k, p, small)
            assert target % ell == pow(delta, b, ell)
    return sum(1 for _ in range(4, p-2, 2))


def check_odd_characters(p):
    for m in range(1, p-1, 2):
        values = [sum(pow(i, m+1-k, p) for i in range(1, p)) % p
                  for k in range(4, p-2, 2)]
        assert (not any(values)) == (m in (1, p-2))
    for a in range(p):
        for b in range(p):
            if a or b:
                image = {(a*i + b*pow(i, -1, p)) % p for i in range(1, p)}
                assert 2*len(image) >= p-1
    for a, b, c, x in product((-3, 1, 5), (-2, 3), (-1, 7), (2, 3, 11)):
        forward = (b+x*c)*(c+x*a)*(a+x*b)
        reverse = (x*b+c)*(x*c+a)*(x*a+b)
        assert forward-reverse == x*(1-x)*(a-b)*(a-c)*(b-c)


def check_first_case_threshold(p):
    degree = p*p
    limit = 4*p**3
    h = (p-1)//2
    for average in (2*h*h, h*(1 + 3*h*(p-1)), 2*h):
        size = degree*(limit + 1 - average)
        vanished = 3*size//4
        assert 0 < 2*average < limit and size < 5*p**5
        assert degree*(limit+1) < 2*vanished
        if average == 2*h*h:
            assert 100*degree*(limit+1) < 135*vanished
    assert 4*100 < 29*p


def jacobi(p, q):
    """Represent integers of Q(zeta_p) by the first p-1 coefficients."""
    generator = int(primitive_root(q))
    logs = {pow(generator, n, q): n % p for n in range(q - 1)}

    def reduce(coeffs):
        return [value - coeffs[-1] for value in coeffs[:-1]]

    def act(value, power):
        coeffs = [0] * p
        for i, entry in enumerate(value):
            coeffs[i*power % p] = entry
        return reduce(coeffs)

    def multiply(left, right):
        coeffs = [0] * p
        for i, u in enumerate(left):
            for j, v in enumerate(right):
                coeffs[(i+j) % p] += u*v
        return reduce(coeffs)

    one = [1] + [0] * (p - 2)

    def power(base, n):
        result = one
        while n:
            if n % 2:
                result = multiply(result, base)
            base = multiply(base, base)
            n //= 2
        return result

    coeffs = [0] * p
    for a in range(2, q):
        coeffs[(logs[a] + logs[(1-a) % q]) % p] += 1
    value = reduce(coeffs)
    conjugate = act(value, -1)
    assert multiply(value, conjugate) == [q] + one[1:]
    checks = 0
    for ell in primerange(2, (p - 1)//2):
        n, scale = 1, 1
        while 2 * scale * (ell + 1) <= p - 1:
            base = multiply(power(act(value, ell), 2), power(conjugate, 2*ell))
            candidate = power(base, scale)
            assert any(candidate[1:])
            target = pow(q, scale * (ell + 1), ell**n)
            for i in range(1, p):
                actual = act(candidate, i)
                assert actual[0] % ell**n == target
                assert all(v % ell**n == 0 for v in actual[1:])
            checks += 1
            n += 1
            scale *= ell
    return checks


if __name__ == "__main__":
    local = 0
    for p in (5, 7, 11, 13, 17):
        ell = next(q for q in primerange(p+1, 100000)
                   if (q-1) % p == 0 and pow(2, (q-1)//p, q) == 1)
        local += check_diagonal(p, ell)
    cusp = sum(check_rational_cusp(p, ell) for p, ell in
               ((7, 29), (11, 23), (13, 53), (17, 103), (19, 191)))
    examples = [(7, 29), (11, 23), (13, 53), (19, 191), (31, 311), (43, 173)]
    jacobi_checks = sum(jacobi(p, q) for p, q in examples)
    for p in (7, 11, 13, 19, 31, 43):
        check_odd_characters(p)
    for p in (37, 59, 10007, 30011, 1000003):
        check_first_case_threshold(p)
    print(f"Diagonal branches: {local}. Cusp specializations by weight: {cusp}. "
          f"Jacobi prime-power cases: {jacobi_checks}.")

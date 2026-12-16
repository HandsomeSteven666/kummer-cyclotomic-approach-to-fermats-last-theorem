"""Exhaustive odd-weight sieve at primes ell == -1 mod p, with direct checks."""

from math import comb

from sympy import Poly, Symbol, cyclotomic_poly, isprime, n_order


def quadratic_field(ell, reverse=False):
    candidates = range(ell - 1, 1, -1) if reverse else range(2, ell)
    nonsquare = next(d for d in candidates if pow(d, (ell - 1) // 2, ell) == ell - 1)

    def multiply(x, y):
        a, b = x
        c, d = y
        return (a*c + nonsquare*b*d) % ell, (a*d + b*c) % ell

    def power(x, n):
        value = (1, 0)
        while n:
            if n & 1:
                value = multiply(value, x)
            x = multiply(x, x)
            n //= 2
        return value

    return multiply, power


def roots(p, ell, multiply, power, orientation=1):
    exponent = (ell*ell - 1) // p
    for a in range(1, ell):
        z = power((a, 1), exponent)
        if z != (1, 0):
            break
    else:
        raise ArithmeticError("no primitive p-th root")
    z = power(z, orientation)
    orbit = [(1, 0)]
    for _ in range(1, p):
        orbit.append(multiply(orbit[-1], z))
    assert len(set(orbit)) == p and multiply(orbit[-1], z) == (1, 0)
    return orbit


def row_parameters(u, p, ell, root_exponent):
    v = pow((1 - pow(u, p, ell)) % ell, root_exponent, ell)
    return u, pow(v, -1, ell), -v * pow(u, -1, ell) % ell


def direct_moment(p, ell, u, n, orbit, multiply, power):
    value = (1, 0)
    for i, (re, im) in enumerate(orbit[1:], 1):
        factor = ((1 - u*re) % ell, -u*im % ell)
        value = multiply(value, power(factor, pow(i, n, p)))
    return power(value, (ell*ell - 1) // p) == (1, 0)


def scan(p, ell):
    assert isprime(p) and isprime(ell) and (ell+1) % p == 0 and ell > 3
    assert p > 5 or (ell+1) % (p*p) == 0
    multiply, power = quadratic_field(ell)
    orbit = roots(p, ell, multiply, power)
    logs = {z: j for j, z in enumerate(orbit)}
    exponent = (ell*ell - 1) // p
    inverses = [0] + [pow(i, -1, ell) for i in range(1, ell)]
    # Rational scalars have zero symbol, so a finite-field element needs only its slope.
    slopes = [logs[power((1, i), exponent)] for i in range(ell)]
    infinity = logs[power((0, 1), exponent)]
    half = (p-1) // 2
    cubic = [pow(i, 3, p) for i in range(1, half+1)]
    first, third = set(), set()
    for u in range(2, ell):
        linear = cubic_sum = 0
        for j, ((a, b), weight) in enumerate(zip(orbit[1:half+1], cubic, strict=True), 1):
            re = (1-u*a) % ell
            im = -u*b % ell
            val = slopes[im*inverses[re] % ell] if re else infinity
            linear += j*val
            cubic_sum += weight*val
        # Terms j and -j contribute the same value to either odd moment.
        if linear % p == 0:
            first.add(u)
            if cubic_sum % p == 0:
                third.add(u)
    root_exponent = pow(p, -1, ell-1)
    assert all(set(row_parameters(u, p, ell, root_exponent)) <= first for u in first)
    survivors = sorted(u for u in first if set(row_parameters(u, p, ell, root_exponent)) <= third)
    root_two = pow(2, root_exponent, ell)
    diagonal = {ell-1, root_two, pow(root_two, -1, ell)}
    assert len(diagonal) == 3 and diagonal <= first
    diagonal_residue = int(diagonal <= third)
    # Retest every first-moment survivor by an actual product in a second quadratic model.
    # Changing the root rescales the moment by a nonzero scalar, preserving vanishing.
    mult2, pow2 = quadratic_field(ell, reverse=True)
    orbit2 = roots(p, ell, mult2, pow2, orientation=2)
    for u in sorted(first):
        assert direct_moment(p, ell, u, 1, orbit2, mult2, pow2)
        assert direct_moment(p, ell, u, 3, orbit2, mult2, pow2) == (u in third)
    return len(first), len(third), survivors, diagonal_residue


def check_even_degree_row(p, ell):
    """Compare actual field symbols with the coefficient-support proof, also in small characteristic."""
    f = int(n_order(ell, p))
    assert f % 2 == 0
    q = ell**(f//2)
    e = (q+1) // p
    assert 0 < e < p-1
    t = Symbol("T")
    factors = Poly(cyclotomic_poly(p, t), t, modulus=ell).factor_list()[1]
    modulus = factors[0][0]
    assert modulus.degree() == f
    one = Poly(1, t, modulus=ell)
    z = Poly(t, t, modulus=ell)

    def power(x, n):
        value = one
        while n:
            if n & 1:
                value = (value*x).rem(modulus)
            x = (x*x).rem(modulus)
            n //= 2
        return value

    orbit = [power(z, i) for i in range(p)]
    log = {root: i for i, root in enumerate(orbit)}
    for u in range(2, ell):
        row = [log[power(one-u*root, (q*q-1)//p)] for root in orbit]
        assert all(row[ell*j % p] == ell*row[j] % p for j in range(p))
        linear = all(row[j] == row[1]*j % p for j in range(p))
        a = [0]*p
        b = [0]*p
        for j in range(e+1):
            a[j] = comb(e, j)*pow(-u, e-j, ell) % ell
            b[j] = comb(e, j)*pow(-u, j, ell) % ell
        shifts = [s for s in range(p) if all(a[j] == b[(j-s) % p] for j in range(p))]
        assert linear == bool(shifts) == (u == ell-1)
        if linear:
            assert shifts == [0] and (row[1]+e) % p == 0
    return p, ell, f, e


def check_boundary_characters(p, ell):
    """Evaluate the six boundary identities at every conjugate, then read their third digit."""
    multiply, power = quadratic_field(ell)
    orbit = roots(p, ell, multiply, power)
    one = (1, 0)
    root_two = pow(2, pow(p, -1, ell-1), ell)
    kappa = ((pow(ell, p-1, p**3)-1) // (p*p)) * pow(p-1, -1, p) % p
    assert kappa == -((ell+1)//(p*p)) % p
    rows = ((0, 1, -1), (1, 0, -1), (1, -1, 0),
            (1, 1, -root_two), (-root_two, 1, 1), (1, -root_two, 1))

    def ratio(x, y, z, zbar):
        def factor(t):
            return (x+y*t[0]) % ell, y*t[1] % ell
        den = factor(zbar)
        assert den != (0, 0)
        return multiply(factor(z), power(den, ell*ell-2))

    for j in range(1, p):
        z, zbar = orbit[j], orbit[-j]
        for boundary, (a, b, c) in enumerate(rows):
            assert (pow(a, p, ell)+pow(b, p, ell)+pow(c, p, ell)) % ell == 0
            actual = [ratio(b, a, z, zbar), ratio(c, b, z, zbar), ratio(a, c, z, zbar)]
            raw_product = multiply(actual[0], multiply(actual[1], actual[2]))
            predicted = power(z, 3)
            if boundary < 3:
                predicted = tuple(-v % ell for v in predicted)
            assert raw_product == predicted
            if boundary < 3:
                digits = ((0, 1, 2), (2, 0, 1), (1, 2, 0))[boundary]
                for value, digit in zip(actual, digits, strict=True):
                    assert power(value, (ell*ell-1)//(p*p)) == orbit[(2*kappa*j*digit) % p]
            else:
                assert actual[boundary-3] == z
            # rho_a, rho_b and rho_0 used in the second-case table.
            rho_a, rho_b = ratio(a, c, z, zbar), ratio(b, c, z, zbar)
            rho_zero = multiply(tuple(-v % ell for v in zbar), ratio(a, b, z, zbar))
            common = multiply(rho_a, power(multiply(rho_b, rho_zero), ell*ell-2))
            assert common == (one if boundary < 3 else (ell-1, 0))
    return kappa


def check_composita(p):
    # Characters are written in the basis Lambda, p*chi_a, p*chi_b, p*chi_0.
    moduli = (p*p, p, p, p)
    common = (0, 1, -1, -1)
    a, b = (1, -1, 0, 0), (1, 0, -1, 0)

    def group(cyclic, *lines):
        span = {tuple(j*x % m for x, m in zip(cyclic, moduli)) for j in range(p*p)}
        for line in lines:
            span = {tuple((x+j*y) % m for x, y, m in zip(v, line, moduli))
                    for v in span for j in range(p)}
        return span

    ea, eb = group(a, common), group(b, common)
    assert len(ea) == len(eb) == p**3 and len(ea & eb) == p**2
    assert len(group(a, common, (0, -1, 1, 0))) == p**4
    assert len(group(a, (0, -2, 1, 0), (0, 1, 0, 1))) == p**4
    assert len(group(b, (0, 1, -2, 0), (0, 0, 1, -1))) == p**4
    assert (1, 0, p-1, p-1) in ea and (1, p-1, 0, 1) in eb
    for k in range(1, p):
        lines = ({(t, t, 0) for t in range(p)}
                 | {(t, k, (t-k) % p) for t in range(p)}
                 | {(k, t, (k-t) % p) for t in range(p)})
        axes = {(2*k % p, k, k), (k, 2*k % p, -k % p), (0, 0, 0)}
        assert axes <= lines and len(lines) == 3*p-2 and len(lines-axes) == 3*p-5


def main():
    for p, ell, expected in (
        (5, 149, (39, 11, [12, 87, 148])), (7, 97, (9, 1, [])),
        (11, 241, (21, 3, [])), (13, 337, (33, 9, [])),
        (17, 577, (21, 1, [])), (37, 16427, (501, 13, [])),
        (59, 6961, (123, 1, [])), (67, 35911, (489, 5, [])),
        (157, 49297, (261, 1, [])),
    ):
        first, both, survivors, diagonal = scan(p, ell)
        assert (first, both, survivors) == expected
        kappa = check_boundary_characters(p, ell)
        print(p, ell, "first, one-row cubic, three-row cubic, all diagonal allowed:",
              first, both, len(survivors), diagonal, "u:", survivors, "third digit:", kappa, flush=True)
    for p, ell, first, both in ((5, 199, 33, 3), (37, 73, 3, 1), (59, 353, 9, 1),
                                 (67, 401, 9, 1), (157, 313, 3, 1),
                                 (157, 25747, 153, 1), (157, 27631, 177, 1)):
        result = scan(p, ell)
        assert result == (first, both, [], 0)
        print("additional prime:", p, ell, result, flush=True)
    for p, ell in ((13, 5), (7, 3), (43, 7), (61, 3), (73, 3)):
        print("higher even degree (p, ell, f, e):", check_even_degree_row(p, ell))
    for p in (5, 7, 11):
        check_composita(p)
    print("Character groups, intersections and six boundary counts checked for 5, 7, 11.")


if __name__ == "__main__":
    main()

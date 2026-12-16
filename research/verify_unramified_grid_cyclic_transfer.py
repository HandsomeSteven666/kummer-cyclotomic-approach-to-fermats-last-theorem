"""Verify the original-side cyclic character identities in finite residue fields."""

from itertools import count
from math import comb, prod

from flint import fmpz, fmpz_mod_poly_ctx
from sympy import isprime, nthroot_mod

from verify_weight_one_residual_lifts import frobenius


def product_mod(values, modulus):
    result = 1
    for value in values:
        result = result * value % modulus
    return result


def rank_mod(rows, p):
    pivots = {}
    for vector in rows:
        row = list(vector)
        for index in range(len(row)):
            value = row[index] % p
            if not value:
                continue
            if index not in pivots:
                inverse = pow(value, -1, p)
                pivots[index] = [item * inverse % p for item in row]
                break
            row = [(a - value * b) % p for a, b in zip(row, pivots[index])]
    return len(pivots)


def check_group_algebra(p):
    # Delta_n^i in F_p[C_p] with Delta_n acting as a shift by n minus one.
    def difference(row, n):
        return [(row[(i - n) % p] - row[i]) % p for i in range(p)]

    def iterate(row, n, exponent):
        for _ in range(exponent):
            row = difference(row, n)
        return row

    seed = [1] + [0] * (p - 1)
    assert iterate(seed, 1, p - 2) == list(reversed(range(p)))
    assert iterate(seed, 1, p - 1) == [1] * p
    checks = 0
    for u in range(p - 1):
        for i in range(u + 1):
            previous = iterate(seed, 1, p - 1 - i)
            for k in range(p):
                assert iterate(previous, k, i) == [pow(k, i, p)] * p
                checks += 1
    weights = [set(range(p - 1)), {0}, {0, 1, p - 2}, {0, 2, p // 2, p - 2}]
    for support in weights:
        for u in range(p - 1):
            exponents = [t + i for t in sorted(support) for i in range(u + 1)]
            rows = ([pow(k, exponent, p) for exponent in exponents] for k in range(p))
            reduced = {1 + (n - 1) % (p - 1) if n else 0 for n in exponents}
            assert rank_mod(rows, p) == len(reduced)
    for m in range(1, p - 1):
        derivative = sum(pow(j, -1, p) * pow(1 + j, m, p) for j in range(1, p))
        assert derivative % p == -m % p
    return checks


def primitive_root_p2(p, q):
    assert isprime(q) and (q - 1) % (p * p) == 0
    for a in count(2):
        root = pow(a, (q - 1) // (p * p), q)
        if pow(root, p, q) != 1:
            return root


def norm_rows(p, q, theta, y):
    lifts = [pow(j, p, p * p) for j in range(1, p)]
    rows = [[(1 - y * pow(theta, j * (1 + p * i) % (p * p), q)) % q
             for j in lifts] for i in range(p)]
    assert all(all(row) for row in rows)
    factors = [product_mod(row, q) for row in rows]
    weighted = product_mod((pow(b, p - 1 - i, q) for i, b in enumerate(factors)), q)
    return rows, factors, weighted


def untwisted_product(p, q, theta, y):
    z = pow(theta, p, q)
    w = y * pow(theta, -1, q) % q
    factors = [(1 - w * pow(z, -i, q)) % q for i in range(p)]
    return product_mod((pow(b, p - 1 - i, q) for i, b in enumerate(factors)), q)


def generic_point(p, q, theta, y):
    z = pow(theta, p, q)
    yp = pow(y, p, q)
    C = sum(pow(yp, i, q) for i in range(p)) % q
    assert C and yp != 1
    assert C == (1 - pow(yp, p, q)) * pow(1 - yp, -1, q) % q
    rows, b, Z = norm_rows(p, q, theta, y)
    assert product_mod(b, q) == C
    rotated = product_mod((pow(b[(i + 1) % p], p - 1 - i, q) for i in range(p)), q)
    assert rotated * pow(b[0], p, q) % q == Z * C % q
    for j in range(1, p):
        assert product_mod((row[j - 1] for row in rows), q) == (1 - pow(z, j, q) * yp) % q

    D = (1 - z * z * yp) * pow(1 - z * yp, -1, q) % q
    B = 3  # Arbitrary nonzero constant fixed by nu in the norm identity.
    radical = B**p * pow(1 - yp, -1, q) * pow(Z * pow(D, -1, q), p, q) % q
    conjugates = [norm_rows(p, q, theta, y * pow(z, l, q) % q)[2] for l in range(p)]
    assert product_mod(conjugates, q) == pow(C, p * (p - 1) // 2, q)
    derivative = product_mod(
        (pow((1 - pow(z, j, q) * yp) * pow(1 - pow(z, -j, q) * yp, -1, q),
             pow(j, -1, p), q) for j in range(1, (p + 1) // 2)), q)
    ratio = conjugates[1] * pow(Z, -1, q) % q
    assert pow(ratio * pow(derivative, -1, q), (q - 1) // p, q) == 1
    norm_radical = product_mod((radical * pow(v * pow(Z, -1, q), p, q)
                                for v in conjugates), q)
    assert pow(norm_radical * pow(1 - yp, p, q), (q - 1) // (p * p), q) == 1
    P0 = (1 - yp * pow(z, -1, q)) % q
    d = pow(2, p, q) * pow(P0, -1, q) % q
    A1 = d * (1 - yp) % q
    Z0 = untwisted_product(p, q, theta, y)
    Z0_next = untwisted_product(p, q, theta, y * z % q)
    ratio0 = Z0_next * pow(Z0, -1, q) % q
    assert pow(ratio0 * P0, (q - 1) // p, q) == 1
    one_cofactor = pow(B * Z * Z0 * pow(D, -1, q), p, q) * pow(A1, -1, q) % q
    assert one_cofactor == radical * pow(Z0, p, q) * pow(d, -1, q) % q
    assert pow(ratio0 * ratio * pow(d * derivative, -1, q), (q - 1) // p, q) == 1


def check_local_multiplicities(p, q, z, theta):
    # A finite q-adic solution with all three rational side roots.
    c = p**3
    assert pow(1 - z, (q - 1) // p, q) == 1
    beta = int(nthroot_mod(p, p, q))
    m_f = pow(beta, 3, q)
    alpha_over_f = -theta * pow(beta * pow(m_f, p - 1, q), -1, q) % q
    for w in (1, 2):
        order = p * w
        modulus = q ** (order + 1)
        uniform = q**order
        z_lift = pow(z, uniform, modulus)
        assert pow(z_lift, p, modulus) == 1
        f = c * q**w
        d = -c * z_lift * (1 + uniform * pow(p, -1, modulus)) % modulus
        assert (pow(d, p, modulus) + pow(f, p, modulus) + c**p) % modulus == 0
        for root_source in (d + c, f + c, p * (d + f)):
            assert pow(root_source, (q - 1) // p, q) == 1
        A = d + z_lift * c
        B = A + (1 + z_lift) * f
        assert A % uniform == 0 and A % modulus
        assert B % q**w == 0 and B % q ** (w + 1)
        B_over_f = (B // q**w) * pow(c, -1, q) % q
        D = (d + pow(z, 3, q) * c) * pow(d + z * z * c, -1, q) % q
        G = -d * B_over_f * pow(D, -1, q) % q
        assert D == B_over_f == (1 + z) % q
        assert G == -d % q and pow(G, (q - 1) // p, q) == 1
        leading_A = (A // uniform) * pow(pow(c, p, q), -1, q) % q
        assert leading_A == pow(alpha_over_f, p, q)
        T = B_over_f * pow(z * alpha_over_f, -1, q) % q
        predicted = (1 + z) * beta * pow(m_f, p - 1, q) * pow(theta, -1, q)
        assert pow(T * pow(predicted, -1, q), (q - 1) // p, q) == 1


def check_original_branches(p, q):
    assert pow(p, (q - 1) // p, q) == 1
    root = primitive_root_p2(p, q)
    some_points = (y for y in count(2) if pow(y, p * p, q) != 1)
    for _ in range(3):
        generic_point(p, q, root, next(some_points))
    # Select up to two original marks satisfying all three local root conditions.
    marks = [i for i in range(1, p)
             if pow(1 - pow(root, p * i, q), (q - 1) // p, q) == 1]
    samples = marks[:2] if marks else [1]
    output = []
    for i in samples:
        theta = pow(root, i, q)
        z = pow(theta, p, q)
        old = frobenius(p, 2, q, z)
        assert old % p == 0
        rows, factors, Z = norm_rows(p, q, theta, 1)
        assert prod(factors) % q == p
        singles = [product_mod((pow(row[j], p - 1 - r, q) for r, row in enumerate(rows)), q)
                   for j in range(p - 1)]
        symbols = [pow(u, (q - 1) // p, q) for u in singles]
        assert symbols == symbols[::-1]
        Q = product_mod((pow(1 - theta * pow(z, j, q), -j, q) for j in range(p)), q)
        Z0 = untwisted_product(p, q, theta, 1)
        assert pow(Z0 * (1 - z) * pow(Q, -1, q), (q - 1) // p, q) == 1
        for l in range(p):
            _, b_l, Z_l = norm_rows(p, q, theta, pow(z, l, q))
            assert product_mod(b_l, q) == p
            assert pow(Z_l * pow(Z, -1, q), (q - 1) // p, q) == 1
            Z0_l = untwisted_product(p, q, theta, pow(z, l, q))
            ratio0 = Z0_l * pow(Z0, -1, q) % q
            P0 = (1 - pow(z, -1, q)) % q
            assert pow(ratio0 * pow(P0, l, q), (q - 1) // p, q) == 1
            if marks:
                assert pow(ratio0, (q - 1) // p, q) == 1
            value = pow(p * pow(Z_l, p, q), (q - 1) // (p * p), q)
            assert value == pow(theta, old, q)
        if marks:
            check_local_multiplicities(p, q, z, theta)
        else:
            # The residue identities above hold for hypothetical cusp data as well.
            assert pow(1 - z, (q - 1) // p, q) != 1
        output.append((q, z, old // p, bool(marks)))
    return output


def check_exceptional_moments(p):
    q = next(q for k in count(2, 2) if isprime(q := 1 + k * p**2)
             and pow(p, (q - 1) // p, q) != 1)
    theta = primitive_root_p2(p, q)
    z = pow(theta, p, q)
    powers = {pow(z, j, q): j for j in range(p)}
    _, b, _ = norm_rows(p, q, theta, 1)
    symbol_p = powers[pow(p, (q - 1) // p, q)]
    digits = []
    for r in range(p):
        # sigma^r of the prime evaluates a global element after sigma^{-r}.
        residue = product_mod((pow(b[(i-r) % p] * pow(b[-r], -1, q),
                                   p - 1 - i, q) for i in range(p)), q)
        digits.append(powers[pow(residue, (q - 1) // p, q)])
    assert digits == [(digits[0] - r * symbol_p) % p for r in range(p)]
    for j in range(1, p):
        exponents = [0] * p
        exponents[j] = j
        exponents[0] = -j
        moment = sum(r * a for r, a in enumerate(exponents))
        contribution = sum(v * a for v, a in zip(digits, exponents))
        assert (contribution + moment * symbol_p) % p == 0
        assert moment % p
    return q, symbol_p


def check_wild_coefficient(p):
    # Reduce O_F modulo pi^((p-1)^2), in characteristic p.
    ring = fmpz_mod_poly_ctx(p)
    one = ring([1])
    pi = ring([0, 1])
    eta = one - pi
    e = p - 1
    modulus = pi ** (e * e)
    teich = [pow(j, p, p * p) for j in range(1, p)]
    row_at = {d * (1 + p * r) % (p * p): r for d in teich for r in range(p)}
    units = [one for _ in range(p)]
    geometric = ring([0])
    power = one
    for n in range(1, p * p):
        geometric = (geometric + power) % modulus
        power = power * eta % modulus
        if n in row_at:
            r = row_at[n]
            units[r] = units[r] * geometric % modulus
    # For each row, units[r] = b_r/pi^(p-1). Clear the unit denominator of U.
    numerator = one
    for r, unit in enumerate(units):
        numerator = numerator * unit.pow_mod(e - r, modulus) % modulus
    denominator = units[0].pow_mod(p * e // 2, modulus)
    b0 = pi**e * units[0] % modulus
    assert int(units[0][0]) == p - 1
    depth = e * (p - 2)
    first_term = -pow(2, -1, p) * b0.pow_mod(p - 2, modulus)
    assert numerator == denominator * (one + first_term) % modulus
    assert int(first_term[depth]) == pow(2, -1, p)
    assert depth + (3 * p - 2) == p * p
    assert depth * int(first_term[depth]) % p == 1
    # The two traces of the boundary monomials reduce to p*lambda and p*lambda^2.
    assert comb(2 * p - 1, p) % p == 1 and comb(2 * p, p) % p == 2
    return depth, 3 * p - 1


def principal_norm_one_digit(p, integer):
    """Compare (24)'s local calibration with all tame primes of a global element."""
    # X = sigma(t)/t with t = integer - eta, so the norm target here is one.
    # Its tame divisor is a difference of two known branches of each norm prime.
    norm_t = fmpz(sum(integer ** (p * j) for j in range(p)))
    prime_factors = norm_t.factor()
    assert prod(q**w for q, w in prime_factors) == norm_t
    tame_sum = 0
    for prime, w in prime_factors:
        assert prime.is_prime()
        q = int(prime)
        assert pow(integer, p * p, q) == 1 and pow(integer, p, q) != 1
        z = pow(integer, p, q)
        residue_logs = {pow(z, i, q): i for i in range(p)}
        tame_sum += w * residue_logs[pow(p, (q - 1) // p, q)]

    ring = fmpz_mod_poly_ctx(p)
    pi = ring([0, 1])
    eta = 1 - pi
    modulus = pi ** (3 * p - 1)
    projected = ring([1])
    for j in range(1, p):
        jhat = pow(j, p, p * p)
        bottom = integer - eta.pow_mod(jhat, modulus)
        top = integer - eta.pow_mod(jhat * (1 + p) % (p * p), modulus)
        quotient = top * bottom.inverse_mod(modulus) % modulus
        projected = projected * quotient.pow_mod(pow((p - 1) * j, -1, p), modulus) % modulus
    assert int(projected[0]) == 1
    # A pth power in this truncated characteristic-p ring has only p-divisible degrees.
    assert all(not projected[i] for i in range(1, 3 * p - 2) if i % p)
    digit = int(projected[3 * p - 2])
    assert digit == tame_sum % p
    return digit, len(prime_factors)


if __name__ == "__main__":
    for prime in (11, 13, 17, 37):
        print("group ring", prime, check_group_algebra(prime))
        print("exceptional prime and rational p symbol", prime, check_exceptional_moments(prime))
        print("wild unit depth and conductor", prime, check_wild_coefficient(prime))
    global_checks = [(5, 2), (5, 3), (7, 2), (7, 3), (11, 2), (11, 3), (13, 2)]
    for prime, integer in global_checks:
        print("global norm-one element, digit and number of norm primes",
              prime, integer, principal_norm_one_digit(prime, integer))
    cases = []
    for prime in (11, 13, 17):
        q = next(q for k in count(2, 2) if isprime(q := 1 + k * prime**2)
                 and pow(prime, (q - 1) // prime, q) == 1)
        cases.append((prime, q))
    cases += [(37, q) for q in (238207, 714619, 33406339)]
    total_branches = 0
    local_points = 0
    for prime, q in cases:
        checked = check_original_branches(prime, q)
        print("residue checks (q, mark, second digit, three local roots)", checked)
        total_branches += prime * len(checked)
        local_points += 2 * sum(row[-1] for row in checked)
    assert local_points and total_branches
    print("checked branches", total_branches, "local Fermat points", local_points)

"""Compare the norm-power bounds with direct products in the cyclotomic ring.

The input triples at p are local points. The separate reciprocity checks use
global cyclotomic numbers with known integral numerators and denominators.
"""

from math import comb, prod

from flint import fmpz, fmpz_mod_poly_ctx


def valuation(n, p, precision):
    if n == 0:
        return precision
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def teich(n, p, precision):
    return pow(n % p, p ** (precision - 1), p**precision)


def projector(p, accuracy, precision):
    modulus = p**precision
    t = [0] * p
    characters = [0] + [teich(j, p, precision) for j in range(1, p)]
    for j in range(1, (p + 1) // 2):
        t[j] = pow(characters[j], -1, p**accuracy)
        t[p - j] = -t[j]
    dual = sum(t[j] * pow(characters[j], -1, modulus) for j in range(1, p))
    assert dual % p**accuracy == 0
    if dual % p ** (accuracy + 1) == 0:
        t[2] += p**accuracy
        t[p - 2] -= p**accuracy
    exponents = {}
    for s in range(1, p - 1, 2):
        eigenvalue = sum(t[j] * pow(characters[j], s, modulus) for j in range(1, p))
        exponents[s] = valuation(eigenvalue % modulus, p, precision)
    assert t[1] == 1 and sum(t) == 0
    assert exponents[1] == 0 and exponents[p - 2] == accuracy
    assert all(v >= accuracy for s, v in exponents.items() if s != 1)
    return t, characters, exponents


def local_fermat_point(p, h, precision):
    # The first binomial correction specifies the root several digits beyond
    # the first place where b differs from -a.
    high = max(precision, p * h + 4)
    assert high + 1 < 2 * p * h - 2
    modulus = p ** (high + 1)
    a = teich(2, p, high + 1)
    c = p**h
    b = (-a - (c**p // p) * pow(a, 1 - p, modulus)) % modulus
    assert (pow(a, p, modulus) + pow(b, p, modulus) + pow(c, p, modulus)) % modulus == 0
    assert valuation(a + b, p, high) == p * h - 1
    return a, b, c


def weight_series(t, s, p, h, precision, characters):
    modulus = p**precision
    value = 0
    for n in range(1, (precision - 1) // h + 1):
        if n % p:
            term = pow(characters[n % p], s, modulus) * pow(t, n, modulus)
            value += (-1) ** (n - 1) * term * pow(n, -1, modulus)
    return value % modulus


def product_of_factors(ring, cyclotomic, t, coefficients, p, precision):
    # Work directly with P_d^p in the lambda basis. Every base is in 1+p^3 O.
    one = ring([1])
    xi = ring([1, -1])
    xi_j = one
    result = one
    for j in range(1, p):
        xi_j = xi_j * xi % cyclotomic
        base = one + t * xi_j
        result = result * base.pow_mod(coefficients[j] % (p**precision), cyclotomic) % cyclotomic
    return result


def check_fixed_target(p, accuracy):
    h = 3
    bound = accuracy + 2 * h - 1
    precision = bound + 9
    modulus = p**precision
    e = p - 1
    t_j, characters, k = projector(p, accuracy, precision)
    a, b, c = local_fermat_point(p, h, precision)
    t = c * pow(a, -1, modulus) % modulus
    t_second = c * pow(b, -1, modulus) % modulus
    slope_modulus = p ** (precision - h)
    slopes = {}
    for s in k:
        ga = weight_series(t, s, p, h, precision, characters) // p**h
        gb = weight_series(t_second, s, p, h, precision, characters) // p**h
        slopes[s] = -gb * pow(ga, -1, slope_modulus) % slope_modulus
        assert (slopes[s] - 1 - pow(characters[2], s, modulus) * t) % (p ** (2 * h)) == 0
    assert valuation(slopes[1] - slopes[p - 2], p, precision) == h
    assert min(k[s] + h - 1 + valuation(slopes[1] - u, p, precision)
               for s, u in slopes.items() if s != 1) == bound

    ring = fmpz_mod_poly_ctx(modulus)
    cyclotomic = ring([(-1) ** j * comb(p, j + 1) for j in range(p)])
    pa = product_of_factors(ring, cyclotomic, t, t_j, p, precision)
    pb = product_of_factors(ring, cyclotomic, t_second, t_j, p, precision)
    cases = [(1, 0), (0, 1), (1, 1), (1, -1), (1 + p, 1), (1 + p**2, 1)]
    cases += [(slopes[1] % (p**depth) + p**depth, 1) for depth in range(3, bound + 2)]
    cases.append((slopes[1], 1))
    observed = []
    for x, y in cases:
        value = pa.pow_mod(x % modulus, cyclotomic) * pb.pow_mod(y % modulus, cyclotomic)
        difference = value % cyclotomic - 1
        depth = min(e * valuation(int(difference[j]), p, precision) + j for j in range(e))
        assert depth < e * precision
        # The product is P^p, so remove one extra e before the U_2 logarithm test.
        direct = (depth - e - 2) // e
        predicted = min(k[s] + h - 1 - int(s == 1)
                        + valuation((x - u * y) % slope_modulus, p, precision - h)
                        for s, u in slopes.items())
        assert direct == predicted <= bound
        observed.append(direct)
    assert observed[:6] == [1, 1, 4, 1, 2, 3]
    assert observed[-1] == bound
    return len(cases), observed[:6], bound


def full_symbol_vector(p, numerator, denominator):
    # u = numerator/denominator is the distinguished value of eta at a zero.
    order = p * p
    norm = sum(numerator ** (p * j) * denominator ** (p * (p - 1 - j)) for j in range(p))
    if (numerator - denominator) % p == 0:
        assert norm % p == 0 and norm % (p * p) != 0
        norm //= p
    factors = fmpz(norm).factor()
    assert prod(q**w for q, w in factors) == norm
    values = [0] * (order - 1)
    for prime, w in factors:
        assert prime.is_prime()
        q = int(prime)
        u = numerator * pow(denominator, -1, q) % q
        z = pow(u, p, q)
        assert q % order == 1 and z != 1 and pow(z, p, q) == 1
        log = {pow(z, j, q): j for j in range(p)}
        for n in range(1, order):
            value = (1 - pow(u, n, q)) % q
            assert value
            values[n - 1] = (values[n - 1] + int(w) * log[pow(value, (q - 1) // p, q)]) % p
    return values, len(factors)


def check_integer_rows():
    checks = []
    for p in (3, 5, 7):
        # m_a=p^2-1, m_b=1 give exactly v_p(m_a+m_b)=2.
        values, count = full_symbol_vector(p, 1 - p**2, 1)
        assert not any(values)
        checks.append(("central", p, len(values), count, 0))
    for p, d, actual in [(3, 1, -8), (5, 1, -24), (5, 7, -18), (7, 18, -31)]:
        assert (actual - d) % (p * p) == 0 and pow(d, p - 1, p * p) == 1
        actual_row, left_count = full_symbol_vector(p, -actual, 1)
        reference, right_count = full_symbol_vector(p, -d, 1)
        assert actual_row == reference
        checks.append(("unit row", p, len(reference), (left_count, right_count),
                       sum(v != 0 for v in reference)))
    assert any(row[-1] for row in checks)
    return checks


def check_central_second_symbol(p, ma, mb):
    """All conjugate p²-symbols, using the integer-selected branch at each prime."""
    assert valuation(ma + mb, p, 4) == 2
    S = (ma + mb) // (p * p) * pow(mb, -1, p) % p
    order = p * p
    numerator = -ma
    norm = sum(numerator ** (p * j) * mb ** (p * (p - 1 - j)) for j in range(p))
    assert norm % p == 0 and norm % order != 0
    norm //= p
    factors = fmpz(norm).factor()
    assert prod(q**w for q, w in factors) == norm
    totals = {j: 0 for j in range(1, order) if j % p}
    for prime, multiplicity in factors:
        q = int(prime)
        assert prime.is_prime() and q % order == 1
        u = numerator * pow(mb, -1, q) % q
        table = {pow(u, i, q): i for i in range(order)}
        assert len(table) == order
        for j in totals:
            v = pow(u, j, q)
            conjugate = pow(v, 1 + p, q)
            value = pow((1 + conjugate) * pow(1 + v, -1, q), 2, q) * pow(v, -p, q) % q
            totals[j] = (totals[j] + int(multiplicity) * table[pow(value, (q - 1) // order, q)]) % order
    for j, total in totals.items():
        assert total == -p * j**2 * S * pow(2, -1, p) % order, (p, ma, mb, j, total)
    return len(totals), len(factors), totals[1]


def upper_symbol_at_prime(p, t, q, u, indices, base_layer=2):
    """Read W over an F_1 mark or its conjugate quotient V over an F_2 mark."""
    fq = fmpz_mod_poly_ctx(q)
    x = fq([0, 1])
    order = p**t
    polynomial = x ** (p ** (t - base_layer)) - u
    _, factors = polynomial.factor()
    assert prod(f ** multiplicity for f, multiplicity in factors) == polynomial
    row = dict.fromkeys(indices, 0)
    degrees = []
    for factor, multiplicity in factors:
        assert multiplicity == 1
        degree = factor.degree()
        degrees.append(degree)
        theta = x % factor
        table = {}
        root = fq([1])
        for i in range(order):
            table[tuple(map(int, root.coeffs()))] = i
            root = root * theta % factor
        assert len(table) == order and root == 1
        exponent = (q**degree - 1) // order
        for j in row:
            v = theta.pow_mod(j, factor)
            if base_layer == 1:
                unit = (1 + v) ** 2 * v.pow_mod(order - 1, factor) % factor
            else:
                top = v.pow_mod(1 + p, factor) + 1
                ratio = top * (1 + v).inverse_mod(factor) % factor
                unit = ratio * ratio * v.pow_mod(order - p, factor) % factor
            symbol = unit.pow_mod(exponent, factor)
            row[j] = (row[j] + table[tuple(map(int, symbol.coeffs()))]) % order
    return row, degrees


def check_upper_layers(p, h, ma, mb):
    assert valuation(ma + mb, p, h + 1) == h - 1
    S = (ma + mb) // p ** (h - 1) * pow(mb, -1, p) % p
    value = sum((-ma) ** (p * j) * mb ** (p * (p - 1 - j)) for j in range(p))
    assert value % p == 0 and value % (p * p) != 0
    factors = fmpz(value // p).factor()
    assert prod(q**w for q, w in factors) == value // p
    indices = [j for j in range(1, p ** (h - 1)) if j % p]
    totals = {t: dict.fromkeys(indices, 0) for t in range(2, h)}
    top_degrees = set()
    for prime, multiplicity in factors:
        assert prime.is_prime()
        q = int(prime)
        u = -ma * pow(mb, -1, q) % q
        previous = None
        for t in totals:
            row, degrees = upper_symbol_at_prime(p, t, q, u, indices)
            for j, v in row.items():
                if previous is not None:
                    assert v % (p ** (t - 1)) == previous[j]
                totals[t][j] = (totals[t][j] + int(multiplicity) * v) % (p**t)
            previous = row
            if t == h - 1:
                top_degrees.update(degrees)
    for t, row in totals.items():
        for j, v in row.items():
            expected = -p ** (h - 2) * j**2 * S * pow(2, -1, p)
            assert v == expected % (p**t), (p, t, j, v, expected)
    return len(indices), len(factors), sorted(top_degrees), totals[h - 1][1]


def check_base_layer(p, H, u, v):
    assert valuation(u + v, p, H + 1) == H
    norm = sum((-u) ** n * v ** (p - 1 - n) for n in range(p))
    assert norm % p == 0 and norm % (p * p) != 0
    factors = fmpz(norm // p).factor()
    assert prod(q**w for q, w in factors) == norm // p
    indices = [j for j in range(1, p**H) if j % p]
    totals = dict.fromkeys(indices, 0)
    upper_degrees = set()
    for prime, w in factors:
        assert prime.is_prime()
        q = int(prime)
        z = -u * pow(v, -1, q) % q
        row, degrees = upper_symbol_at_prime(p, H, q, z, indices, base_layer=1)
        for j, entry in row.items():
            totals[j] = (totals[j] + int(w) * entry) % (p**H)
        upper_degrees.update(degrees)
    S = (u + v) // p**H * pow(v, -1, p) % p
    for j, obtained in totals.items():
        assert obtained == -p ** (H - 1) * j**2 * S * pow(2, -1, p) % (p**H)
    return len(indices), len(factors), sorted(upper_degrees), totals[1]


def check_branch_trace(p, t, q):
    assert fmpz(q).is_prime() and (q - 1) % (p * p) == 0
    for seed in range(2, q):
        u = pow(seed, (q - 1) // (p * p), q)
        z = pow(u, p, q)
        if z != 1:
            break
    indices = list(range(1, p))
    full, degrees = upper_symbol_at_prime(p, t, q, z, indices, base_layer=1)
    selected = [upper_symbol_at_prime(p, t, q, u * pow(z, r, q) % q, indices)[0]
                for r in range(p)]
    for j in indices:
        assert (sum(row[j] for row in selected) - p * full[j]) % (p**t) == 0
    return sorted(set(degrees)), full[1], [row[1] for row in selected]


def check_critical_terms(p, h):
    E = p * (p - 1)
    precision = h + 2
    ring = fmpz_mod_poly_ctx(p**precision)
    pi = ring([0, 1])
    eta = 1 - pi
    phi = sum((eta ** (p * j) for j in range(p)), ring([0]))
    p_over_pi = ring([-int(phi[i]) for i in range(1, E + 1)])

    def depth(poly):
        reduced = poly % phi
        return min(E * valuation(int(reduced[j]), p, precision) + j for j in range(E))

    S = 2
    normalized = 1 - S * p ** (h - 2) * p_over_pi
    proposed_root = 1 + S * pi ** (E - 1)
    assert depth(normalized - 1) == (h - 1) * E - 1
    assert depth(proposed_root.pow_mod(p ** (h - 2), phi) - normalized) >= (h - 1) * E
    assert depth((1 - eta.pow_mod(p, phi)) - pi**p) >= p + 1
    for j in (1, 2, p - 1, p + 1):
        W = 2 + eta.pow_mod(j, phi) + eta.pow_mod((-j) % (p * p), phi)
        shifted = j * (p + 1) % (p * p)
        next_W = 2 + eta.pow_mod(shifted, phi) + eta.pow_mod((-shifted) % (p * p), phi)
        assert depth(next_W - W) == p + 1
        assert depth(2 * (next_W - W) - j**2 * pi ** (p + 1) * W) >= p + 2
    return E - 1, p + 1


def first_case_local_point(p):
    # Perturb a primitive sixth root, then solve i^p=r^p-1 by Hensel digits.
    sixth = next(n for n in range(1, p) if (n * n - n + 1) % p == 0)
    precision = 25
    r = teich(sixth, p, precision) % (p**5) + p**4
    target = r**p - 1
    i = (r - 1) % p
    for n in range(1, precision):
        residual = (target - i**p) % (p ** (n + 2))
        assert residual % (p ** (n + 1)) == 0
        digit = (residual // (p ** (n + 1))) * pow(i, 1 - p, p) % p
        i += digit * p**n
    assert (i**p - target) % p ** (precision + 1) == 0
    assert all(pow(v, p - 1, p**4) == 1 for v in (i, -r, 1))
    return i, -r, 1


def check_first_case_deviation(p):
    coordinates = first_case_local_point(p)
    s = sum(coordinates)
    H = valuation(s, p, 25)
    assert 4 <= H and 2 * H + 2 <= 25
    precision = 2 * H
    modulus = p**precision
    ring = fmpz_mod_poly_ctx(modulus)
    e = p - 1
    cyclotomic = ring([(-1) ** n * comb(p, n + 1) for n in range(p)])
    xi = ring([1, -1])
    characters = [0] + [teich(n, p, precision) for n in range(1, p)]
    xi_powers = [xi.pow_mod(n, cyclotomic) for n in range(p)]
    gauss = sum((characters[n] * xi_powers[n] for n in range(1, p)), ring([0]))
    observed = []
    for n in range(3):
        j, k = coordinates[(n + 1) % 3], coordinates[(n + 2) % 3]
        r = -j * pow(k, -1, modulus) % modulus
        L = sum(pow(characters[l], -1, modulus) * pow(r, l, modulus) for l in range(1, p))
        assert L % p == 0
        factor = (j - k) * pow(e * j * k * (1 - pow(r, p, modulus)), -1, modulus)
        predicted = (-s * factor * L) % modulus
        product = ring([1])
        for l in range(1, p):
            xi_l = xi_powers[l]
            denominator = k + j * xi_l
            inverse = denominator.pow_mod(e * modulus - 1, cyclotomic)
            assert denominator * inverse % cyclotomic == 1
            R = 1 - s * (1 + xi_l) * inverse % cyclotomic
            exponent = characters[l] * pow(e, -1, modulus) % modulus
            product = product * R.pow_mod(exponent, cyclotomic) % cyclotomic
        assert product == (1 + predicted * gauss) % cyclotomic
        observed.append(valuation(predicted, p, precision))
    assert min(observed) >= H + 1
    return H, observed


if __name__ == "__main__":
    for prime in (11, 13, 17, 37, 59):
        for accuracy in (4, 6):
            print("direct cyclotomic products", prime, accuracy, check_fixed_target(prime, accuracy))
    for result in check_integer_rows():
        print("global residue symbols", *result)
    for prime, ma, mb in [(3, 8, 1), (5, 24, 1), (7, 48, 1),
                          (3, 7, 2), (5, 18, 7), (7, 31, 18)]:
        print("central second symbols", prime, ma, mb, check_central_second_symbol(prime, ma, mb))
    for prime, depth in [(3, 4), (3, 5), (5, 4)]:
        print("upper residue fields", prime, depth,
              check_upper_layers(prime, depth, prime ** (depth - 1) - 1, 1))
    for prime, H, v in [(5, 2, 1), (5, 3, 1), (5, 3, 2), (7, 2, 3),
                        (11, 2, 3), (13, 2, 2)]:
        print("base-field principal ideals", prime, H, v,
              check_base_layer(prime, H, prime**H - v, v))
    for q in (101, 251):
        print("sum of selected branches", q, check_branch_trace(5, 3, q))
    for prime, depth in [(11, 3), (13, 4), (17, 5), (37, 3)]:
        print("mixed-characteristic central terms", prime, depth, check_critical_terms(prime, depth))
    for prime in (13, 19, 31, 37, 43):
        print("three first-case local rows", prime, check_first_case_deviation(prime))

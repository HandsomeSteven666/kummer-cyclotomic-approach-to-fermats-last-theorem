"""Exact integer resultants and local checks for the three complementary ideals."""

from functools import lru_cache
from itertools import count, product
from math import prod

from flint import fmpz_mat, fmpz_mod_poly_ctx, fmpz_poly
from sympy import primerange

from verify_weight_one_residual_lifts import projected_log, rational_log, split_value, teich


@lru_cache(maxsize=None)
def prime_factors(n):
    factors = n.factor()
    assert all(q.is_prime() for q, _ in factors)
    assert prod(q**v for q, v in factors) == n
    return frozenset(int(q) for q, _ in factors)


def roots_of_order_p(p, q):
    for seed in count(2):
        z = pow(seed, (q - 1) // p, q)
        if z != 1:
            return [pow(z, i, q) for i in range(1, p)]


def resultant_sieve():
    x = fmpz_poly([0, 1])
    cubic = x**3 - (1 - x)**2
    prime_count = norm_count = split_count = empty_split = 0
    first_case_exceptions = []
    second_case_exceptions = []
    height_exceptions = []
    for p in primerange(11, 252):
        phi = fmpz_poly([1] * p)
        # Product over k equals Res(Phi_p(X), ((1-X)^p-1)/(-X)).
        # Multiplication by -X has absolute norm one.
        values = [abs(phi.resultant(1 - x - x**k)) for k in range(1, p)]
        assert min(values) > 0
        assert prod(values) == abs(phi.resultant((1 - x)**p - 1))
        assert abs(phi.resultant(cubic)) == abs(cubic.resultant(x**p - 1))
        norm_count += len(values)
        candidates = {q for value in set(values) for q in prime_factors(value)
                      if (q - 1) % (p * p) == 0}
        split_part = 1
        for q in sorted(candidates):
            power = q
            while any(value % (power*q) == 0 for value in values):
                power *= q
            split_part *= power
            roots = set(roots_of_order_p(p, q))
            assert any((1 - z) % q in roots for z in roots)
            if pow(p, (q - 1) // p, q) == 1:
                second_case_exceptions.append((p, q))
        if 4*split_part**p >= 2**((p-1)**2):
            height_exceptions.append((p, split_part))
        if candidates:
            first_case_exceptions.append((p, sorted(candidates)))
        else:
            empty_split += 1
        prime_count += 1
        split_count += len(candidates)
    print("exponents, individual resultants, split pairs, exponents without a split prime:",
          prime_count, norm_count, split_count, empty_split)
    print("first-case exceptions to separation by the splitting test:", first_case_exceptions)
    print("second-case exceptions after the power test:", second_case_exceptions)
    print("first-case exceptions to the split-part height comparison:", height_exceptions)
    assert not second_case_exceptions
    assert not height_exceptions


def cusp_phases():
    total = 0
    for p, q in ((11, 23), (13, 53), (17, 103), (37, 149), (59, 709)):
        for z in roots_of_order_p(p, q):
            for (a, b, c), phases, signs in (
                    ((-1, 0, 1), (1, 2, -1), (-1, 1, -1)),
                    ((0, -1, 1), (2, 1, 1), (1, -1, -1))):
                def factors(w):
                    lam_inv = pow(1 - w, -1, q)
                    original = (a + w*c, b + w*c, (a + w*b)*lam_inv)
                    complementary = (a+b + w*(b+c), a+b + w*(a+c),
                                     (a+c + w*(b+c))*lam_inv)
                    return original, complementary

                raw, cuts = factors(z)
                conjugates, cut_conjugates = factors(pow(z, -1, q))
                for original, conjugate, cut, cut_conjugate, phase, sign in zip(
                        raw, conjugates, cuts, cut_conjugates, phases, signs):
                    rho = original * pow(conjugate, -1, q) % q
                    assert rho == sign * pow(z, phase, q) % q
                    cut_power = pow(cut * pow(cut_conjugate, -1, q), p, q)
                    assert cut_power in (1, q - 1)
                    assert (cut_power**2 * pow(rho, -2, q)) % q == pow(z, -2*phase, q)
                    total += 1
    print("marked original and complementary cusp phases:", total)


def local_digits():
    checks = 0
    for p, h in ((11, 3), (13, 4), (37, 3), (59, 5)):
        precision = p*h + 2
        modulus = p**precision
        a = teich(2, p, precision)
        c = 3 * p**h
        b = (-a - c**p // p * pow(a, 1-p, modulus)) % modulus
        assert (pow(a, p, modulus) + pow(b, p, modulus) + c**p) % modulus == 0
        # p log(m_d) = log(d+c). Comparison uses only a local Fermat point.
        logs = [rational_log(p, d+c, h+1) for d in (a, b)]
        T = (c // p**h) * pow(a, -1, p) % p
        assert all(value % p**h == 0 for value in logs)
        Ka, Kb = [value // p**h % p for value in logs]
        assert (Ka-Kb) % p == 2*T % p
        if h == 3:
            assert (Ka, Kb) == (T, -T % p)
        inverse_two = pow(2, -1, p)
        for u, v, x, y, expected in ((1, 2, 2, -1, 2*T), (2, 1, -1, 2, -2*T),
                                     (-1, 1, 1, 1, -T)):
            assert (inverse_two*(u*x*Ka + v*y*Kb) - expected) % p == 0
            checks += 1
        for j, k in ((2, 3), (4, 1), (1, 5)):
            s = 3 * p**h
            i = s-j-k
            diff = projected_log(p, i+j, i+k, h) + projected_log(p, j, k, h)
            expected = (s//p) * (j-k) * pow((j+k)**2, -1, p**h)
            assert (diff-expected) % p**h == 0
            checks += 1
    print("weight-one logarithm and local digit comparisons:", checks)


def rank_mod_p(rows, p):
    matrix = [list(row) for row in rows]
    rank = 0
    for column in range(len(matrix[0])):
        pivot = next((r for r in range(rank, len(matrix)) if matrix[r][column] % p), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        inverse = pow(matrix[rank][column], -1, p)
        for r in range(rank + 1, len(matrix)):
            multiplier = matrix[r][column] * inverse % p
            matrix[r] = [(v - multiplier*w) % p for v, w in zip(matrix[r], matrix[rank])]
        rank += 1
    return rank


def mixed_first_case():
    checked = 0
    for p, q in ((11, 23), (13, 53), (37, 149), (59, 709)):
        z = roots_of_order_p(p, q)[0]
        for b in range(1, p-1):
            coordinates = (1, b, (-1-b) % p)
            for choices in product((1, -1), repeat=3):
                rows = []
                for index, side in enumerate(choices):
                    j, k = (index+1) % 3, (index+2) % 3
                    phase = coordinates[k] * pow(coordinates[j]+coordinates[k], -1, p) % p
                    for left, right, exponent in ((0, 1, 2*(1-phase)), (1, 0, -2*phase)):
                        # At a prime of M_j or M_k the omitted coordinate is -1.
                        def ratio(u, v):
                            return (u+z*v) * pow(u+pow(z, -1, q)*v, -1, q) % q
                        original = pow(z, -2*phase, q) * ratio(left, right) % q
                        cut = pow(ratio(left-1, right-1), p, q)
                        rho = original if side == 1 else cut * pow(original, -1, q) % q
                        assert rho == pow(z, side*exponent, q)
                    row = [0]*3
                    row[index] = 2*side * pow(p-1, -1, p)
                    row[j], row[k] = -2*side*(1-phase), -2*side*phase
                    rows.append(row)
                assert rank_mod_p(rows, p) == 3
                checked += 1
    print("mixed first-case sign choices and their three reciprocity rows:", checked)


def upper_factors(p, q, z=None):
    order = p*p
    assert (q-1) % order == 0
    for seed in count(2):
        theta = pow(seed, (q-1)//order, q)
        mark = pow(theta, p, q)
        if mark != 1 and (z is None or mark == z):
            break
    delta = [teich(j, p, 2) for j in range(1, p)]
    b = [prod((1 - pow(theta, j*(1+p*i) % order, q)) % q for j in delta) % q
         for i in range(p)]
    return theta, b


def upper_circular_unit():
    p = 37
    order = p*p
    records = []
    for q in (238207, 714619, 33406339):
        z, bare, correction, actual = split_value(p, q)
        theta, b = upper_factors(p, q, z)
        assert prod(b) % q == p
        unit = prod(pow(v * pow(b[0], -1, q), p-1-i, q) for i, v in enumerate(b)) % q
        assert pow(unit, (q-1)//p, q) == pow(z, correction, q)
        assert (bare + correction) % p == actual
        dlog = {pow(z, r, q): r for r in range(p)}
        uniformizer_symbol = sum(r*dlog[pow(v, (q-1)//p, q)] for r, v in enumerate(b))
        assert (uniformizer_symbol + correction) % p == 0
        gamma = [b[(r+1) % p] * pow(b[r], -1, q) % q for r in range(p)]
        symbols = [dlog[pow(v, (q-1)//p, q)] for v in gamma]
        assert sum(symbols) % p == sum(r*v for r, v in enumerate(symbols)) % p == 0
        assert sum(r*r*v for r, v in enumerate(symbols)) % p == 2*correction % p
        matrix = [[symbols[(r+j) % p] for r in range(p)] for j in range(p)]
        rank = rank_mod_p(matrix, p)
        if correction:
            assert rank == p-2
        else:
            assert rank < p-2
        high_dlog = {pow(theta, r, q): r for r in range(order)}
        high_symbols = [high_dlog[pow(v, (q-1)//order, q)] for v in gamma]
        assert all(t % p == u for t, u in zip(high_symbols, symbols))
        assert sum(high_symbols) % order == 0
        # Omit a norm-one dependent column and an augmentation-dependent row.
        minor = fmpz_mat([[high_symbols[(j+r) % p] for r in range(p-1)]
                          for j in range(p-1)])
        determinant = int(minor.det()) % order
        assert determinant % p == 0
        assert (determinant != 0) == (correction != 0)
        epsilon_symbols = [high_dlog[pow(p * pow(v, -p, q), (q-1)//order, q)] for v in b]
        assert all(t % p == 0 for t in epsilon_symbols)
        epsilon_digits = [t//p for t in epsilon_symbols]
        assert all((epsilon_digits[(r+1) % p] - epsilon_digits[r] + symbols[r]) % p == 0
                   for r in range(p))
        assert sum(r*t for r, t in enumerate(epsilon_digits)) % p == correction
        if correction:
            assert any(epsilon_symbols)
        residual = [sum(r*high_symbols[(j+r) % p] for r in range(p)) % order
                    for j in range(p-1)]
        assert all(v % p == 0 for v in residual)
        records.append((correction, matrix[:p-1], [v//p for v in residual]))
        print("upper circular units: q, bare, unit symbol, rank, determinant/p mod p:",
              q, bare, correction, rank, determinant//p)
    # Select opposite weighted moments and solve the unit restrictions mod p^2.
    u1, matrix1, residual1 = records[0]
    u2, matrix2, residual2 = records[1]
    weight2 = -u1 * pow(u2, -1, p) % p
    rows = [a+b for a, b in zip(matrix1, matrix2)]
    assert rank_mod_p(rows, p) == p-2
    for x, y in ((1, 0), (0, 1), (1, 1), (1, 2), (3, 3)):
        augmented = [row + [(x*a + y*weight2*b) % p]
                     for row, a, b in zip(rows, residual1, residual2)]
        assert (rank_mod_p(augmented, p) == p-2) == (x == y)
    extra = 1385429
    theta, b = upper_factors(p, extra)
    z = pow(theta, p, extra)
    dlog = {pow(z, r, extra): r for r in range(p)}
    column = [dlog[pow(b[r+1] * pow(b[r], -1, extra), (extra-1)//p, extra)]
              for r in range(p-1)]
    assert pow(p, (extra-1)//p, extra) != 1
    assert rank_mod_p([row+[v] for row, v in zip(rows, column)], p) == p-1
    print("two-prime lift equations and a single extra prime with a nontrivial p symbol")


def wild_unit_digit():
    for p in (11, 13, 17, 37):
        ring = fmpz_mod_poly_ctx(p)
        delta = ring([0, 1])
        eta = 1-delta
        modulus = delta ** (p*(p-1))
        teich_indices = {teich(j, p, 2) for j in range(1, p)}
        full_norm = partial_norm = power = ring([1])
        geometric = ring([0])
        for j in range(1, p*p):
            geometric += power
            power = power*eta % modulus
            if j % p:
                full_norm = full_norm*geometric % modulus
            if j in teich_indices:
                partial_norm = partial_norm*geometric % modulus
        b0 = delta**(p-1) * partial_norm % modulus
        first_digit = b0.pow_mod(p-1, modulus)
        assert not first_digit.is_zero()
        # Cancel equal powers of delta in Phi_(p^2)(1) / b0^p before reducing.
        assert full_norm == (1+first_digit)*partial_norm.pow_mod(p, modulus) % modulus
        print("wild conductor at the prime above", p, "exact exponent", p)


if __name__ == "__main__":
    cusp_phases()
    local_digits()
    mixed_first_case()
    upper_circular_unit()
    wild_unit_digit()
    resultant_sieve()

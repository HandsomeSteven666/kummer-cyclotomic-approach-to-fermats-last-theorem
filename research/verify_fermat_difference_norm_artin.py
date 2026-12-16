"""Exact finite-field checks for the two orientations of a Fermat difference norm."""

from math import gcd

from flint import fmpz_mod_poly_ctx
from sympy import factorint, primitive_root, primerange

from verify_fermat_equal_coordinate_radicals import split_data


def derivative(values, j):
    p = len(values)
    return -sum(values[(j + k) % p] * pow(k, -1, p) for k in range(1, p)) % p


def marked_prime(p, q):
    exponent, roots, values = split_data(p, q)
    z = roots[1] * pow(roots[0], -1, q) % q
    assert (q - 1) % (p * p) == 0
    # Recover the interpolant by Lagrange's delta polynomials 1-(X-j)^(p-1).
    # Its coefficient of X^k for k>0 is -sum_j f(j)*j^(p-1-k) mod p.
    coeffs = [values[0]] + [
        -sum(v * pow(j, p - 1 - k, p) for j, v in enumerate(values)) % p
        for k in range(1, p)
    ]
    assert not any(coeffs[p - 2:])
    slopes = [sum(k * coeffs[k] * pow(j, k - 1, p) for k in range(1, p)) % p
              for j in range(p)]
    assert slopes == [derivative(values, j) for j in range(p)]
    critical = [j for j in range(p) if slopes[j] == 0]
    logarithms = {pow(z, j, q): j for j in range(p)}
    constants = {h: logarithms[pow(p * (1 + pow(z, h, q)), exponent, q)]
                 for h in range(1, p)}
    all_marks = [(m, n) for m in range(p) for n in range(p) if m != n
                 and values[m] == constants[(m - n) % p]
                 and values[n] == constants[(n - m) % p]]
    assert not any(m in critical and n in critical for m, n in all_marks)
    zeros = [j for j, value in enumerate(values) if value == 0]
    marks = []
    for m in zeros:
        for n in zeros:
            if m == n:
                continue
            h = (m - n) % p
            if any(pow(p * (1 + pow(z, k, q)), exponent, q) != 1 for k in (h, -h)):
                continue
            difference = (derivative(values, m) - derivative(values, n)) % p
            marks.append((m, n, difference))
            # Compute both principal-divisor contributions independently by enumerating
            # embeddings over q, with a=1, b=z^h and c=-roots[m] modulo q.
            b, c = pow(z, h, q), -roots[m]
            assert (1 + pow(b, p, q) + pow(c, p, q)) % q == 0
            totals = []
            for coordinate in (1, b):
                theta = -c * pow(coordinate, -1, q) % q
                total = 0
                for k in range(1, p):
                    local_z = pow(z, k, q)
                    symbol = pow(1 - theta * local_z, exponent, q)
                    total += next(i for i in range(p) if pow(local_z, i, q) == symbol)
                totals.append(total % p)
            assert (totals[1] - totals[0]) % p == difference
    return marks, critical, len(all_marks)


def principal_readings(p, a, c):
    """Read (1 + zeta^s*c/a) at every prime of K dividing c^p + 2*a^p away from 2p."""
    B = c**p + 2 * a**p
    sums = [0] * p
    for q, multiplicity in factorint(abs(B)).items():
        if q in (2, p):
            continue
        ring = fmpz_mod_poly_ctx(q)
        x = ring.gen()
        for polynomial, _ in ring([1] * p).factor()[1]:
            exponent = (q**polynomial.degree() - 1) // p
            powers = [pow(x, s, polynomial) for s in range(p)]
            for s in range(1, p):
                residue = 1 + ((c * pow(a, -1, q)) % q) * powers[s]
                symbol = pow(residue, exponent, polynomial)
                sums[s] += multiplicity * powers.index(symbol)
    return [value % p for value in sums]


def check_local_formula():
    samples = nonzero = 0
    for p in (5, 7, 11):
        for a in range(1, 5):
            for c in range(-4, 5):
                B = c**p + 2 * a**p
                if gcd(a, c) != 1 or (a * c * (a + c) * B) % p == 0:
                    continue
                quotient = (pow(B, p - 1, p * p) - 1) // p
                slope = c * pow(a + c, -1, p) * quotient % p
                assert principal_readings(p, a, c) == [s * slope % p for s in range(p)]
                samples += 1
                nonzero += bool(slope)
    assert nonzero > 0
    return samples, nonzero


def wild_table(p, x):
    """Formula (14) by global reciprocity on integral representatives modulo p^2."""
    def teich(u):
        v = pow(u, p, p * p)
        return v if 2 * v < p * p else v - p * p

    b, c = teich(x), teich(-1 - x)
    # s=0 pairs a rational unit with b-zeta. At b=1 use conjugation.
    quotient = (pow(1 + c, p - 1, p * p) - 1) // p
    first = -quotient * pow(2, -1, p) if b == 1 else quotient * pow(b - 1, -1, p)
    table = [first % p] + [0] * (p - 1)
    norm_d = sum(b**i for i in range(p))
    norm_y = sum((-c)**i for i in range(p))
    factors = factorint(norm_d * norm_y)
    for q, limit in factors.items():
        if q == p:
            continue
        assert (q - 1) % p == 0
        z0 = pow(int(primitive_root(q)), (q - 1) // p, q)
        modulus = q**(limit + 1)
        for j in range(1, p):
            z = pow(z0, j, q)
            root = z
            while pow(root, p, modulus) != 1:
                root -= (pow(root, p, modulus) - 1) * pow(p * pow(root, p - 1, modulus), -1, modulus)
                root %= modulus
            logarithms = {pow(z, i, q): i for i in range(p)}

            def valuation_unit(value):
                value %= modulus
                assert value
                power = 0
                while value % q == 0:
                    power += 1
                    value //= q
                return power, value % q

            vd, d = valuation_unit(b - root)
            for s in range(1, p):
                vy, y = valuation_unit(1 + c * pow(root, s, modulus))
                # Tame symbol; the sign (-1)^(vd*vy) is a p-th power.
                residue = pow(y, vd, q) * pow(d, -vy, q) % q
                table[s] += logarithms[pow(residue, (q - 1) // p, q)]
    return [v % p for v in table]


def finite_log_reading(p, x, s):
    """Evaluate a nonzero entry of (14) by a trace in a finite etale algebra."""
    assert 0 < abs(s) < p
    t = (-1 - x) % p
    k = abs(s)
    w = -pow(t, -1, p) % p if s > 0 else -t % p
    ring = fmpz_mod_poly_ctx(p)
    y = ring.gen()
    modulus = y**k - w
    exclude = pow(x, k, p) == w
    if exclude:
        modulus = modulus // (y - x)
    if modulus.degree() == 0:
        return 0
    # Sum the finite logarithm on y/x using y^k=w before removing a root.
    log_coeffs = [0] * k
    inverse_x = pow(x, -1, p)
    step, divisor = 1, 1
    for j in range(1, p):
        step = step * inverse_x % p
        if j % k == 0:
            divisor = divisor * w % p
        log_coeffs[j % k] += step * divisor * pow(j, -1, p)
    slope_d = pow(1 - x, -1, p) if x != 1 else pow(2, -1, p)
    y_p = pow(y, p, modulus)
    numerator = ring(log_coeffs) * ((1 - y_p).inverse_mod(modulus) - slope_d)
    value = (numerator * (1 - inverse_x * y_p).inverse_mod(modulus)) % modulus
    trace = k * int(value[0]) - (int(value(x)) if exclude else 0)
    return -trace % p


def check_wild_slopes():
    expected = {
        (7, 2): [0, 5, 4, 1, 3, 1, 0],
        (7, 4): [0, 2, 3, 6, 4, 6, 0],
        (13, 3): [0, 12, 8, 5, 12, 12, 7, 12, 6, 9, 1, 7, 0],
        (13, 9): [0, 1, 5, 8, 1, 1, 6, 1, 7, 4, 12, 6, 0],
    }
    for p in (5, 7, 11, 13):
        candidates = [x for x in range(1, p - 1)
                      if (1 + pow(x, p, p*p) + pow(-1-x, p, p*p)) % (p*p) == 0]
        assert set(candidates) == {x for prime, x in expected if prime == p}
        for x in range(1, p - 1):
            table = wild_table(p, x)
            for s in range(1, p):
                assert table[s] == finite_log_reading(p, x, s) == finite_log_reading(p, x, s - p)
            if x not in candidates:
                continue
            assert table == expected[p, x]
            swapped = expected[p, pow(x, -1, p)]
            assert (swapped[1] + table[-2]) % p
            print("Local slope and weighted table", p, x, table)


def check_first_case_sieve():
    prime_count = slope_count = 0
    excluded = [0, 0]
    second_tests = []
    for p in primerange(5, 10000):
        prime_count += 1
        modulus = p * p
        lifts = [pow(x, p, modulus) for x in range(p)]
        candidates = {x for x in range(1, p - 1)
                      if (1 + lifts[x] + lifts[p - 1 - x]) % modulus == 0}
        slope_count += len(candidates)
        while candidates:
            x = min(candidates)
            y = pow(x, -1, p)
            orbit = {x, y, (-1 - x) % p, (-1 - y) % p,
                     pow(-1 - x, -1, p), pow(-1 - y, -1, p)}
            assert orbit <= candidates
            candidates -= orbit
            for s in (1, 2):
                def fails(t):
                    return (finite_log_reading(p, pow(t, -1, p), s)
                            + finite_log_reading(p, t, -1 - s)) % p

                if any(fails(t) for t in sorted(orbit)):
                    excluded[s - 1] += 1
                    if s == 2:
                        second_tests.append((p, x))
                    break
            else:
                raise AssertionError(("surviving orbit", p, x))
    assert (prime_count, slope_count, excluded) == (1227, 2380, [803, 2])
    assert second_tests == [(1093, 151), (3511, 756)]
    for (p, x), witness in zip(second_tests, (529, 2115)):
        assert (finite_log_reading(p, pow(x, -1, p), 2)
                + finite_log_reading(p, x, -3)) % p == witness
    print("First case below 10000:", prime_count, slope_count, excluded, second_tests)


if __name__ == "__main__":
    cases = (
        (37, 20852609, ([(14, 24, 17), (24, 14, 20)], [], 2)),
        (37, 124663879, ([(1, 21, 28), (21, 1, 9)], [21, 29], 4)),
        (59, 483155839, ([(10, 11, 9), (11, 10, 50)], [], 2)),
        (157, 31873917689, ([(60, 108, 19), (108, 60, 138)], [108], 6)),
    )
    for p, q, expected in cases:
        observed = marked_prime(p, q)
        assert observed == expected, (p, q, observed)
        print(p, q, observed)
    first_marks, second_marks = cases[0][2][0], cases[1][2][0]
    assert (first_marks[0][2] + 6 * second_marks[0][2]) % 37 == 0
    print("Principal-ideal comparisons, including nonzero slopes:", check_local_formula())
    check_wild_slopes()
    check_first_case_sieve()

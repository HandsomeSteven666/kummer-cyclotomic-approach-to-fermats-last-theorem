"""Check the two norm manuscripts by finite field and exact integer arithmetic."""

from itertools import product
from math import gcd

from sympy import Poly, Rational, cyclotomic_poly, isprime, primitive_root, resultant, symbols


def valuation(value, p):
    if not value:
        raise ValueError("valuation requires a nonzero integer")
    count = 0
    while value % p == 0:
        count += 1
        value //= p
    return count


def order_p_log(value, root, p, q):
    value %= q
    for digit in range(p):
        if pow(root, digit, q) == value:
            return digit
    raise ValueError("element is outside the indicated order-p group")


def test_prime(p, zero_digit):
    step = p ** (3 if zero_digit else 2)
    multiple = 2
    while True:
        q = 1 + multiple * step
        if isprime(q) and (zero_digit or multiple % p):
            return q
        multiple += 2


def read_projector(ratio, z, p, q):
    """Evaluate e_1 mod p^2 first, then read the arithmetic Frobenius digit."""
    value = 1
    for i in range(1, p):
        teich = pow(i, p, p**2)
        exponent = pow((p - 1) * teich, -1, p**2)
        value = value * pow(ratio(pow(z, i, q)), exponent, q) % q
    power = pow(value, (q - 1) // p**2, q)
    return order_p_log(power, z, p, q)


def ratio(a, b, z, q):
    return (a + b * z) * pow(a + b * pow(z, -1, q), -1, q) % q


def check_character_rows():
    rows = 0
    for p in (5, 7, 11, 13, 37, 59):
        for zero in (False, True):
            q = test_prime(p, zero)
            z = pow(int(primitive_root(q)), (q - 1) // p, q)
            kappa = (q - 1) // p**2 % p
            for active, (a, b, c) in enumerate(((-z, 0, 1), (0, -z, 1), (-z, 1, 0))):
                assert (pow(a, p, q) + pow(b, p, q) + pow(c, p, q)) % q == 0
                ratios = (
                    lambda u: ratio(a, c, u, q),
                    lambda u: ratio(b, c, u, q),
                    lambda u: -pow(u, -1, q) * ratio(a, b, u, q) % q,
                )
                digits = ((None, 2, -1), (2, None, 1), (0, 0, None))[active]
                for i, expected in enumerate(digits):
                    if expected is not None:
                        assert read_projector(ratios[i], z, p, q) == expected * kappa % p
                        rows += 1

            # The three lambdas are read mod p; the coordinate reductions here are mod q.
            for b_mod_p in range(1, p - 1):
                coord = (1, b_mod_p, (-1 - b_mod_p) % p)
                lam = [coord[i] * pow(coord[i] + coord[(i + 1) % 3], -1, p) % p
                       for i in range(3)]
                det = (1 - lam[1]) * (1 - lam[2]) * (1 - lam[0]) + lam[0] * lam[1] * lam[2]
                assert det % p == (-2) % p
                for active in range(3):
                    coord_q = [0, 0, 0]
                    coord_q[active] = -z
                    coord_q[(active + 1) % 3] = 1
                    for offset, raw_digit in ((1, 2), (2, 0)):
                        i = (active + offset) % 3
                        a, b = coord_q[i], coord_q[(i + 1) % 3]

                        def normalized(u):
                            return pow(u, -2 * lam[i], q) * ratio(b, a, u, q) % q

                        expected = (raw_digit - 2 * lam[i]) * kappa % p
                        assert read_projector(normalized, z, p, q) == expected
                        rows += 1
    return rows


def gaussian_rank(matrix, p):
    rows = [[n % p for n in row] for row in matrix]
    rank = 0
    for col in range(len(rows[0])):
        pivot = next((i for i in range(rank, len(rows)) if rows[i][col]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        inverse = pow(rows[rank][col], -1, p)
        for i in range(rank + 1, len(rows)):
            coefficient = rows[i][col] * inverse % p
            rows[i] = [(a - coefficient * b) % p for a, b in zip(rows[i], rows[rank])]
        rank += 1
    return rank


def wedge(a, b):
    return [a[i] * b[j] - a[j] * b[i] for i in range(len(a)) for j in range(i + 1, len(a))]


def check_four_detectors():
    e, a, b, c = (tuple(int(i == j) for j in range(4)) for i in range(4))
    local = [wedge(a, (0, 0, 2, -1)), wedge(b, (0, 2, 0, 1))]
    detectors = [wedge(e, a), wedge(e, b), wedge(e, c), wedge((0, 1, 0, -2), (0, 0, 1, 2))]
    for p in (5, 7, 11, 37, 59, 67, 157):
        assert gaussian_rank(local, p) == 2
        assert gaussian_rank(detectors, p) == 4
        assert all(sum(x * y for x, y in zip(row, det)) % p == 0
                   for row in local for det in detectors)


def check_norm_layers():
    count = 0
    for p in (5, 7, 11, 37, 59):
        primes = [2, 3, test_prime(p, False), test_prime(p, True)]
        for ell in primes:
            for exponent in (1, -2, p, p**2, -2 * p**3):
                cutoff = valuation(ell ** (p - 1) - 1, p) + valuation(abs(exponent), p)
                for k in range(1, 9):
                    splits_to_power = pow(ell, (p - 1) * p * abs(exponent), p ** (k + 1)) == 1
                    assert splits_to_power == (k <= cutoff)
                    count += 1
    return count


def check_orbit_obstruction():
    p = 5
    counts = [0] * p
    for initial in product(range(p), repeat=p - 1):
        h = list(initial) + [-sum(initial) % p]
        weight = sum(i * n for i, n in enumerate(h)) % p
        counts[weight] += 1
        # Enumerate every solution by its initial value; all have the same total.
        for start in range(p):
            values = [start]
            for n in h[:-1]:
                values.append((values[-1] - n) % p)
            assert (values[0] - values[-1] + h[-1]) % p == 0
            assert sum(values) % p == weight
    assert counts == [125] * 5
    for p in (5, 7, 11, 37):
        for value in range(p):
            assert sum(-i * value for i in range(p)) % p == 0
    return sum(counts)


def check_arithmetic_example():
    p = 5
    assert all(isprime(n) for n in (7, 193, 601, 9851))
    z, x = symbols("z x")
    exponents = [i for i in range(25) if pow(i, 4, 25) == 1]
    period = sum(z**i for i in exponents)
    polynomial = x**5 - 10 * x**3 + 5 * x**2 + 10 * x + 1
    assert Poly(resultant(cyclotomic_poly(25, z), x - period, z), x) == Poly(polynomial**4, x)
    assert 2**5 * polynomial.subs(x, Rational(1, 2)) == 193
    for ell, expected in ((7, (20, 1, 0)), (193, (0, 0, 0))):
        first = p * (((ell**4 - 1) // p**2) * pow(4, -1, p) % p)
        digits = [order_p_log(pow(ell, (q - 1) // p, q), root, p, q)
                  for q, root in ((601, 423), (9851, 2234))]
        assert (first, *digits) == expected
        assert (first + 5 * digits[0]) % 25 == 0 and digits[1] == 0
    assert all(pow(5, (q - 1) // 5, q) == 1 for q in (601, 9851))
    q = 9851
    z25 = 169
    assert pow(z25, 5, q) == 2234 and pow(z25, 25, q) == 1
    periods = [sum(pow(z25, h * 6**i, q) for h in exponents) % q for i in range(5)]
    residues = [(1 - 2 * item) % q for item in periods]
    logs = [order_p_log(pow(item, (q - 1) // 5, q), 2234, 5, q) for item in residues]
    assert periods == [5834, 1428, 7342, 5041, 57]
    assert residues == [8035, 6996, 5019, 9621, 9738]
    assert logs == [2, 1, 0, 0, 2]
    weight = sum(i * n for i, n in enumerate(logs)) % 5
    assert sum(logs) % 5 == 0 and weight == 4
    a, c = 8307, 8500
    assert gcd(a, c) == 1 and valuation(c, 5) == 3
    assert pow(a, 4, 625) == 1 and (a + c, a - c) == (7**5, -193)
    assert pow(7, 4, 25) == pow(193, 4, 125) == 1
    return weight


def check_local_fermat_example():
    p, q, z = 37, 238207, 151153
    assert isprime(q) and valuation(q - 1, p) == 2
    assert z != 1 and pow(z, p, q) == 1
    for unit in (p, 1 - z, -p * z):
        assert pow(unit, (q - 1) // p, q) == 1
    assert pow(1 + z, (q - 1) // p, q) == 233589
    for w in (1, 2, 3):
        precision = p * w + 1
        modulus = q**precision
        lifted_root = pow(z, q ** (precision - 1), modulus)
        b = q**w
        a = -lifted_root * (1 + b**p * pow(p, -1, q)) % modulus
        assert (pow(a, p, modulus) + b**p + 1) % modulus == 0
        assert valuation((pow(a, p, modulus) + 1) % modulus, q) == p * w
        for unit in (a + 1, b + 1, p * (a + b)):
            assert pow(unit, (q - 1) // p, q) == 1
        assert pow(a - 1, (q - 1) // p, q) != 1


def check_cyclotomic_uniformizer():
    count = 0
    for p, q in ((5, 601), (5, 9851), (7, 30577), (11, 3631), (37, 238207)):
        assert isprime(q) and (q - 1) % p**2 == 0 and pow(p, (q - 1) // p, q) == 1
        xi = pow(int(primitive_root(q)), (q - 1) // p**2, q)
        teich = [pow(i, p, p**2) for i in range(1, p)]
        conjugates = []
        for i in range(p):
            period_norm = 1
            for u in teich:
                exponent = u * pow(1 + p, i, p**2) % p**2
                period_norm = period_norm * (1 - pow(xi, exponent, q)) % q
            conjugates.append(period_norm)
        norm = 1
        for conjugate in conjugates:
            norm = norm * conjugate % q
        assert norm == p
        values = []
        for shift in range(p):
            value = 1
            for i in range(p):
                value = value * pow(conjugates[(i + shift) % p], i, q) % q
            values.append(value)
        for i, value in enumerate(values):
            assert values[(i + 1) % p] * p % q == value * pow(conjugates[i], p, q) % q
            assert pow(value, (q - 1) // p, q) == pow(values[0], (q - 1) // p, q)
            count += 1
    return count


if __name__ == "__main__":
    print("Character readings at marked primes:", check_character_rows())
    check_four_detectors()
    print("Four independent global detectors for each of 7 test primes")
    print("Prime valuation and layer comparisons:", check_norm_layers())
    print("Exhaustive zero-total local rows at p=5:", check_orbit_obstruction())
    print("Norm obstruction at 193 modulo 5:", check_arithmetic_example())
    check_local_fermat_example()
    print("Local Fermat point at 238207 verified for marked multiplicities 1, 2 and 3")
    print("Cyclotomic uniformizer phase checks at effective-prime models:", check_cyclotomic_uniformizer())

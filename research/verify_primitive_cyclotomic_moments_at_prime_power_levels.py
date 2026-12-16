"""Exact residue computations for unit-index moments in cyclotomic towers."""

from math import gcd
from fractions import Fraction

from sympy import isprime, n_order, primerange, primitive_root, resultant, symbols


def cyclotomic_value(z, s, h, q):
    if s == 1:
        return (1 - z) % q
    base = pow(z, s ** (h - 1), q)
    if base == 1:
        return s % q
    return (pow(base, s, q) - 1) * pow(base - 1, -1, q) % q


def moment(p, d, s, h, q, zeta, t, units=True):
    value = 1
    for j in range(1, p**d):
        if units and j % p == 0:
            continue
        factor = cyclotomic_value(t * pow(zeta, j, q) % q, s, h, q)
        value = value * pow(factor, j, q) % q
    assert value != 0
    return value


def residue_log(x, q, zeta, order):
    residue = pow(x, (q - 1) // order, q)
    return {pow(zeta, i, q): i for i in range(order)}[residue]


def check_corrections():
    cases = 0
    for p, d in ((5, 1), (5, 2), (5, 3), (7, 2)):
        m = p**d
        primes = [q for q in primerange(m + 1, 20000) if (q - 1) % m == 0][:3]
        for q in primes:
            zeta = pow(int(primitive_root(q)), (q - 1) // m, q)
            for a in range(1, d + 1):
                order = p**a
                zeta_a = pow(zeta, m // order, q)
                for b in (1, 2, m - 1):
                    t = pow(zeta, b, q)
                    for s in (2, 3):
                        for h in (1, 2, 3, 5):
                            upper = moment(p, d, s, h, q, zeta, t)
                            lower = moment(p, a, s, h, q, zeta_a, pow(t, m // order, q))
                            read = residue_log(upper, q, zeta_a, order)
                            assert read == residue_log(lower, q, zeta_a, order)
                            all_lower = moment(p, d - 1, s, h, q, pow(zeta, p, q), t, units=False)
                            correction = -b * residue_log(s, q, zeta_a, order)
                            correction -= p * residue_log(all_lower, q, zeta_a, order)
                            assert (read - correction) % order == 0
                            multiplier = s ** (h - 1)
                            shifted = moment(p, d, s, 1, q, zeta, pow(t, multiplier, q))
                            assert (multiplier * read - residue_log(shifted, q, zeta_a, order)) % order == 0
                            step = int(n_order(s, p))
                            bottom = pow(zeta, (m // p) * b * multiplier, q)
                            slope = residue_log(s * pow(cyclotomic_value(bottom, s, 1, q), -1, q), q, zeta_a, order)
                            next_value = moment(p, d, s, h + step, q, zeta, t)
                            predicted = (read + b * slope) * pow(s, -step, order) - b * slope
                            assert (predicted - residue_log(next_value, q, zeta_a, order)) % order == 0
                            cases += 1
    return cases


def check_reverse():
    cases = 0
    for p, d in ((5, 1), (5, 2), (7, 1), (7, 2)):
        m = p**d
        for q in [q for q in primerange(2, 20000) if (q - 1) % (3 * m) == 0][:5]:
            g = int(primitive_root(q))
            zeta = pow(g, (q - 1) // m, q)
            zeta_1 = pow(zeta, m // p, q)
            mu = pow(g, (q - 1) // 3, q)
            for b in (1, 2, p - 1):
                for sign in (1, 2):
                    t = (pow(mu, sign, q) * pow(zeta, b, q)) % q
                    assert n_order(t, q) == 3 * m
                    bare = moment(p, d, 1, 1, q, zeta, t)
                    doubled = moment(p, d, 2, 1, q, zeta, t)
                    left = 6 * residue_log(bare, q, zeta_1, p) + 4 * residue_log(doubled, q, zeta_1, p)
                    right = -3 * b * residue_log(3, q, zeta_1, p)
                    assert (left - right) % p == 0
                    cases += 1
    return cases


def check_galois_weights():
    cases = 0
    for p, d in ((5, 2), (5, 3), (7, 2)):
        m = p**d
        units = [i for i in range(1, m) if gcd(i, m) == 1]
        delta = {i for i in units if pow(i, p - 1, m) == 1}
        gamma = [i for i in units if i % p == 1]
        # The sparse marked divisor and its weighted Gamma sum.
        marked = {i: (pow(i, -2, m) * pow(p - 1, -1, m)) % m if i in delta else 0 for i in units}
        for i in units:
            traced = sum(tau**2 * marked[(tau * i) % m] for tau in gamma)
            assert (traced - pow(i, -2, m) * pow(p - 1, -1, m)) % m == 0
            cases += 1
    return cases


def example():
    p, q, zeta, t = 5, 2351, 1193, 894
    assert isprime(q) and n_order(zeta, q) == 25 and pow(zeta, 2, q) == t
    assert residue_log(2, q, zeta, 25) == 0
    reads = []
    for h in (1, 21, 41):
        value = moment(p, 2, 2, h, q, zeta, t)
        lower = moment(p, 1, 2, h, q, pow(zeta, p, q), t, units=False)
        reads.append((h, residue_log(value, q, zeta, 25), residue_log(lower, q, zeta, 25)))
    assert all(value == 5 and (value + 5 * lower) % 25 == 0 for _, value, lower in reads)
    target = 6701
    assert isprime(target) and n_order(t, target) == 50
    assert pow(t, 50, target**2) != 1
    blind = []
    for h0 in range(1, 5):
        s0 = (-residue_log(1 + pow(zeta, 10 * 2 ** (h0 - 1), q), q, zeta, 25)) % 25
        assert s0 == (9, 6, 24, 11)[h0 - 1]
        readings = []
        for h in range(h0, 21, 4):
            score = residue_log(moment(p, 2, 2, h, q, zeta, t), q, zeta, 25)
            readings.append(score)
            if score == 0:
                blind.append(h)
            assert score == ((readings[0] + 2 * s0) * pow(16, -(h - h0) // 4, 25) - 2 * s0) % 25
        assert sorted(readings) == [0, 5, 10, 15, 20]
    assert sorted(blind) == [7, 10, 17, 20]
    return reads


def conductor_character(coefficients, zeta, q):
    value = 1
    for a in range(1, 5):
        z = pow(zeta, a, q)
        f = sum(coefficient * pow(z, j, q) for j, coefficient in enumerate(coefficients))
        half_root = pow(z, 3, q)
        unit = pow(half_root + pow(half_root, -1, q), 4, q)
        exponent = pow(4 * a * a, -1, 5)
        value = value * pow(f * pow(unit, 3, q), exponent, q) % q
    return residue_log(value, q, zeta, 5)


def ordinary_class_example():
    original = 2
    sources = (601, 1801)
    conductors = ((-5, 1, 0, -2), (-6, 1, 1, -3))
    variable = symbols("X")
    rows = []
    for q, coeff in zip(sources, conductors):
        assert isprime(q) and n_order(original, q) == 25
        polynomial = sum(c * variable**j for j, c in enumerate(coeff))
        assert resultant(sum(variable**j for j in range(5)), polynomial, variable) == q
        assert polynomial.subs(variable, 32) % q == 0
        zero = sum(coeff)
        first = sum(j * c for j, c in enumerate(coeff))
        second = sum(j * j * c for j, c in enumerate(coeff))
        leading = (second * pow(zero, -1, 5) - (first * pow(zero, -1, 5)) ** 2) * pow(2, -1, 5)
        assert (leading + 3 * 4 * pow(8, -1, 5)) % 5 == 0
        rows.append([residue_log(s, q, 32 % q, 5) for s in (2, 3)])
    assert rows == [[4, 3], [2, 1]]
    T = original**25
    H = Fraction((1 - T) * (T * T + 3 * T + 5), 6)
    assert H == Fraction(-12592978038252347501225, 2)
    for q in sources:
        assert H.numerator % q == 0 and H.numerator % q**2 != 0
    for order, factors in ((25, sources), (50, (251, 4051)), (75, (100801, 10567201))):
        assert all(isprime(q) and n_order(original, q) == order for q in factors)
        assert all(pow(original, order, q**2) != 1 for q in factors)
    assert (original**25 - 1) // (original**5 - 1) == 601 * 1801
    assert (original**25 + 1) // (original**5 + 1) == 251 * 4051
    assert (original**50 + original**25 + 1) // (original**10 + original**5 + 1) == 100801 * 10567201
    columns = {}
    for s, primes in ((2, (251, 4051)), (3, (100801, 10567201))):
        for q in primes:
            assert (H.numerator - H.denominator) % q == 0
            zeta = pow(original, 5 * s, q)
            columns[q] = [conductor_character(coeff, zeta, q) for coeff in conductors]
    assert columns == {251: [3, 0], 4051: [4, 1], 100801: [3, 0], 10567201: [3, 2]}
    return columns


if __name__ == "__main__":
    print("Precision reduction, correction, conductor powers:", check_corrections())
    print("Reverse threefold-layer congruences:", check_reverse())
    print("Weighted Galois divisor coordinates:", check_galois_weights())
    print("Example (h, full reading, lower correction reading):", example())
    print("Class-group example, marked Frobenius modulo five:", ordinary_class_example())

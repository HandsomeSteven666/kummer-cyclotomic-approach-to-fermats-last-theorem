"""Exact arithmetic checks for the common-support and finite-field bounds."""

from math import isqrt

from flint import fmpz_poly
from sympy import isprime, n_order, primerange, primitive_root


def valuation(n, q):
    assert n
    result = 0
    while n % q == 0:
        n //= q
        result += 1
    return result


def polynomial_value(t, p, modulus):
    return (pow(1 + t, p, modulus) - 1 - pow(t, p, modulus)) % modulus


def test_ordinary_contact():
    totals = [0, 0, 0]
    for p, q in [(11, 31), (19, 73), (59, 233), (2549, 1093), (6553, 1093), (10531, 3511)]:
        if pow(2, p - 1, q) != 1:
            continue
        assert (p * (p - 1)) % q
        d = valuation(2 ** (p - 1) - 1, q)
        modulus = q ** (d + 3)
        for e in (1, 2, 3):
            for u in range(1, q):
                v = polynomial_value(1 + u * q**e, p, modulus)
                if d != 2 * e:
                    assert valuation(v, q) == min(2 * e, d)
                    totals[0] += 1
                else:
                    excess = v % q ** (d + 1) == 0
                    rhs = 8 * ((2 ** (p - 1) - 1) // q**d) * pow(p * (p - 1), -1, q)
                    assert excess == ((u * u - rhs) % q == 0)
                    totals[1 + excess] += 1
    return totals


def test_outer_contact():
    # First row lies within the intended p >= 59 range.
    examples = [(67, 97687, 81800), (79, 20857, 9324), (103, 23279, 18009),
                (17, 101287, 75135), (19, 1103, 628)]
    total = 0
    for p, q, z in examples:
        assert isprime(p) and isprime(q) and int(n_order(z, q)) == p
        assert (pow(1 + z, p, q) - 2) % q == 0
        modulus = q**5
        tilde = z
        for _ in range(3):
            tilde = (tilde - (pow(tilde, p, modulus) - 1)
                     * pow(p * pow(tilde, p - 1, modulus), -1, modulus)) % modulus
        assert pow(tilde, p, modulus) == 1
        constant = polynomial_value(tilde, p, modulus)
        d = valuation(constant, q)
        derivative = p * (tilde - 1) * pow(tilde * (1 + tilde), -1, q) % q
        exceptional = -constant // q**d * pow(derivative, -1, q) % q
        for e in (1, 2, 3):
            for u in {1, 2, q - 1, exceptional}:
                value = polynomial_value(tilde + q**e * u, p, modulus)
                if e != d:
                    assert valuation(value, q) == min(d, e)
                else:
                    assert (value % q ** (d + 1) == 0) == (u == exceptional)
                total += 1
        assert (q - 1) % p**2  # Raw Fermat and resultant test pass without the linear roots.
    return total


def real_layer_norm(p, j, d):
    h = p ** (j - 2)
    cyclotomic = fmpz_poly(([1] + [0] * (h - 1)) * p)
    unit = fmpz_poly([1] * (1 + h * d))
    resultant = abs(int(cyclotomic.resultant(unit**p % cyclotomic - 2)))
    norm = isqrt(resultant)
    assert norm * norm == resultant
    return norm


def test_layer_contact(p, j, q, z, tau, g, alpha):
    modulus = q**5

    def lift_root(residue, exponent, target):
        lifted = residue
        for _ in range(3):
            error = pow(lifted, exponent, modulus) - target
            derivative = exponent * pow(lifted, exponent - 1, modulus)
            lifted = (lifted - error * pow(derivative, -1, modulus)) % modulus
        return lifted

    z0 = lift_root(z, p, 1)
    t0 = lift_root(tau, p ** (j - 1), 1)

    def h(t):
        return (pow(1 - t0 * t, p, modulus) -
                pow(1 - t0, p, modulus) * (1 + pow(t, p, modulus))) % modulus

    d0 = valuation(h(z0), q)
    coefficient = (-p * pow(1 - tau, p, q) * (1 + tau * z) *
                   pow(z * (1 - tau) * alpha, -1, q)) % q
    cancellation = -(h(z0) // q**d0) * pow(coefficient, -1, q) % q
    for e in (1, 2, 3):
        for u in {1, 2, cancellation}:
            t = (z0 + u * q**e) % modulus
            local_alpha = lift_root(alpha, p, (1 + pow(t, p, modulus)) % modulus)
            ratio = (1 - local_alpha) * pow(t - local_alpha, -1, modulus) % modulus
            local_g = lift_root(g, p, ratio)
            f_value = (pow(local_g, p**j, modulus) - 1) % modulus
            expected = valuation(h(t), q)
            assert valuation(f_value, q) == expected
            if e != d0:
                assert expected == min(e, d0)
            else:
                assert (expected > e) == (u == cancellation)


def test_lifted_roots():
    # At each listed prime, the two roots x,y exist, while z is the extra test.
    for p, j, q, expected_d in ((7, 3, 41161, 5), (37, 2, 854257, 29), (59, 2, 1956323, 51)):
        assert isprime(q) and real_layer_norm(p, j, expected_d) % q == 0
        primitive = pow(int(primitive_root(q)), (q - 1) // p**j, q)
        valid = []
        for s in range(1, p ** (j - 1)):
            if s % p == 0:
                continue
            g = pow(primitive, s, q)
            tau = pow(g, p, q)
            for d in range(1, p - 1 if j == 2 else p):
                z = pow(tau, p ** (j - 2) * d, q)
                alpha = (1 - tau * z) * pow(1 - tau, -1, q) % q
                if pow(alpha, p, q) != 2:
                    continue
                a = pow(z - alpha, -1, q)
                assert (1 - alpha) * pow(z - alpha, -1, q) % q == tau
                k = pow(d, -1, p)
                assert pow(g, (q - 1) // p, q) == pow(z, k * ((q - 1) // p**j), q)
                test_layer_contact(p, j, q, z, tau, g, alpha)
                valid.append(pow(a * (1 + z) % q, (q - 1) // p, q))
        assert valid and 1 not in valid
        print(f"p={p}, j={j}, q={q}: {len(valid)} marked roots; z fails at each")


def test_sumset_bound():
    # Check all admissible two-coset configurations in small prime fields, independently
    # of Fermat points, including all their pairwise sums or differences.
    ordinary = exceptional = 0
    for p in (3, 5):
        for q in primerange(5, 2500):
            if (q - 1) % (p * p):
                continue
            m = (q - 1) // p
            h = pow(int(primitive_root(q)), m, q)
            roots = {pow(h, i, q) for i in range(p)}
            powers = {pow(i, p, q) for i in range(1, q)}
            if not all((1 - t) % q in powers | {0} for t in roots):
                continue
            if 2 not in powers:
                continue
            remaining = powers - roots
            while remaining:
                g = min(remaining)
                coset = {g * t % q for t in roots}
                remaining -= coset
                if any((1 - t) % q not in powers for t in coset):
                    continue
                a = roots | coset | {0}
                assert len(a) == 2 * p + 1 and all((s - t) % q in powers | {0} for s in a for t in a)
                assert m >= len(a) * (len(a) - 1)
                if pow(g, p, q) == q - 1:
                    exceptional += 1
                else:
                    ordinary += 1
                    b = roots | {(-t) % q for t in coset} | {0}
                    assert all((s + t) % q in powers | {0} for s in b for t in b)
                    assert m >= len(b) ** 2 - 1
    return ordinary, exceptional


if __name__ == "__main__":
    print("Ordinary contacts (distinct order, equality, strict cancellation):", test_ordinary_contact())
    print("Outer contact tests:", test_outer_contact())
    test_lifted_roots()
    print("Finite-field two-coset tests (generic, exceptional):", test_sumset_bound())

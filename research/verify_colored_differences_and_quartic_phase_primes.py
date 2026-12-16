"""Verify the finite-field identities in the bounds for nonzero phase primes."""

from collections import Counter
from math import gcd, isqrt


def is_prime(number):
    return number >= 2 and all(number % d for d in range(2, isqrt(number) + 1))


def root_of_order(order, q):
    for candidate in range(2, q):
        root = pow(candidate, (q - 1) // order, q)
        if root != 1:
            return root  # The orders used here are prime.
    raise ArithmeticError("missing primitive root")


def verify_example(p, q):
    assert is_prime(p) and is_prime(q) and (q - 1) % (3 * p * p) == 0
    xi, rho = (root_of_order(order, q) for order in (p, 3))
    powers = [pow(xi, i, q) for i in range(p)]
    logs = {z: i for i, z in enumerate(powers)}

    def char(value):
        return logs[pow(value % q, (q - 1) // p, q)]

    shifted = [(1 + rho * x) % q for x in powers]
    assert all(char(y) == 0 for y in shifted)
    minus = [None] + [char(1 - powers[i]) for i in range(1, p)]
    ratios = Counter()
    for u, y in enumerate(shifted):
        for v, z in enumerate(shifted):
            ratio = y * pow(z, -1, q) % q
            ratios[ratio] += 1
            assert char(ratio) == 0
            if u != v:
                assert char(1 - ratio) == minus[(u - v) % p]
    chars = {char(1 - ratio) for ratio in ratios if ratio != 1}
    assert chars == set(minus[1:])
    energy = sum(count * count for count in ratios.values())
    assert len(ratios) * energy >= p**4
    other = [(1 + rho * rho * x) % q for x in powers]
    rho_minus = [char(1 - rho * x) for x in powers]
    assert all(char(z) == 0 for z in other)
    cross_ratios = Counter()
    for u, y in enumerate(shifted):
        assert rho_minus[u] == rho_minus[(-2 * u) % p]
        if u:
            assert (rho_minus[u] + rho_minus[-u]) % p == (minus[3 * u % p] - minus[u]) % p
        for v, z in enumerate(other):
            ratio = y * pow(z, -1, q) % q
            assert ratio != 1 and char(ratio) == 0
            assert char(1 - ratio) == rho_minus[(v - u) % p]
            cross_ratios[ratio] += 1
    cross_energy = sum(count * count for count in cross_ratios.values())
    assert len(cross_ratios) * cross_energy >= p**4
    # For each (c,d) in the two cosets, verify exactly the summand in (15).
    for x in powers:
        for w in powers:
            c, d = -x * pow(rho, -1, q), -w * pow(rho, -1, q)
            products = Counter((i - c) * (j - d) % q for i in powers for j in powers)
            assert sum(count**2 for count in products.values()) == energy
            d_cross = -w * pow(rho * rho, -1, q)
            products = Counter((i - c) * (j - d_cross) % q for i in powers for j in powers)
            assert sum(count**2 for count in products.values()) == cross_energy
    return sorted(chars), len(ratios), energy, sorted(set(rho_minus)), len(cross_ratios), cross_energy


if __name__ == "__main__":
    for q in (289951, 3345451, 4760251):
        chars, size, energy, cross_chars, cross_size, cross_energy = verify_example(5, q)
        print(f"p=5 q={q} colors={chars} ratios={size} energy={energy} "
              f"cross_colors={cross_chars} cross_ratios={cross_size} cross_energy={cross_energy}")
    for p, t in ((13, 8), (31, 20), (73, 8), (109, 20), (331, 110)):
        assert t % 6 == 2 and p % 3 == 1
        values = {pow(u, t, p) for u in range(1, p)}
        assert len(values) == (p - 1) // gcd(t, p - 1)
        print(f"p={p} t={t} colors={len(values)} two_or_three_in_kernel="
              f"{pow(2, t, p) == 1 or pow(3, t, p) == 1}")

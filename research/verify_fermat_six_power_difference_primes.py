"""Finite residue certificates in sections 6 and 7 of the six-power manuscript."""

from math import isqrt, prod


def main():
    p, q = 37, 580283507
    assert all(q % d for d in range(2, isqrt(q) + 1))
    assert q == 423874 * p**2 + 1
    m = (q - 1) // p
    assert pow(2, m, q) == pow(p, m, q) == 1
    z, v = 423224938, 21721669
    assert z != 1 and pow(z, p, q) == 1 and pow(v, p, q) == 2
    roots = [v * pow(z, j, q) % q for j in range(p)]
    assert len(set(roots)) == p
    first = [u for u in roots if pow(1 - u, m, q) == 1]
    inv3 = pow(3, -1, q)
    second = [u for u in first if pow((1 + u) * inv3, m, q) == 1]
    last = [pow((u*u - u + 1) * inv3, m, q) for u in second]
    assert first == second == [391865214] and last == [510986682]
    print(f"{len(roots)} roots; first and second tests leave {second}; last residues {last}")

    q = 1642801
    assert all(q % d for d in range(2, isqrt(q) + 1))
    assert q == 1200 * p**2 + 1
    m = (q - 1) // p
    assert pow(2, m, q) == pow(p, m, q) == 1
    z, v = 1344277, 57605
    assert z != 1 and pow(z, p, q) == 1 and pow(v, p, q) == 2
    roots_of_unity = [pow(z, j, q) for j in range(1, p)]
    assert all(pow(r*r - r + 1, m, q) != 1 for r in roots_of_unity)
    roots = [v * pow(z, j, q) % q for j in range(p)]
    first = [u for u in roots if pow(1 - u, m, q) == 1]
    second_residues = [pow((1 + u) * pow(3, -1, q), m, q) for u in first]
    assert first == [874130, 1441839, 204889]
    assert second_residues == [1228159, 601403, 933024]
    print(f"{q}: all {p-1} primitive roots fail the cofactor test; no difference root survives")

    factors = (3, 11, 43, 281, 86171)
    assert prod(factors) == 2**(p-2) + 1
    assert all(all(q % d for d in range(2, isqrt(q) + 1)) for q in factors)
    assert [q % p for q in factors] == [3, 11, 6, 22, 35]
    assert 1093 - 1 == 2**2 * 3 * 7 * 13
    assert 3511 - 1 == 2 * 3**3 * 5 * 13


if __name__ == "__main__":
    main()

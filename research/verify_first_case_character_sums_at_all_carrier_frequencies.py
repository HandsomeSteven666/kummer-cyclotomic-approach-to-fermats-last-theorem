"""Direct integer bins and a composite distribution row on a six-point orbit."""

from itertools import combinations
from math import gcd, isqrt, prod


def is_prime(n):
    return n > 1 and all(n % k for k in range(2, isqrt(n) + 1))


def orbit(t, p):
    u = (1 - t) % p
    return {t, u, pow(t, -1, p), pow(u, -1, p),
            -t * pow(u, -1, p) % p, -u * pow(t, -1, p) % p}


def verify():
    p, d, t, m = 2012033, 88, 1715566, 7
    qs = (109, 23, 43)
    k = prod(qs)
    n = m * k
    assert all(is_prime(v) for v in (p, m, *qs))
    assert p > 2 * n and gcd(n, d) == 1 and (p - 1) % d == 0
    assert pow(t, d, p) == 1 and all(pow(t, d // q, p) != 1 for q in (2, 11))
    points = orbit(t, p)
    assert sorted(points) == [296468, 459017, 857460, 1154574, 1553017, 1715566]
    assert all(pow(z, d, p) == 1 for z in points)
    root = pow(t, -pow(n, -1, d), p)
    assert root == 1715565 and pow(root, n, p) * t % p == 1
    residues = {i * i % m for i in range(1, m)}
    assert all(q % m in residues for q in qs)
    assert {q % d for q in qs} == {21, 23, 43}
    for a, b in combinations(qs, 2):
        c = next(q for q in qs if q != a and q != b)
        assert a * b % d == c % d
    assert all(q * q % d == 1 for q in qs)

    bins = [0] * d
    counts = [[0] * m for _ in range(d)]
    for j in range(1, n):
        if gcd(j, n) == 1:
            counts[j % d][j % m] += 1
            bins[j % d] += 1 if j % m in residues else -1
    assert bins == [0] * d
    least_joint_count = min(count for row in counts for count in row[1:])
    assert least_joint_count > 0

    # Distinguish every possible ratio from those retaining the conductor m.
    active = []
    factors = (m, *qs)
    for length in range(1, len(factors) + 1):
        for subset in combinations(factors, length):
            ratio = prod(subset)
            orbit_root = pow(t, pow(ratio, -1, d), p)
            assert {z for z in points if pow(z, ratio, p) == t} == ({orbit_root} & points)
            if orbit_root in points and (n // ratio) % m == 0:
                active.append(ratio)
    assert active == [k] and k == 107801

    # Accumulate rho^i W_{1+mi} from the definitions before simplifying.
    reading = 0
    x_power, rho_power = root, 1
    x_step = pow(root, m, p)
    for i in range(k):
        j = 1 + m * i
        if gcd(j, n) == 1:
            reading = (reading + rho_power * x_power) % p
        x_power = x_power * x_step % p
        rho_power = rho_power * t % p
    assert reading == root * prod(q - 1 for q in qs) % p == 1810609
    quotient = (pow(2, p - 1, p * p) - 1) // p
    assert quotient == 1055008
    print(f"p={p}, n={n}, {d} zero integer bins, minimum joint count={least_joint_count}")
    print(f"unique nonzero distribution ratio={k}, residue={reading}, q_p(2)={quotient}")


if __name__ == "__main__":
    verify()

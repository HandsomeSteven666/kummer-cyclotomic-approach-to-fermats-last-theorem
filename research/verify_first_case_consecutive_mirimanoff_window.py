"""Integer certificates for complete six-point Mirimanoff orbits."""

from itertools import combinations
from math import comb, gcd, prod

from flint import fmpz_poly as Poly
from sympy import primerange


UPPER_WEIGHT = 256
X = Poly([0, 1])
ZERO = Poly([])
ONE = Poly([1])


def reciprocal_remainders(limit):
    # T^j + T^(-j), with z=T+T^(-1), reduced by (z-1)^3-H(z-2).
    rows = [(2 * ONE, ZERO, ZERO), (ZERO, ONE, ZERO)]
    for j in range(2, limit + 1):
        a, b, c = rows[j - 1]
        u, v, w = rows[j - 2]
        rows.append(((1 - 2 * X) * c - u, a + (X - 3) * c - v, b + 3 * c - w))
    return rows


def divide_reciprocal(eulerian):
    if (len(eulerian) - 1) % 2 == 0:
        return eulerian
    q = [eulerian[0]]
    for coefficient in eulerian[1:-1]:
        q.append(coefficient - q[-1])
    assert q[-1] == eulerian[-1]
    return q


def obstruction(reduced):
    constants = [abs(int(r[0])) for r in reduced if r.degree() == 0]
    for a, b in combinations(reduced, 2):
        if a and b and max(a.degree(), b.degree()) > 0:
            constants.append(abs(int(a.resultant(b))))
    return gcd(*constants)


def direct_comparisons(weight, eulerian, reduced):
    # An independent Eulerian formula, followed by direct evaluation modulo p.
    n = weight - 1
    assert eulerian[0] == eulerian[-1] == 1
    for j in {0, len(eulerian) // 2, len(eulerian) - 1}:
        assert eulerian[j] == sum((-1)**i * comb(n + 1, i) * (j + 1 - i)**n
                                   for i in range(j + 1))
    for p, t in ((263, 8), (509, 17), (1009, 21)):
        z = (t + pow(t, -1, p)) % p
        h = (z - 1)**3 * pow(z - 2, -1, p) % p
        value = sum(int(r(h)) * z**i for i, r in enumerate(reduced)) % p
        quotient = divide_reciprocal(eulerian)
        value *= pow(t, len(quotient) // 2, p)
        if len(eulerian) % 2 == 0:
            value *= t + 1
        direct = sum(c * pow(t, i, p) for i, c in enumerate(eulerian))
        assert (value - direct) % p == 0


def check_exceptions(weight, p):
    def phi(t):
        return sum(pow(j, weight - 1, p) * pow(t, j, p) for j in range(1, p)) % p

    zeros = {t for t in range(2, p) if phi(t) == 0}
    orbits = set()
    for t in zeros:
        cyclic = [t, (1 - pow(t, -1, p)) % p, pow(1 - t, -1, p)]
        orbit = frozenset(cyclic + [pow(u, -1, p) for u in cyclic])
        if len(orbit) == 6 and orbit <= zeros:
            orbits.add(tuple(sorted(orbit)))
    return sorted(orbits)


def check_third_moment():
    for p in (7, 11, 17, 37, 101):
        def d3(t):
            return sum(pow(t, j, p) * pow(j, -3, p) for j in range(1, p)) % p

        for t in range(2, p):
            orbit = [t, (1 - pow(t, -1, p)) % p, pow(1 - t, -1, p)]
            trilogs = [d3(u) for u in orbit]
            for i, u in enumerate(orbit):
                x = u * (1 - u) % p
                lhs = sum(comb(2 * j, j) * pow(x, j, p) * pow(j, -3, p)
                          for j in range(1, (p - 1) // 2 + 1))
                rhs = 4 * trilogs[i] + 2 * u * trilogs[(i + 1) % 3] - 4 * (1 - u) * trilogs[i - 1]
                assert (lhs - rhs) % p == 0


def main():
    eulerian = [1]
    rows = reciprocal_remainders(UPPER_WEIGHT // 2)
    exceptions = {}
    for weight in range(2, UPPER_WEIGHT + 1):
        n = weight - 1
        q = divide_reciprocal(eulerian)
        assert q == q[::-1]
        d = len(q) // 2
        reduced = [Poly([q[d]]) if i == 0 else ZERO for i in range(3)]
        for j in range(1, d + 1):
            for i in range(3):
                reduced[i] += q[d + j] * rows[j][i]
        direct_comparisons(weight, eulerian, reduced)
        certificate = obstruction(reduced) if d >= 3 else 1
        assert certificate != 0
        small_primes = prod(primerange(2, weight + 3))
        while (divisor := gcd(certificate, small_primes)) != 1:
            certificate //= divisor
        if certificate != 1:
            exceptions[weight] = certificate
        eulerian = [(j + 1) * (eulerian[j] if j < len(eulerian) else 0) +
                    (n - j + 1) * (eulerian[j - 1] if j else 0)
                    for j in range(len(eulerian) + 1)]
    assert exceptions == {10: 139, 12: 59}
    print("External certificate factors by weight", exceptions, flush=True)
    expected = {(10, 139): [(63, 64, 65, 75, 76, 77)], (12, 59): [(25, 26, 27, 33, 34, 35)]}
    for (weight, prime), orbit in expected.items():
        assert check_exceptions(weight, prime) == orbit
        print("Exceptional six-point orbits", weight, prime, orbit)
    check_third_moment()


if __name__ == "__main__":
    main()

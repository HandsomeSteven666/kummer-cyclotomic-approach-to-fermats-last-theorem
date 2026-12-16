"""Verify the finite-field identities in the radical norm reciprocity argument."""

from itertools import combinations, product


def check_first_moments(p):
    for constant, slope in product(range(p), repeat=2):
        assert sum(j * (constant + j * slope) for j in range(p)) % p == 0
    return p * p


def determinant3(a, b, c):
    return (a[0] * (b[1] * c[2] - b[2] * c[1])
            - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


def check_rank_four(p):
    # Normalize the known nonzero coefficient A to 1.
    basis = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    total = 0
    for ratio in range(p):
        def projected(a):
            return ((a[0] + ratio * a[1]) % p, a[2], a[3])

        pairs = [(projected(a), projected(b)) for a, b in combinations(basis, 2)]
        radical = set()
        for x in product(range(p), repeat=4):
            image = projected(x)
            if all(determinant3(image, a, b) % p == 0 for a, b in pairs):
                radical.add(x)
            total += 1
        assert radical == {((-ratio * t) % p, t, 0, 0) for t in range(p)}
        for u, d in product((0, 1), range(1, p)):
            q = (pow(d, -1, p), -u * pow(d, -1, p), 0, 0)
            q_is_norm = determinant3(projected(q), projected(basis[2]),
                                     projected(basis[3])) % p == 0
            assert q_is_norm == (u == 1 and ratio == 1)
    return total


def check_tame_affine_orbits(p):
    # At q the first direction is inertia. On the quotient by it, every
    # affine Frobenius with a primitive multiplier has exactly one fixed point.
    primitive = [a for a in range(2, p)
                 if len({pow(a, n, p) for n in range(p - 1)}) == p - 1]
    total = 0
    for multiplier, shift in product(primitive, range(p)):
        pending = set(range(p))
        sizes = []
        while pending:
            y = min(pending)
            length = 0
            while y in pending:
                pending.remove(y)
                y = (multiplier * y + shift) % p
                length += 1
            sizes.append(length)
        assert sorted(sizes) == [1, p - 1]
        total += 1
    return total


if __name__ == "__main__":
    primes = (5, 7, 11, 17, 31, 59)
    print("Affine local Artin rows:", sum(check_first_moments(p) for p in primes))
    print("Four-dimensional target vectors:", sum(check_rank_four(p) for p in (5, 7, 11)))
    print("Tame Frobenius orbit structures:", sum(check_tame_affine_orbits(p) for p in primes))

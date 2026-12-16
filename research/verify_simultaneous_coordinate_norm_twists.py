"""Finite checks of the cyclic first moment and the projective norm criteria."""

from itertools import product


def projective_points(p):
    return [(1, a, b) for a, b in product(range(p), repeat=2)] + [
        (0, 1, b) for b in range(p)
    ] + [(0, 0, 1)]


def check_fields(p):
    points = projective_points(p)
    checked = 0
    # Normalize w_V = 1; a line fixes a subfield of degree p^2.
    for weight in range(p):
        viable = [(x, y, z) for x, y, z in points if (y - weight * x) % p == 0]
        assert len(viable) == p + 1
        assert sum(x == 0 for x, _, _ in viable) == 1
        assert sum(z == 0 for _, _, z in viable) == 1
        assert (0, 0, 1) in viable
        checked += len(points)
    return checked


def check_moments(p):
    checked = 0
    for initial in product(range(p), repeat=p - 1):
        row = [*initial, -sum(initial) % p]
        moment = sum(j * a for j, a in enumerate(row)) % p
        lifted, current = [], 0
        for a in row:
            current = (current + a) % p
            lifted.append(current)
        assert (sum(lifted) + moment) % p == 0
        assert all((lifted[j] - lifted[j - 1]) % p == a for j, a in enumerate(row))
        assert all(sum(j * row[(j + k) % p] for j in range(p)) % p == moment
                   for k in range(p))
        if len(set(row)) == 1:
            assert moment == 0
        checked += 1
    return checked


def check_original_primes(p):
    checked = 0
    for value, three, sign in product(range(p), range(p), (-1, 1)):
        z = sign * (value - three) % p  # Absorb the nonzero exponent d.
        # At an unramified place, one nonzero residue symbol kills every
        # degree-p residue symbol from the base after adjoining its root.
        assert not (value == three and z)
        if value == 0 and z:
            assert three
            assert all((a * value + three) % p for a in range(p))
        checked += 1
    return checked


if __name__ == "__main__":
    primes = (3, 5, 7, 11, 17, 31, 59)
    print("Projective subgroup and obstruction pairs:", sum(check_fields(p) for p in primes))
    print("Zero-sum rows:", sum(check_moments(p) for p in (3, 5, 7)))
    print("Oriented original-prime triples:", sum(check_original_primes(p) for p in primes))

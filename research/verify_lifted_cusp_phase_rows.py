"""Check the three marked cusps and the second differences on six permutations."""

from itertools import permutations
from math import isqrt


PERMS = tuple(permutations(range(3)))
ROTATE = [PERMS.index((b, c, a)) for a, b, c in PERMS]


def sign(perm):
    inversions = sum(a > b for i, a in enumerate(perm) for b in perm[i + 1:])
    return (-1) ** inversions


def rank(rows, p):
    pivots = {}
    for raw in rows:
        row = [x % p for x in raw]
        for i in sorted(pivots):
            if row[i]:
                row = [(x - row[i] * y) % p for x, y in zip(row, pivots[i])]
        first = next((i for i, x in enumerate(row) if x), None)
        if first is not None:
            inverse = pow(row[first], -1, p)
            pivots[first] = [x * inverse % p for x in row]
    return len(pivots)


def character_projection(row, character, p):
    """Evaluate a row on (1+chi^-1 rho+chi^-2 rho^2) applied to each column."""
    h = pow(character, -1, p)
    return [(row[i] + h * row[ROTATE[i]] + h * h * row[ROTATE[ROTATE[i]]]) % p
            for i in range(len(PERMS))]


def rank_on_wild_kernel(finite_rows, wild, p):
    return rank(finite_rows + [wild], p) - rank([wild], p)


def check_parameter(p, v):
    u, w = 1, -1 - v
    weights = (u, v, w)
    labels = (v, -u, 0)
    finite_rows = [[] for _ in range(6)]
    wild = []
    second_rows = [[], [], []]
    moment_rows = []
    for degree in range(4):
        for power_a in range(degree + 1):
            moment_rows.append([
                sign(perm) * weights[perm.index(0)] ** power_a
                * weights[perm.index(1)] ** (degree - power_a) % p
                for perm in PERMS
            ])
    for perm in PERMS:
        orient = sign(perm)
        positions = [perm.index(i) for i in range(3)]
        wild.append(orient * w * w * pow(weights[positions[2]], -2, p) % p)
        for axis in range(3):
            pos = positions[axis]
            central = labels[pos] - labels[positions[2]]
            phase = -orient * pow(weights[pos], -1, p) % p
            finite_rows[2 * axis].append(central)
            finite_rows[2 * axis + 1].append(phase)
            # Next coordinate times zeta advances the cyclically oriented cusp label by one.
            shift = weights[positions[(axis + 1) % 3]]
            second_rows[axis].append(shift * phase % p)
    determinant = -(u - v) * (u - w) * (v - w) * pow(u * v * w, -1, p) % p
    assert all(sum(row) % p == determinant for row in second_rows)
    repeated = len({x % p for x in weights}) < 3
    cubic = (u * u + u * v + v * v) % p == 0
    finite_rank = rank_on_wild_kernel(finite_rows[:4], wild, p)
    assert finite_rank == (2 if repeated else 3 if cubic else 4)
    assert (determinant == 0) == repeated
    assert all(sum(row) % p == 0 for row in finite_rows + [wild])
    if not repeated:
        interpolation = []
        for i, t in enumerate(weights):
            r, s = (weights[j] for j in range(3) if j != i)
            interpolation.append(r * s * pow((t - r) * (t - s), -1, p) % p)
        missing = [sign(perm) * interpolation[perm.index(2)] for perm in PERMS]
        def read(row):
            return sum(a * b for a, b in zip(row, missing)) % p
        pair_sum = u * v + v * w + w * u
        assert [rank(moment_rows[:n], p) for n in (1, 3, 6, 10)] == [1, 3, 5, 6]
        assert all(sum(row) % p == 0 for row in moment_rows[:6])
        for axis in range(3):
            next_weights = [weights[perm.index((axis + 1) % 3)] for perm in PERMS]
            phase = finite_rows[2 * axis + 1]
            assert sum(n * m**2 for n, m in zip(phase, next_weights)) % p == 0
            assert sum(n * m**3 for n, m in zip(phase, next_weights)) % p == -pair_sum * determinant % p
        assert all(read(row) == 0 for row in finite_rows[:5])
        assert read(finite_rows[5]) == -2 * pair_sum * pow(u * v * w, -1, p) % p
        assert all(read(row) == 1 for row in second_rows)
        assert rank(finite_rows[:4], p) == 4
        assert rank(finite_rows, p) == (4 if cubic else 5)
        if not cubic:
            assert rank(finite_rows + [second_rows[0]], p) == 6
    if cubic:
        h = u * pow(v, -1, p) % p
        for chi, required in ((1, 0), (h, 1), (pow(h, -1, p), 2)):
            projected = [character_projection(row, chi, p) for row in finite_rows[:4]]
            wild_projection = character_projection(wild, chi, p)
            assert rank_on_wild_kernel(projected, wild_projection, p) == required
        # The full six-term trace lies in the trivial character and has nonzero second phase.
        assert determinant and all(ROTATE[ROTATE[ROTATE[i]]] == i for i in range(6))
    return "repeated" if repeated else "cubic" if cubic else "ordinary"


if __name__ == "__main__":
    for p in (37, 43, 47, 59, 61, 67, 79, 97, 101, 109):
        assert all(p % d for d in range(2, isqrt(p) + 1))
        counts = {"ordinary": 0, "cubic": 0, "repeated": 0}
        for v in range(1, p - 1):
            counts[check_parameter(p, v)] += 1
        print(f"p={p}: {counts}")

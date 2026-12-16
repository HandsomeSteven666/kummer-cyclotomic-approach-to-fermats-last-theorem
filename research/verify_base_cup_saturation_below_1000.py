"""Check the weight-three cup coordinate for every irregular pair, 37 <= p < 1000.

Actual nonvanishing of the normalizing coordinate comes from Sharifi, Cor. 5.9.
"""

from collections import Counter
from hashlib import sha256
from math import isqrt

from verify_restricted_cup_16843 import cup_relations, irregular_indices


def check_pair(p, r):
    matrix, pairs = cup_relations(p, r)
    kernel, nullity = matrix.nullspace()
    assert nullity == 1 and pairs[0][0] == 1
    inverse = pow(int(kernel[0, 0]), -1, p)
    coordinates = [0] * (p - 1)
    for position, (i, j) in enumerate(pairs):
        value = int(kernel[position, 0]) * inverse % p
        coordinates[i], coordinates[j] = value, -value % p
    assert coordinates[1] == 1 and coordinates[3] != 0

    # Recompute the full, unfolded relation. This does not use the paired matrix.
    indices = list(range(1, p - 1, 2))
    left = [p-i for i in indices]
    right = [p-((r-i) % (p-1)) for i in indices]
    two_left = [pow(2, n, p) for n in left]
    weights = [(1-pow(2, n, p)) * coordinates[i] % p
               for i, n in zip(indices, right)]
    for a in range(4, p, 2):
        relation = sum((1+pow(a, l, p)-z) * w * (1-pow(a-1, t, p))
                       for l, z, w, t in zip(left, two_left, weights, right))
        assert relation % p == 0
    return coordinates[3]


def main():
    counts = Counter()
    rows = []
    for p in range(37, 1000, 2):
        if any(p % d == 0 for d in range(3, isqrt(p) + 1, 2)):
            continue
        irregular = irregular_indices(p)
        counts[len(irregular)] += 1
        for r in irregular:
            rows.append((p, r, check_pair(p, r)))
    assert dict(counts) == {0: 93, 1: 50, 2: 11, 3: 3}
    assert len(rows) == 81
    serialized = "".join(f"{p},{r},{x}\n" for p, r, x in rows)
    print("primes by irregularity:", sorted(counts.items()))
    print("nonzero weight-three coordinates:", len(rows))
    print("first and last pairs:", rows[0], rows[-1])
    print("digest of all (p,r,x3) rows:", sha256(serialized.encode()).hexdigest())


if __name__ == "__main__":
    main()

"""Finite identities used by the simultaneous real-root and branch-selection proofs."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import comb, prod


def label(x, p):
    return min(x % p, -x % p)


def unordered(a, b, p):
    return tuple(sorted((label(a, p), label(b, p))))


def order_mod(a, p):
    x, f = a % p, 1
    while x != 1:
        x = x * a % p
        f += 1
    return f


def check_edges(p):
    g = (p - 1) // 2
    edges = set(combinations(range(1, g + 1), 2))
    images = set()
    half = pow(2, -1, p)
    for m, j in edges:
        edge = unordered(j - m, j + m, p)
        for b, c in ((-m, j), (j, m), (-j, -m)):
            assert unordered(c - b, c + b, p) == edge
        u, v = edge
        assert unordered((v - u) * half, (v + u) * half, p) == (m, j)
        images.add(edge)
    assert images == edges
    if p <= 19:
        for u, v in images:
            hits = [e for e in images if u in e and v in e]
            assert hits == [(u, v)]
        for s in range(1, g + 1):
            assert sum(m <= s for m, j in edges) == s * (2 * g - s - 1) // 2
    # An odd order rotation cannot swap the two endpoints of a fixed edge.
    if p <= 59:
        representatives = {order_mod(a, p): a for a in range(1, p)}
        for f, a in representatives.items():
            if f % 2 == 0:
                continue
            for m, j in edges:
                orbit = {unordered(m * pow(a, i, p), j * pow(a, i, p), p)
                         for i in range(f)}
                assert len(orbit) == f
            # Each eigenvalue on this permutation cycle has multiplicity one.
            roots = [v for v in range(1, p) if pow(v, f, p) == 1]
            vandermonde = prod(y - x for x, y in combinations(roots, 2)) % p
            assert len(roots) == f and vandermonde and a in roots


def check_difference_sets():
    for p in (7, 11, 13):
        for size in range(1, (p - 1) // 2 + 1):
            for phases in combinations(range(p), size):
                labels = {label(x - y, p) for x, y in combinations(phases, 2)}
                assert len(labels) >= size - 1


def check_bipartite_covers():
    # For each required label, color every phase table independently.
    for p in (7, 11):
        g = (p - 1) // 2
        t = g
        base = range(t)
        tables = [tuple(a * x % p for x in base) for a in range(1, g + 1)]
        # j-i runs through a nonzero class, so for each pair all g labels occur.
        for i, j in combinations(base, 2):
            assert {label(row[i] - row[j], p) for row in tables} == set(range(1, g + 1))
        incidences = [0] * t
        for required in range(1, g + 1):
            codes = [[] for i in base]
            for row in tables:
                missing = next(x for x in range(p) if x not in row)
                step = pow(required, -1, p)
                colors = [((x - missing) * step % p) % 2 for x in row]
                edges = [(i, j) for i, j in combinations(base, 2)
                         if label(row[i] - row[j], p) == required]
                used = {i for edge in edges for i in edge}
                assert all(colors[i] != colors[j] for i, j in edges)
                for i in base:
                    codes[i].append(colors[i] if i in used else None)
            for a, b in combinations(codes, 2):
                assert any(i is not None and j is not None and i != j for i, j in zip(a, b))
            degrees = [sum(v is not None for v in code) for code in codes]
            assert sum(Fraction(1, 2**d) for d in degrees) <= 1
            assert 2**sum(degrees) >= t**t
            incidences = [a + b for a, b in zip(incidences, degrees)]
        assert all(x <= len(tables) * (t - 1) for x in incidences)


def beta(t, h):
    d = min(t, h)
    a, b = divmod(t, d)
    collisions = (d - b) * comb(a, 2) + b * comb(a + 1, 2)
    return 1 - Fraction(collisions, comb(t, 2))


def check_phase_multiplicities():
    for t in range(2, 8):
        for h in range(1, 5):
            most_distinct_pairs = 0
            for phases in product(range(h), repeat=t):
                collisions = sum(comb(q, 2) for q in Counter(phases).values())
                assert len(set(phases)) >= t - collisions
                most_distinct_pairs = max(most_distinct_pairs, comb(t, 2) - collisions)
            assert Fraction(most_distinct_pairs, comb(t, 2)) == beta(t, h)


def shell_count(dimension, degree, signed):
    if degree == 0:
        return 1
    if not signed:
        return comb(dimension + degree - 1, degree)
    return sum(2**j * comb(dimension, j) * comb(degree - 1, j - 1)
               for j in range(1, min(degree, dimension) + 1))


def least_weight(g, dimension, multiplicity, signed=False):
    total, degree, remaining = 0, 0, g
    while remaining:
        used = min(remaining, multiplicity * shell_count(dimension, degree, signed))
        total += degree * used
        remaining -= used
        degree += 1
    return total


def check_lattice():
    for signed in (False, True):
        for dimension in (1, 2, 3):
            coords = range(-7 if signed else 0, 8)
            norms = sorted(sum(map(abs, x)) for x in product(coords, repeat=dimension))
            for t in (1, 2, 3):
                objects = sorted(norms[:7] * t)
                for g in range(2, 8):
                    assert sum(objects[:g]) == least_weight(g, dimension, t, signed)
    # Exhaust the actual cosets of Gamma[p] in two small non-elementary groups.
    for p, moduli, g in ((5, (25,), 4), (3, (9, 3), 4)):
        steps = [m // p for m in moduli]
        cosets = {}
        for point in product(*(range(m) for m in moduli)):
            coset = tuple(v % step for v, step in zip(point, steps))
            weight = sum(Fraction(min(v, m - v), step)
                         for v, m, step in zip(point, moduli, steps))
            cosets.setdefault(coset, []).append(weight)
        for t in (1, 2):
            optimum = min(sum(sorted(weights * t)[:g]) for weights in cosets.values())
            assert optimum == least_weight(g, len(moduli), t, signed=True)
    # Explicitly relocate repeated signed sums by an actual median.
    for points in combinations_with_replacement(range(-7, 8), 4):
        if len({x % 3 for x in points}) != 1:
            continue
        t = max(Counter(x % 9 for x in points).values())
        assert sum(map(abs, points)) >= 3 * least_weight(4, 1, t, signed=True)


def check_numerical_bounds():
    g, p = 210, 421
    s = comb(30, 2)
    k = (s - 1) // p
    theta = Fraction(s, p * (1 + k))
    assert (s, k, 30 - k - 1, theta, 1 - theta) == (
        435, 1, 28, Fraction(435, 842), Fraction(407, 842))

    def exponent(prime, required, f):
        degree = (prime - 1) // 2
        sf = f * ((required + f - 1) // f)
        edges = sf * (2 * degree - sf - 1) // 2
        assert edges % f == 0
        return edges, (prime - 4) * edges // f + (2 * (degree - 1) if f == 1 else 0)

    assert exponent(59, 1, 29)[1] == 770
    assert exponent(p, 28, 1) == (5474, 2283076)
    assert exponent(p, 28, 105)[1] == 65469
    threshold = least_weight(g, 7, 1)
    assert (threshold, least_weight(g, 7, 2)) == (675, 540)
    initial = threshold / beta(30, 2)
    dynamic, minimizer = min(
        (least_weight(g, 7, t) + threshold / beta(t, 2), t) for t in range(2, g + 1)
    )
    assert (initial, dynamic, minimizer) == (1305, 1215, 2)
    for b in (1050, 1214, 1215):
        passed = b * beta(30, 2) < threshold and all(
            (b - least_weight(g, 7, t)) * beta(t, 2) < threshold for t in range(2, g + 1)
        )
        assert passed == (b < 1215)
    assert least_weight(g, 1, 1, signed=True) == g * g // 4 == 11025
    print(f"p=421: {s} pairs, at most {k} collisions, at least 28 split labels;"
          f" branch thresholds {initial}, {dynamic}; signed rank-one bound 11025")


def check_real_norm_constant():
    from sympy import Symbol, cyclotomic_poly, resultant

    z = Symbol("z")
    for p in (5, 7, 11, 13, 17):
        phi = cyclotomic_poly(p, z)
        g = (p - 1) // 2
        for i in range(1, g + 1):
            numerator = int(resultant(phi, -(1 + z**i)**2, z))
            denominator = int(resultant(phi, 4 * (1 - z**i)**2, z))
            assert Fraction(numerator, denominator) == Fraction(1, 4**g * p)**2


if __name__ == "__main__":
    check_real_norm_constant()
    for prime in (7, 11, 13, 17, 19, 29, 37, 59, 103, 421):
        check_edges(prime)
    check_difference_sets()
    check_bipartite_covers()
    check_phase_multiplicities()
    check_lattice()
    check_numerical_bounds()
    print("Norm, edge, Frobenius, difference-set, phase and ray lattice checks passed.")

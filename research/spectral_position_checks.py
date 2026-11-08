"""Exact checks for spectral position lemmas. Synthetic spectra are labelled."""
from fractions import Fraction
from itertools import combinations
from math import comb, gcd, isqrt
from pathlib import Path
import hashlib
import json

ROOT = Path(__file__).resolve().parent


def is_prime(p):
    return p >= 2 and all(p % a for a in range(2, isqrt(p) + 1))


def bernoulli(n):
    b = [Fraction(1)]
    for r in range(1, n + 1):
        b.append(-sum((comb(r + 1, j) * b[j] for j in range(r)), Fraction()) / (r + 1))
    return b


def residue(x, p):
    assert x.denominator % p
    return x.numerator * pow(x.denominator, -1, p) % p


def spectral_case(p):
    assert is_prime(p)
    bnums = bernoulli(p - 3)
    bern = {k: residue(bnums[k], p) for k in range(2, p - 2, 2)}
    # A second construction uses ordinary integer power sums modulo p^2.
    for k, b in bern.items():
        s = sum(pow(a, k, p * p) for a in range(1, p)) % (p * p)
        assert s % p == 0
        assert s // p == b
    common_zero = set(range(1, p - 1, 2))
    congruences = 0
    for base in range(1, p):
        for m in range(1, p - 1, 2):
            direct = sum((base * a // p) * pow(a, -m, p) for a in range(1, p)) % p
            if direct:
                common_zero.discard(m)
            if m != 1:
                k = p - m
                formula = (base - pow(base, m, p)) * bern[k] * pow(k, -1, p) % p
                assert direct == formula
                congruences += 1
            elif base == p - 1:
                assert direct == p - 1
    irregular = sorted(k for k, b in bern.items() if b == 0)
    assert common_zero == {p - k for k in irregular}
    theta2_zero = [m for m in range(1, p - 1, 2)
                   if sum(pow(a, -m, p) for a in range((p + 1) // 2, p)) % p == 0]
    return {"p": p, "irregular_indices_from_exact_recurrence": irregular,
            "common_zero_odd_characters": sorted(common_zero),
            "theta2_only_zero_odd_characters": theta2_zero,
            "voronoi_congruences_checked": congruences,
            "bernoulli_residues": [[k, bern[k]] for k in sorted(bern)]}


def support_gcd(p, support):
    g = p - 1
    for m in support:
        g = gcd(g, m - support[0])
    return g


def rank_mod(matrix, p):
    a = [row[:] for row in matrix]
    r = 0
    for j in range(len(a[0])):
        pivot = next((i for i in range(r, len(a)) if a[i][j]), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        inv = pow(a[r][j], -1, p)
        a[r] = [x * inv % p for x in a[r]]
        for i in range(r + 1, len(a)):
            factor = a[i][j]
            a[i] = [(x - factor * y) % p for x, y in zip(a[i], a[r])]
        r += 1
    return r


def stabilizer_checks():
    count = 0
    for p in (7, 11, 13, 17, 19):
        odd = list(range(1, p - 1, 2))
        for size in range(1, min(4, len(odd)) + 1):
            for support in combinations(odd, size):
                stabilizer = [r for r in range(1, p)
                              if len({pow(r, m, p) for m in support}) == 1]
                assert len(stabilizer) == support_gcd(p, support)
                if len(stabilizer) > 2:
                    r = next(r for r in stabilizer if r not in (1, p - 1))
                    r = min(r, p - r)
                    indices = [1, r] if r < (p - 1) // 2 else [1, 2]
                    assert 2 * sum(indices) <= p - 1
                    matrix = [[pow(i, m, p) for i in indices] for m in support]
                    assert rank_mod(matrix, p) == 1
                count += 1
    return count


def synthetic_cases():
    p = 101
    j = list(range(2, 99, 4))
    support = sorted(p - k for k in j)
    assert len(support) == 25
    assert support_gcd(p, support) == 4
    matrix = [[1, pow(10, m, p)] for m in support]
    assert rank_mod(matrix, p) == 1
    assert {pow(10, m, p) for m in support} == {91}
    first = {"p": p, "synthetic_only": True, "allowed_indices": j,
             "spectral_gcd": 4, "dependent_columns": [1, 10], "rank": 1}
    p = 223
    support = [m for m in range(3, p - 1, 2) if m % 3]
    assert len(support) == 73 and support_gcd(p, support) == 2
    assert p > 6 ** 3
    columns = [1, 39, 183]
    assert pow(39, 3, p) == 1 and 39 ** 2 % p == 183
    matrix = [[pow(i, m, p) for i in columns] for m in support]
    assert rank_mod(matrix, p) == 2
    assert all(sum(row) % p == 0 for row in matrix)
    assert [6 * i % p for i in columns] == [6, 11, p - 17]
    assert 2 * (6 + 11 + 17) <= p - 1
    for m in support:
        assert (pow(6, m, p) + pow(11, m, p) - pow(17, m, p)) % p == 0
    second = {"p": p, "synthetic_only": True, "allowed_odd_characters": support,
              "spectral_gcd": 2, "dependent_columns": columns, "rank": 2,
              "multiplier": 6, "small_signed_columns": [6, 11, -17]}
    return [first, second]


def box_check(p, indices):
    q = len(indices)
    Q = 2 * q
    assert p > Q ** q
    assert len({min(a % p, (-a) % p) for a in indices}) == q
    boxes = {}
    for u in range(p):
        residues = [(u * a) % p for a in indices]
        key = tuple(Q * a // p for a in residues)
        if key in boxes:
            v, old = boxes[key]
            differences = [a - b for a, b in zip(residues, old)]
            absolute = [abs(a) for a in differences]
            assert len(set(absolute)) == q and 0 not in absolute
            assert all(Q * abs(a) < p for a in differences)
            assert 2 * sum(absolute) <= p - 1
            assert all((d - (u - v) * a) % p == 0 for d, a in zip(differences, indices))
            return {"p": p, "indices": indices, "multiplier": u - v,
                    "small_signed_indices": differences}
        boxes[key] = (u, residues)
    raise AssertionError("pigeonhole contradiction")


def determinant_mod(matrix, p):
    a = [row[:] for row in matrix]
    value = 1
    for j in range(len(a)):
        pivot = next((i for i in range(j, len(a)) if a[i][j]), None)
        if pivot is None:
            return 0
        if pivot != j:
            a[j], a[pivot] = a[pivot], a[j]
            value = -value
        diagonal = a[j][j]
        value = value * diagonal % p
        inverse = pow(diagonal, -1, p)
        for i in range(j + 1, len(a)):
            factor = a[i][j] * inverse % p
            a[i] = [(x - factor * y) % p for x, y in zip(a[i], a[j])]
    return value % p


def prefix_minor(p, M, indices):
    h = (p - 1) // 2
    L = h - 1 - M
    assert len(indices) <= L
    points = [pow(i, -2, p) for i in indices]
    assert len(set(points)) == len(points)
    matrix = [[pow(i, p - 2 * (M + 1 + row), p) for i in indices]
              for row in range(len(indices))]
    direct = determinant_mod(matrix, p)
    product = 1
    for i, point in zip(indices, points):
        product = product * i * pow(point, M + 1, p) % p
    for i, a in enumerate(points):
        for b in points[i + 1:]:
            product = product * (b - a) % p
    assert direct == product and direct != 0
    return {"p": p, "excluded_low_even_weights": M, "indices": indices,
            "surviving_allowed_characters": L, "minor_determinant": direct,
            "scope": "abstract allowed spectrum; not an actual class group"}


def main():
    cases = [spectral_case(p) for p in list(filter(is_prime, range(5, 48))) + [59, 67, 157]]
    count = stabilizer_checks()
    synth = synthetic_cases()
    boxes = [box_check(p, indices) for p, indices in
             ((223, [1, 39, 183]), (257, [1, 17, 91]),
              (421, [2, 73, 150]), (4099, [1, 31, 209, 1800]))]
    assert all(is_prime(case["p"]) for case in boxes)
    prefixes = [prefix_minor(p, M, indices) for p, M, indices in
                ((37, 2, list(range(1, 6))), (157, 3, list(range(1, 13))),
                 (223, 5, [6, 11, 17]), (47, 1, [1, 3, 4]),
                 (101, 4, [1, 10, 17, 21]))]
    files = ["SPECTRAL_POSITION_OBSTRUCTION.md", "spectral_position_checks.py",
             "FIRST_CASE_ORBIT_RANK.md"]
    report = {
        "scope": "Finite identities supporting the written general lemmas; synthetic spectra are not actual class groups or Fermat solutions",
        "spectral_cases": cases, "diagonal_stabilizer_subset_checks": count,
        "synthetic_cases": synth, "pigeonhole_examples": boxes,
        "prefix_vandermonde_examples": prefixes,
        "sha256": {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest() for name in files},
    }
    (ROOT / "spectral_position_checks.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"primes_checked": [c["p"] for c in cases],
                      "congruences_checked": sum(c["voronoi_congruences_checked"] for c in cases),
                      "stabilizer_subsets": count, "synthetic_examples": len(synth),
                      "pigeonhole_examples": len(boxes),
                      "prefix_minor_examples": len(prefixes),
                      "157_common_zero": cases[-1]["common_zero_odd_characters"]}, ensure_ascii=False))


if __name__ == "__main__":
    main()

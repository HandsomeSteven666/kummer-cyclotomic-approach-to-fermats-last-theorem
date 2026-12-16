"""Check the two-point identity on smooth Fermat curves over prime fields."""

from collections import Counter
from itertools import product
from math import isqrt
from random import Random

from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def field_test(p, q, count=120):
    assert prime(p) and prime(q) and (q - 1) % p == 0
    root = next(pow(x, (q - 1) // p, q) for x in range(2, q)
                if pow(x, (q - 1) // p, q) != 1)
    phases = [pow(root, w, q) for w in range(p)]
    preimages = {}
    for v in range(1, q):
        preimages.setdefault(pow(v, p, q), []).append(v)
    points = [(z, v) for z in range(1, q)
              for v in preimages.get((pow(z, p, q) - 1) % q, [])]
    assert len({pow(z, p, q) for z, v in points}) >= 2
    random = Random((p << 20) + q)
    valid = 0
    class_counts = Counter()
    while valid < count:
        zp, vp = random.choice(points)
        z, v = random.choice(points)
        if pow(z, p, q) == pow(zp, p, q):
            continue
        a = random.randint(1, q - 1)
        b, c = -a * zp % q, a * vp % q
        tame_product, central = 1, 1
        for w in range(1, p):
            phase = phases[w]
            x = (a * phase * v - c) % q
            y = (b * phase * v * pow(z, -1, q) + c) % q
            line = (a * phase * z + b) % q
            tame_product *= pow(y * line * pow(x, -1, q) % q, w, q)
            tame_product %= q
            factor = (a * phase + b) * (phase * z - 1) * pow(phase - 1, -1, q)
            central = central * pow(factor, w, q) % q
        exponent = (q - 1) // p
        assert pow(tame_product * pow(central, -1, q), exponent, q) == 1
        class_counts[pow(central, exponent, q)] += 1
        valid += 1
    assert len(class_counts) > 1
    carries = Counter()
    for i, k in product(range(p), repeat=2):
        w = (i - k) % p
        multiplicity = -i + k + w
        assert multiplicity == p * int(k > i)
        if k > i:
            carries[w] += 1
    assert all(carries[w] == w for w in range(p))
    return valid, len(class_counts)


def split_prime_with_nontrivial_class(p, j):
    order = p ** j
    for m in range(1, 601):
        q = m * order + 1
        if not prime(q):
            continue
        base = next(pow(r, m, q) for r in range(2, q)
                    if pow(r, (q - 1) // p, q) != 1)
        assert pow(base, order, q) == 1 and pow(base, order // p, q) != 1
        root = pow(base, order // p, q)
        phases = [pow(root, u, q) for u in range(p)]
        for t in range(1, order):
            if t % p == 0:
                continue
            xi = pow(base, t, q)
            eta = pow(xi, p, q)
            if pow(eta - 1, (q - 1) // p, q) != 1:
                continue
            value = 1
            for u in range(1, p):
                value = value * pow(phases[u] * xi - 1, u, q) % q
            character = pow(value, (q - 1) // p, q)
            if character != 1:
                return q, root, xi, character
    raise AssertionError((p, j))


def check_incidence_lattice(p):
    rows = [[int(i == u) for u in range(p)] +
            [int(k == u) for u in range(p)] +
            [int((i - k) % p == u) for u in range(p)]
            for i, k in product(range(p), repeat=2)]
    diagonal = smith_normal_form(Matrix(rows), domain=ZZ)
    invariants = [abs(int(diagonal[i, i])) for i in range(3 * p)]
    assert invariants == [1] * (3 * p - 3) + [p, 0, 0]


if __name__ == "__main__":
    for p, q in [(5, 401), (7, 1009), (11, 2003), (13, 2861)]:
        check_incidence_lattice(p)
        print(p, q, *field_test(p, q))
    for p, j in product((5, 7, 11, 13), (2, 3)):
        print(p, j, *split_prime_with_nontrivial_class(p, j))

"""Check critical-character ranks in finite projective geometry, without Fermat solutions."""
from itertools import combinations
from random import Random

from sympy import Matrix

from verify_six_weight_one_directions import basis
from verify_reciprocal_phase_rows_and_the_third_digit import F, t, wild


def rank(rows, p):
    a = [list(row) for row in rows]
    height = 0
    for col in range(len(a[0])):
        pivot = next((j for j in range(height, len(a)) if a[j][col] % p), None)
        if pivot is None:
            continue
        a[height], a[pivot] = a[pivot], a[height]
        a[height] = [v * pow(a[height][col] % p, -1, p) % p for v in a[height]]
        for j in range(height + 1, len(a)):
            coefficient = a[j][col] % p
            a[j] = [(x-coefficient*y) % p for x, y in zip(a[j], a[height])]
        height += 1
        if height == len(a):
            break
    return height


def direction(x, y, p):
    return [pow(h % p, -1, p) if h % p else 0
            for h in (x, y, -x-y, 2*x+y, y-x, -x-2*y)]


def main():
    cusps = [(4, 2, 0, 2, 0, 0), (0, 4, 2, 0, 2, 0), (2, 0, 4, 0, 0, 2)]
    unit = (2, 2, 2, 1, 1, 1)
    wstar = [a-b for a, b in zip(cusps[2], unit)]
    u = [3, -3, 0, 1, -2, 1]
    v = [0, -3, 3, -1, -1, 2]
    project = Matrix(4, 6, lambda i, j: int(j-i in (0, 1, 2))) * basis.inv()
    assert 6*project*Matrix(wstar) == Matrix([2, -1, -1, 2])
    cusp_moment = basis.inv() * (wild/F - Matrix(cusps[2]))
    assert (cusp_moment[1] + t*(cusp_moment[0]+cusp_moment[1])).cancel() == 0
    assert (cusp_moment[0]+cusp_moment[1]).cancel() != 0
    for (a, b), expected in zip(combinations(range(3), 2),
                                (12*t, 12*t*(t+1), -12*(t+1))):
        matrix = Matrix.hstack(wild/F-Matrix(cusps[a]), wild/F-Matrix(cusps[b]))
        assert (F*matrix[[0, 2], :].det()-expected).cancel() == 0

    rng = Random(931)
    counts = [0, 0, 0]
    for p in (59, 61, 67, 71, 73):
        pts = [(1, y) for y in range(p)] + [(0, 1)]
        rows = [direction(x, y, p) for x, y in pts]
        iso = [i for i, (x, y) in enumerate(pts) if (x*x+x*y+y*y) % p == 0]
        ordinary = sorted(set(range(p+1)) - set(iso))
        for j in range(3):
            if len(iso) < j:
                continue
            for _ in range(120):
                indices = rng.sample(iso, j) + rng.sample(ordinary, 3-j)
                s = [rows[i] for i in indices]
                while True:
                    z = rng.randrange(1, p-1)
                    f = (z*z+z+1) % p
                    if f:
                        break
                h = [int(x.subs(t, z)) * pow(f, -1, p) % p for x in wild]
                c = [a-b for a, b in zip(cusps[2], h)]
                a = [x-y for x, y in zip(cusps[0], h)]
                three = [x-y for x, y in zip(unit, h)]
                assert rank(s, p) == 3
                projected_wstar = rank(s+[u, v, wstar], p) > rank(s+[u, v], p)
                if j == 2:
                    assert rank(s+[c], p) == 3 and rank(s+[three], p) == 4
                    extra = rng.sample([k for k in ordinary if k not in indices], 2)
                    assert rank(s+[rows[k] for k in extra], p) == 5
                elif j == 1:
                    assert projected_wstar and rank(s+[c, three], p) == 5
                elif projected_wstar:
                    assert rank(s+[three, c, a], p) == 6
                if j < 2:
                    assert rank(s+[c], p) == 4 and rank(s+[a], p) == 4
                counts[j] += 1
    print("Exact wild determinants and three-coordinate projection verified")
    print("Critical triples checked with zero, one, two cubic directions:", counts)


if __name__ == "__main__":
    main()


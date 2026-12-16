"""Finite abelian group checks for four ratios with five disjoint supports."""

from collections import Counter
from itertools import product


def row_values(vector):
    a, b, c, full = vector
    return (a + b + c + full, a + full, b + full, c + full, full)


def check_modules(p, depth):
    size = p**depth
    rows = [row_values(vector) for vector in product(range(size), repeat=4)]
    checked = 0
    for exponents in product(range(depth + 1), repeat=5):
        moduli = tuple(p**e for e in exponents)
        image = {
            tuple(value % modulus for value, modulus in zip(row, moduli))
            for row in rows
        }
        expected = sorted(exponents)[1:]
        assert len(image) == p**sum(expected)
        # The orders of all elements determine the abstract p-group.
        for k in range(1, depth):
            killed = sum(all((p**k * value) % modulus == 0
                             for value, modulus in zip(element, moduli))
                         for element in image)
            assert killed == p**sum(min(e, k) for e in expected)
        checked += 1
    return checked


def check_block_depths(p, h):
    # Only the equalities and distinct residues used in the block-count proof.
    central = p**(p * h - 2)
    plus = p**(h - 1)
    minus = plus + p**(2 * h - 1)
    full = p**(p * h - 1)
    for level, minimum in ((h, 2), (2 * h, 3), (p * h - 1, 4)):
        modulus = p**level
        zero_locations = [0, central, plus, minus,
                          (central + plus + minus - full) * pow(2, -1, modulus)]
        counts = Counter(value % modulus for value in zero_locations)
        assert 5 - max(counts.values()) == minimum


def check_mixed_tower(p, h):
    """Check the collision test by multiplying norms, without p-adic logarithms."""
    mod_h = p ** (h + 1)
    mod_2h = p ** (2 * h + 1)
    checks = 0
    for residue in range(1, p):
        teich = pow(residue, p ** (2 * h), mod_2h)
        for offset in (0, 1, p ** (h - 1), p**h, -p**h, p ** (2 * h)):
            a = (teich + offset) % mod_2h
            if a % p == 0:
                continue
            for digit in (1, 2, p - 1):
                c = digit * p**h
                # v_p(a+b)=ph-1, so b=-a to the full precision needed here.
                b = -a
                axis = [b*b + b*a + a*a, a*a + a*c + c*c, b*b + b*c + c*c]
                total = a**(2*p) + (a*c)**p + c**(2*p)
                u = c * pow(a, -1, mod_h) % mod_h
                for epsilon in (0, 1):
                    correction = 3**epsilon
                    # The two anticyclotomic values 0 and -u/p separate the groups.
                    # Within each group double the cyclotomic coordinate to avoid square roots.
                    n0, nplus, nminus = [v * pow(correction, -1, mod_h) % mod_h for v in axis]
                    nall = total * pow(correction, -1, mod_h) % mod_h
                    raw = [1, n0*n0, nplus*nplus, nminus*nminus,
                           n0*nplus*nminus*pow(nall, -1, mod_h)]
                    points = [(index >= 2, pow(value, p-1, mod_h)) for index, value in enumerate(raw)]
                    conditions = (pow(a, 2*(p-1), mod_h) != pow(correction, p-1, mod_h)
                                  and pow(a, p-1, mod_h) not in ((1+u) % mod_h, (1-u) % mod_h))
                    assert (len(set(points)) == 5) == conditions
                    assert max(points.count(point) for point in points) <= 2
                    assert ((pow(axis[0], p-1, mod_2h) == pow(correction, p-1, mod_2h))
                            == (pow(a, 2*(p-1), mod_2h) == pow(correction, p-1, mod_2h)))
                    checks += 1
    return checks


if __name__ == "__main__":
    for p, depth in ((3, 2), (5, 1), (7, 1)):
        print(f"p={p} depth={depth}: {check_modules(p, depth)} complete module checks")
    for p in (5, 7, 11, 13, 19):
        for h in (3, 4, 5, 7):
            check_block_depths(p, h)
    print("60 block-depth checks passed")
    mixed = sum(check_mixed_tower(p, h) for p in (5, 7, 11, 13, 17) for h in (3, 4))
    print(f"{mixed} mixed-tower collision checks passed")

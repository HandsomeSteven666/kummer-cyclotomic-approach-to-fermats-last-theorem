"""Check the wild moment flags in the residue field, with no FLT input."""

def entries(p, y, levels):
    g = (p - 1) // 2
    z = (1 - y * y) % p
    iy = pow(y, -1, p)
    terms = []
    choose = 1
    z_power = 1
    for k in range(1, g + 1):
        z_power = z_power * z % p
        inv = pow(k, -1, p)
        term = (-1) ** ((g - k) % 2) * choose * (z_power - 1) * iy % p
        terms.append((term, inv))
        choose = choose * (g - k) * inv % p
    return [sum(term * pow(inv, n + 1, p) for term, inv in terms) % p for n in levels]


def operator_check(p):
    g = (p - 1) // 2
    for y in range(1, p):
        # Apply the dual of (1 + (1+U)d/dU)^(-1) in monomial coordinates.
        moments = [-y * pow(-y * y, s, p) * pow(s + 1, -1, p) % p for s in range(g)]
        expected = entries(p, y, range(1, g + 1))
        for n in range(1, g + 1):
            updated = []
            for s, old in enumerate(moments):
                lower = s * updated[-1] if s else 0
                updated.append((old - lower) * pow(s + 1, -1, p) % p)
            assert updated[-1] == expected[n - 1]
            moments = updated


def cusp_check(p, bound):
    g = (p - 1) // 2
    h = [1] + [0] * bound
    for k in range(1, g + 1):
        inv = pow(k, -1, p)
        for n in range(1, bound + 1):
            h[n] = (h[n] + inv * h[n - 1]) % p
    factor = (-1) ** (g % 2) * pow(g, -1, p)
    assert entries(p, 1, range(1, bound + 1)) == [factor * v % p for v in h[1:]]
    return h[1:]


def cubic_determinant(p, columns):
    a, b, c = columns
    return (a[0] * (b[1] * c[2] - b[2] * c[1]) - b[0] * (a[1] * c[2] - a[2] * c[1])
            + c[0] * (a[1] * b[2] - a[2] * b[1])) % p


def ordinary_carry_roots(p):
    roots = {}
    modulus = p * p
    for t in range(2, p - 1):
        triple = (1, t, -1 - t)
        if len({v % p for v in triple}) != 3 or (t * t + t + 1) % p == 0:
            continue
        if sum(pow(v, p, modulus) for v in triple) % modulus:
            continue
        nodes = [(triple[(i + 1) % 3] - triple[(i + 2) % 3]) * pow(v, -1, p) % p
                 for i, v in enumerate(triple)]
        levels = [entries(p, y, (1, 2)) for y in nodes]
        assert all(level[0] == 0 for level in levels)
        row = tuple(level[1] for level in levels)
        roots.setdefault(row, []).append(t)
        if p == 1093 and t == 125:
            assert nodes == [251, 340, 747]
            assert cubic_determinant(p, [entries(p, y, (6, 7, 8)) for y in nodes]) == 250
    return roots


if __name__ == '__main__':
    for prime in (11, 13, 17, 31, 37, 47, 53):
        operator_check(prime)
        cusp_check(prime, (prime - 1) // 2)
    for prime in (37, 1093, 3511):
        triple = (1, 2, prime - 3)
        nodes = [(triple[(i + 1) % 3] - triple[(i + 2) % 3]) * pow(v, -1, prime) % prime
                 for i, v in enumerate(triple)]
        columns = [entries(prime, y, (6, 7, 8)) for y in nodes]
        print(prime, nodes, columns, cubic_determinant(prime, columns), cusp_check(prime, 8))
    expected = {933: [125, 373, 716], 160: [376, 719, 967],
                475: [281, 562, 563], 618: [529, 530, 811]}
    assert ordinary_carry_roots(1093) == {(key,) * 3: values for key, values in expected.items()}
    assert ordinary_carry_roots(3511) == {}
    print('ordinary carry roots at 1093 and 3511 verified')

"""Check central binomial sums and the cyclic three-point determinant in F_p."""

from math import comb

from verify_first_case_wild_moment_matrix import cubic_determinant, entries, ordinary_carry_roots


def evaluate(coefficients, argument, p):
    result = 0
    for c in reversed(coefficients):
        result = (result * argument + c) % p
    return result


def central_coefficients(p, n):
    return [0] + [comb(2 * k, k) * pow(k, -n, p) % p for k in range(1, (p + 1) // 2)]


def multiple_coefficients(p, weight):
    # Depth-composition sum, computed by its two possible first-index operations.
    coeff = [0] + [2 * pow(k, -1, p) % p for k in range(1, p)]
    for _ in range(1, weight):
        new = [0]
        cumulative = 0
        for k, value in enumerate(coeff[1:], 1):
            new.append((value - cumulative) * pow(k, -1, p) % p)
            cumulative += value
        coeff = new
    return coeff


def cubic_remainder(coefficients, h, p):
    # X^3 = (h+3)X^2 - 3X + 1.
    u, v, w = 0, 0, 0
    for coeff in reversed(coefficients):
        u, v, w = (coeff + w) % p, (u - 3 * w) % p, (v + (h + 3) * w) % p
    return [u, v, w]


def degree_from_values(values, p):
    differences = list(values)
    degree = 0
    while len(differences) > 1:
        differences = [(b - a) % p for a, b in zip(differences, differences[1:])]
        if not any(differences):
            return degree
        degree += 1
    return degree


def check_prime(p):
    g = (p - 1) // 2
    scalar = (-1) ** g * g % p
    central = [central_coefficients(p, n) for n in range(1, 9)]
    multiple = [multiple_coefficients(p, n) for n in range(1, 9)]
    centered = []
    for row in central:
        row = row.copy()
        row[0] = -evaluate(row, pow(4, -1, p), p) % p
        centered.append(row)
    for t in range(p):
        x = t * (1 - t) % p
        for first, second in zip(central, multiple):
            assert evaluate(first, x, p) == evaluate(second, t, p)

    seen = set()
    for t in range(2, p):
        a, b, c = 1, -t % p, (t - 1) % p
        q, r = (a*b + b*c + c*a) % p, a*b*c % p
        if not q or len({a, b, c}) < 3:
            continue
        h = pow(q, 3, p) * pow(r, -2, p) % p
        seen.add(h)
        nodes = [(b-c) * pow(a, -1, p) % p, (c-a) * pow(b, -1, p) % p,
                 (a-b) * pow(c, -1, p) % p]
        columns = [entries(p, y, range(1, 9)) for y in nodes]
        remainders = [cubic_remainder(row, h, p) for row in centered]
        for i, node in enumerate(nodes):
            x = (1 - node * node) * pow(4, -1, p) % p
            assert ((x - 1)**3 - h * x * x) % p == 0
            for values, rem in zip(columns[i], remainders):
                assert scalar * node * values % p == evaluate(rem, x, p)
        raw_det = cubic_determinant(p, [col[5:] for col in columns])
        assert pow(scalar, 3, p) * raw_det % p == h * cubic_determinant(p, remainders[5:]) % p
    uncentered = [cubic_determinant(p, [cubic_remainder(row, h, p) for row in central[5:]])
                  for h in range(p)]
    assert degree_from_values(uncentered, p) == g - 3
    return len(seen)


if __name__ == '__main__':
    for prime in (17, 19, 23, 31, 37, 47, 53, 67, 101):
        print(prime, 'ordinary orbits', check_prime(prime))
    for prime in (1093, 3511):
        roots = ordinary_carry_roots(prime)
        assert all(any(row) for row in roots)
        print(prime, 'ordinary carry roots', sum(map(len, roots.values())),
              'passing second row', 0)

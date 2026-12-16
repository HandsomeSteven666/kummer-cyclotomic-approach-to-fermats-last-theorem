"""Verify local angular terms, the axis filter and the geometric residue rank."""

from math import isqrt


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def primitive_root(ell):
    divisors = [d for d in range(2, ell) if (ell - 1) % d == 0 and prime(d)]
    return next(x for x in range(2, ell)
                if all(pow(x, (ell - 1) // d, ell) != 1 for d in divisors))


def matrix_rank(rows, p):
    pivots = {}
    for row in rows:
        for j in range(len(row)):
            val = row[j]
            if val == 0:
                continue
            if j not in pivots:
                scalar = pow(val, -1, p)
                pivots[j] = [scalar * x % p for x in row]
                break
            row = [(x - val * y) % p for x, y in zip(row, pivots[j])]
    return len(pivots)


def residue_rank(p):
    rows = []
    for i in range(p):
        for j in range(p):
            row = [0] * (3 * (p - 1))
            for edge, h in enumerate((i, j, (-i - j) % p)):
                if h:
                    row[edge * (p - 1) + h - 1] = 2
            rows.append(row)
    assert matrix_rank(rows, p) == 3 * p - 4


def phase_vectors(p):
    # The affine coordinate scale is fixed by b = 1.
    allowed = []
    for a in range(p):
        c = (-a - 1) % p
        if a and c and (a * a + a + 1) % p:
            allowed.append(((a - 1) % p, (1 - c) % p, (c - a) % p))
    count = 0
    for i in range(p):
        for j in range(p):
            h = (i, j, (-i - j) % p)
            if h == (0, 0, 0):
                continue
            f = [pow(x, -2, p) if x else 0 for x in h]
            if sum(f) % p == 0:
                assert all(h) and (i * i + i * j + j * j) % p == 0
            for l in allowed:
                assert any((f[x] * l[y] - f[y] * l[x]) % p
                           for x, y in ((0, 1), (1, 2), (2, 0)))
                count += 1
    return count


def local_checks(p, ell):
    g = primitive_root(ell)
    rho = pow(g, (ell - 1) // 3, ell)
    zeta = pow(g, (ell - 1) // p, ell)
    modulus = ell * ell
    r = pow(rho, ell, modulus)
    z = pow(zeta, ell, modulus)
    cusp = p * pow(rho, p - 1, ell) * (2 * pow(rho, p, ell) + 1) * (rho - rho**2) % ell
    constants = [cusp]
    for s in range(1, p):
        w = pow(zeta, s, ell)
        constants.append((1 - rho * w) * pow(1 - w, -1, ell) % ell)
    for h in range(p):
        t0 = r * pow(z, h, modulus) % modulus
        t = t0 + ell
        value = (pow(t, 2 * p, modulus) + pow(t, p, modulus) + 1) % modulus
        assert value % ell == 0 and value != 0
        for j in range(p):
            w = pow(zeta, j, ell)
            if h == j:
                reading = (value // ell) * (t - rho**2 * w) % ell
            else:
                reading = (t - rho**2 * w) * pow(t - rho * w, -1, ell) % ell
            assert reading == constants[(j - h) % p]

    def coordinate(h):
        result = 1
        for j in range(1, p):
            result = result * pow(constants[(j - h) % p], pow(j, -2, p), ell) % ell
        return pow(result, (ell - 1) // p, ell)

    return rho, zeta, pow(3, (ell - 1) // p, ell), coordinate(1), coordinate(-2)


if __name__ == "__main__":
    counts = 0
    vectors = 0
    for p in (5, 7, 11, 13, 17, 19):
        residue_rank(p)
        vectors += phase_vectors(p)
        for ell in range(1 + 3 * p, 2001, 3 * p):
            if prime(ell):
                local_checks(p, ell)
                counts += p * p
    print(f"{counts} local values verified and six full ranks verified.")
    print(f"{vectors} eligible coordinate and phase pairs verified.")
    example = local_checks(59, 709)
    assert example == (227, 551, 400, 181, 59)
    print("p=59, ell=709 (rho, zeta, 3 residue, D1 residue, D-2 residue):", example)

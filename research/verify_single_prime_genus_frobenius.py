"""Compute all Frobenius rows at a genuinely prime Eisenstein norm."""

from flint import fmpz

from verify_single_marked_norm_difference import norm, power


def row_rank(rows, p):
    pivots = {}
    for row in rows:
        v = list(row)
        for i in range(len(v)):
            entry = v[i]
            if not entry:
                continue
            if i not in pivots:
                scale = pow(entry, -1, p)
                pivots[i] = [scale * x % p for x in v]
                break
            v = [(x - entry * y) % p for x, y in zip(v, pivots[i])]
    return len(pivots)


def main():
    p = 11
    x, y = (1453, -14519), (-1452, 14519)
    delta = tuple(a + b for a, b in zip(power(x, p), power(y, p)))
    q = norm(delta)
    assert fmpz(q).is_prime() and q % (3 * p**3) == 1
    rho = -delta[0] * pow(delta[1], -1, q) % q
    assert (rho**2 + rho + 1) % q == 0
    at = lambda z, w: (z[0] + z[1] * w) % q
    root = -at(x, rho) * pow(at(y, rho), -1, q) % q
    log = {pow(root, j, q): j for j in range(p)}
    assert len(log) == p and pow(root, p, q) == 1
    def score(z):
        return log[pow(z % q, (q - 1) // p, q)]

    f = [score(norm(x) - norm(y) * pow(root, j, q)) for j in range(p)]
    h = {u: f[(1 + u) % p] for u in range(1, p)}
    moments = [sum(pow(u, j, p) * h[u] for u in h) % p for j in range(p - 1)]
    assert f[0] == f[1] == sum(f) % p == 0
    assert all(moments[j] == moments[-1 - j] for j in range(p - 1))

    all_rows = []
    for sign in (0, 1):
        for k in range(1, p):
            inv_k = pow(k, -1, p)
            row = []
            for orientation in (0, 1):
                # alpha = rho for this pair, since x/y equals rho mod p^2.
                w = rho if sign == orientation else pow(rho, 2, q)
                for s in range(1, p):
                    zeta = pow(root, k * s, q)
                    num = (at(x, w) + zeta * at(y, w)) % q
                    den = (w + zeta) % q
                    # The ramified column is recovered from the fixed norm root.
                    row.append(inv_k * score(num * pow(den, -1, q)) % p if num else None)
            assert row.count(None) == 1
            missing = row.index(None)
            row[missing] = -sum(z for z in row if z is not None) % p
            assert row[missing] == 0
            expected = [0 if orientation == sign else inv_k * h[k * s % p] % p
                        for orientation in (0, 1) for s in range(1, p)]
            assert row == expected
            all_rows.append(row)

    zeros = [j for j in range(p - 1) if moments[j] == 0]
    rank = row_rank(all_rows, p)
    assert rank == 2 * (p - 1 - len(zeros))
    assert 2 * p - 3 - rank == 2 * len(zeros) - 1
    print(f'p = {p}, {len(all_rows)} Frobenius rows of length {2 * (p - 1)}')
    print(f'M = {moments}, zero indices = {zeros}')
    print(f'Frobenius span rank = {rank}, split quotient rank = {2*p-3-rank}')


if __name__ == '__main__':
    main()

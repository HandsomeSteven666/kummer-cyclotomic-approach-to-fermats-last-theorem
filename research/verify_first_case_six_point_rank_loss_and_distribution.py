"""Exact positive-characteristic ranks and division rows for two six-point orbits."""
from math import gcd, isqrt
from random import Random
from flint import nmod_mat


def orbit(t, p):
    w = (1-t) % p
    return sorted({t, w, pow(t, -1, p), pow(w, -1, p),
                   -w*pow(t, -1, p) % p, -t*pow(w, -1, p) % p})


def rank(rows, p):
    return nmod_mat(len(rows), len(rows[0]), [c for row in rows for c in row], p).rank()


def check(p, d, q, t0, expected_reads, all_carriers):
    m, n = 3, 3*q
    assert all(p % a for a in range(2, isqrt(p)+1))
    assert all(q % a for a in range(2, isqrt(q)+1))
    assert p > 2*n and (p-1) % d == 0 and q % (m*d) == 1 and gcd(m,d) == 1
    points = orbit(t0, p)
    assert len(points) == 6 and all(pow(u, d, p) == 1 for u in points)
    units = [j for j in range(1, n) if gcd(n, j) == 1]
    powers = {u: [pow(u, k, p) for k in range(2*n+1)] for u in points}
    for t in points if all_carriers else [t0]:
        rows = []
        for b in units:
            inv = pow(b, -1, n)
            s = [j*inv % n for j in units]
            for B in (b, n+b):
                rows.append([powers[t][B+(j-B*k)//n] for j, k in zip(units, s)])
            base = rows[-2]
            for u in points:
                rows.append([a*powers[u][k] % p for a, k in zip(base, s)])
        X = pow(t, -pow(n, -1, d), p)
        W = [(1 if j % m == 1 else -1)*pow(X, j, p) % p for j in units]
        assert all(sum(a*c for a, c in zip(row, W)) % p == 0 for row in rows)
        before = rank(rows, p)
        reads = []
        for j in (1, 2):
            extra = [powers[t][(v-j)//m] if v % m == j else 0 for v in units]
            reads.append(sum(a*c for a, c in zip(extra, W)) % p)
            rows.append(extra)
        after = rank(rows, p)
        assert (before, after) == (len(units)-1, len(units))
        assert all(reads)
        if t == t0:
            assert tuple(reads) == expected_reads
        print(p, n, t, X, 'ordinary and mixed rank', before, 'with division', after, 'reads', reads)
    if p == 1151:
        assert len(set(points) | {t0*u % p for u in points}) == 12
        assert pow(t0*t0-t0+1, 3, p)*pow(t0*t0*(1-t0)**2, -1, p) % p == 34


def three_dimensional():
    p, m, d, q, t = 2269, 5, 42, 211, 28
    n = m*q
    assert all(p % i for i in range(2, isqrt(p)+1))
    assert all(q % i for i in range(2, isqrt(q)+1))
    assert q % (m*d) == 1 and (p-1) % d == 0 and gcd(m,d) == 1 and p > 2*n
    points = orbit(t, p)
    assert all(pow(u, d, p) == 1 for u in points)
    assert len(set(points) | {t*u % p for u in points}) == 12
    units = [j for j in range(1, n) if gcd(j, n) == 1]
    X = pow(t, -pow(n, -1, d), p)
    assert X == 243
    h = len(units)
    powers = {u: [pow(u, k, p) for k in range(2*n+1)] for u in points}
    # Any row subset proves a lower bound. The known independent kernel
    # vectors give the matching upper bound for the full matrix.
    selected = sorted(Random(2026).sample(range(8*h), 2300))
    rows = []
    for index in selected:
        b, which = units[index//8], index % 8
        inv = pow(b, -1, n)
        B = n+b if which == 1 else b
        s = [j*inv % n for j in units]
        row = [powers[t][B+(j-B*k)//n] for j, k in zip(units, s)]
        if which >= 2:
            v = points[which-2]
            row = [a*powers[v][k] % p for a, k in zip(row, s)]
        rows.append(row)
    assert rank(rows,p) == 837 and h == 840
    readings = [(q-1)*pow(X,j,p) % p for j in range(1,m)]
    assert readings == [1112,205,2166,2199]
    print(p, n, t, X, 'rank 837 of 840; division reads', readings)


if __name__ == '__main__':
    check(521, 26, 79, 99, (86, 159), True)
    check(1151, 46, 139, 200, (548, 643), False)
    three_dimensional()

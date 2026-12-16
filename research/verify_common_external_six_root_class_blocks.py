"""Exact checks for the six-edge nonvanishing argument, including an inert prime."""

from itertools import combinations
from math import comb, prod


def valuation(value, prime):
    assert value
    v = 0
    while value % prime == 0:
        value //= prime
        v += 1
    return v


def lift_unity(seed, prime, precision, order):
    root = seed
    derivative = pow(order * seed ** (order - 1), -1, prime)
    assert pow(root, order, prime) == 1
    for h in range(1, precision):
        m = prime**h
        error = (pow(root, order, m * prime) - 1) // m
        root += m * (-error * derivative % prime)
    assert pow(root, order, prime**precision) == 1
    return root


def example():
    p, q = 5, 101
    q5 = q**5
    root = lift_unity(87, q, 5, p)
    a = root + q5 * ((126 - root) * pow(q5, -1, 625) % 625)
    b = 1
    lam = a**p - b**p
    assert a == 717955585126
    assert a % 625 == 126 and a % q == 87
    assert a % q != 1 and pow(a, p, q) == 1
    assert valuation(lam, p) == 4 and valuation(lam, q) == 5
    unit = lam // q5
    assert unit % q == 97 and pow(unit, (q - 1) // p, q) == 36
    return a, lam, unit


def local_inert_check(a, unit):
    # The integral algebra modulo 101^3 is unramified: t^5 = unit, whose
    # reduction is irreducible because 97 is a non-fifth-power and mu_5 is present.
    p, q, h = 5, 101, 3
    mod = q**h
    zeta = lift_unity(36, q, h, p)
    one = (1, 0, 0, 0, 0)
    t = (0, 1, 0, 0, 0)

    def times(x, y):
        v = [0] * p
        for i, xi in enumerate(x):
            for j, yj in enumerate(y):
                degree = i + j
                v[degree % p] += xi * yj * (unit % mod if degree >= p else 1)
        return tuple(a % mod for a in v)

    def power(x, e):
        y = one
        while e:
            if e % 2:
                y = times(x, y)
            x = times(x, x)
            e //= 2
        return y

    def sigma(x, k=1):
        return tuple(a * pow(zeta, i * k, mod) % mod for i, a in enumerate(x))

    frob_t = tuple(c % q for c in power(t, q))
    assert frob_t == (0, 36, 0, 0, 0) == tuple(c % q for c in sigma(t))
    z = (a % mod, -q % mod, 0, 0, 0)
    norm, weighted = one, one
    for j in range(p):
        conjugate = sigma(z, j)
        norm = times(norm, conjugate)
        weighted = times(weighted, power(conjugate, j))
    assert norm == one and tuple(c % q for c in weighted) == one
    # Every fifth root of the weighted product has its residue in F_101.
    assert {x for x in range(q) if pow(x, 5, q) == 1} == {pow(36, i, q) for i in range(p)}
    # Principal units modulo q^h have exponent dividing q^{h-1}.
    y = power(weighted, pow(p, -1, q ** (h - 1)))
    assert power(y, 5) == weighted
    lhs = sigma(y)
    phases = [c for c in range(p) if lhs == times(times(z, y), (pow(zeta, c, mod), 0, 0, 0, 0))]
    assert phases == [1]
    return phases[0]


def independent_split_witness(a, lam):
    # At the completely split prime 31 the weighted product itself is not a fifth power.
    prime, zeta, theta = 31, 16, 7
    assert pow(zeta, 5, prime) == 1 and zeta != 1
    assert pow(theta, 5, prime) == lam % prime == 5
    zs = [(a - pow(zeta, j, prime) * theta) % prime for j in range(5)]
    assert zs == [15, 3, 28, 25, 8] and prod(zs) % prime == 1
    value = prod(pow(z, j, prime) for j, z in enumerate(zs)) % prime
    assert value == 15 and pow(value, 6, prime) == 16
    # Also evaluate T^3 z directly, using signed integer exponents.
    terminal = prod(pow(zs[j], (-1) ** (3-j) * comb(3,j), prime) for j in range(4)) % prime
    assert pow(terminal, 6, prime) == pow(16, -1, prime)
    return value, terminal


def group_ring(p):
    d = list(range(p))
    shift = d[-1:] + d[:-1]
    reflected = [d[-j % p] for j in range(p)]
    assert [new-old for new, old in zip(shift, d)] == [p-1]+[-1]*(p-1)
    assert [a+b for a,b in zip(d, reflected)] == [0]+[p]*(p-1)
    t = [1]+[0]*(p-1)
    for j in range(1,p):
        t = [t[(i-1) % p]-t[i] for i in range(p)]
        if j == p-2:
            assert all((coeff+weight+1) % p == 0 for coeff,weight in zip(t,d))
    assert all(coeff % p == 1 for coeff in t)


def determinant(rows):
    if not rows:
        return 1
    return sum((-1)**j * x * determinant([r[:j]+r[j+1:] for r in rows[1:]])
               for j,x in enumerate(rows[0]) if x)


def edge_minors():
    # Vertices in order (L1,L2,L3,Q1,Q2,Q3); each row is Q_i-L_j for i != j.
    matrix = []
    for i in range(3):
        for j in range(3):
            if i != j:
                row = [0]*6
                row[3+i], row[j] = 1, -1
                matrix.append(row)
    assert all(sum(row)==0 for row in matrix)
    minors = [determinant([[matrix[i][j] for j in cols] for i in rows])
              for rows in combinations(range(6),5) for cols in combinations(range(6),5)]
    assert len(minors) == 36 and set(minors) == {-1,1}
    return len(minors)


if __name__ == "__main__":
    a, lam, unit = example()
    c = local_inert_check(a, unit)
    value, terminal = independent_split_witness(a, lam)
    primes = (3,5,7,11,13,17,19,23,29,31,37,41,43,47,59,101)
    for p in primes:
        group_ring(p)
    s, p = valuation(lam,5), 5
    j0 = max(1,(p*p-p*s+s)//p+1)
    assert (j0,p-1-j0)==(2,2)
    print(f"A={a}; B=1; lambda={lam}")
    print(f"v5={s}; v101={valuation(lam,101)}; unit mod 101={unit%101}; "
          f"unit^20 mod 101={pow(unit,20,101)}; local c={c} mod 5")
    print(f"mod 31: weighted product={value}, terminal T^3 z={terminal}; j0={j0}, L={p-1-j0}")
    print(f"group ring: {len(primes)} odd primes; edge matrix: {edge_minors()} unit minors")

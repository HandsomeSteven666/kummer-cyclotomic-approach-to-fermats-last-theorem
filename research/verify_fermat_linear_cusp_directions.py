"""Finite local and combinatorial checks for the three linear sums."""

from itertools import product
from math import comb, isqrt, log


def split_prime(p):
    for q in range(2 * p + 1, 20000, 2 * p):
        if all(q % d for d in range(2, isqrt(q) + 1)) and pow(p, (q - 1) // p, q) == 1:
            return q
    raise ValueError(p)


def hensel(function, derivative, root, q, digits):
    inverse = pow(derivative(root), -1, q)
    place = q
    assert function(root) % place == 0
    for _ in range(1, digits):
        root += place * ((-function(root) // place * inverse) % q)
        place *= q
    assert function(root) % place == 0
    return root


def rhs(X, V, p, kappa, modulus):
    inv = pow(kappa, -1, modulus)
    return sum((-1) ** (k + 1) * comb(p, k) * pow(inv, k, modulus) *
               pow(X, p * (k - 1), modulus) * pow(1 + X * V, p - k, modulus)
               for k in range(1, p + 1)) % modulus


def local_models(p):
    q = split_prime(p)
    xi = next(v for v in range(2, q) if pow(v, p, q) == 1)
    radical = next(v for v in range(1, q) if pow(v, p, q) == p % q)
    count = 0
    for kappa, mu in ((p, 1), (1, 1), (1, p)):
        for depth in (1, 3):
            X = q**depth
            digits = p * depth + 3
            modulus = q**digits
            for j in range(p):
                v0 = (1 if kappa == p else radical) * pow(xi, j, q) % q
                V = hensel(lambda z: z**p - rhs(X, z, p, kappa, modulus),
                           lambda z: p * z ** (p - 1), v0, q, digits)
                a = 1 + X * V
                b = (pow(X, p, modulus) * pow(kappa, -1, modulus) - a) % modulus
                c = -X * V
                assert (a**p + b**p + c**p) % modulus == 0
                for i in range(p):
                    u0 = (1 if mu == 1 else radical) * pow(xi, i, q) % q
                    U = hensel(lambda z: z**p + mu * (b + c),
                               lambda z: p * z ** (p - 1), u0, q, digits)
                    assert (a + c - 1) % modulus == 0
                    assert (U**p - mu) % X == 0 and (V**p - p // kappa) % X == 0
                    if kappa == 1:
                        expected = i if mu == 1 else i - j
                        J = U if mu == 1 else U * pow(V, -1, q)
                        assert J % q == pow(xi, expected, q)
                    count += 1
    return q, count


def check_orbits(p, kappa, mu, weights):
    # Enumerate all orbits, including the labels over the real pair.
    pending = set(product(range(p), repeat=2 + len(weights)))
    large = 0
    while pending:
        i, j, *h = next(iter(pending))
        orbit = set()
        for a in range(1, p):
            for t in range(p if kappa == 1 else 1):
                orbit.add(((a * i + (t if mu == p else 0)) % p,
                           (a * j + (t if kappa == 1 else 0)) % p,
                           *(pow(a, k, p) * v % p for k, v in zip(weights, h))))
        assert orbit <= pending
        pending -= orbit
        nontrivial = (i != 0 or j != 0) if kappa == p else (i != (j if mu == p else 0))
        if nontrivial:
            large += 1
            assert len(orbit) == (p - 1) * (p if kappa == 1 else 1)
    assert large == p**len(weights) * (p + 1 if kappa == p else 1)
    return large


def check_sizes():
    for p in (37, 257, 1009, 65537):
        for s in (0, 1, 2, (p - 3) // 2):
            n = p ** (s + 2)
            L = p ** (s + 7 if s else 5)
            m = (p - 1) // 2
            r = n * (L + 1 - (p + s * p * m) * m) - 1
            # L/r <= (1 + 1/p**(s+3))/n, including the unweighted case.
            assert L * n * p ** (s + 3) <= r * (p ** (s + 3) + 1)
        if p >= 257:
            s_star = int(((p - 1) * log(2.5) / log(p) - 28) / 5)
            assert 2 <= s_star < (p - 1) / 4 - 1
            assert (5 * s_star + 27) * log(p) < (p - 1) * log(2.5)


def interpolation_check():
    from flint import nmod_mat, nmod_poly

    p, q, degree, precision = 5, 31, 9, 85
    X = nmod_poly([0, 1], q)
    V = nmod_poly([1], q)
    U = nmod_poly([1], q)
    inv_p = pow(p, -1, q)
    for order in range(1, precision):
        F = V**p
        for k in range(1, p + 1):
            term = X ** (p * (k - 1)) * (1 + X * V) ** (p - k)
            F -= (-1) ** (k + 1) * comb(p, k) * inv_p**k * term
        V[order] = -int(F[order]) * inv_p % q
        G = U**p - (1 + 2 * X * V - inv_p * X**p)
        U[order] = -int(G[order]) * inv_p % q
    columns = [(X**k * V**i * U**j).truncate(precision)
               for i in range(p) for j in range(p)
               for k in range(degree + 1 - (p - 1) * i - j)]
    rows = [[int(column[i]) for column in columns] for i in range(precision)]
    r = len(columns) - 1
    initial = nmod_mat(rows[:r], q)
    basis, nullity = initial.nullspace()
    assert nullity >= 1 and nmod_mat(rows, q).rank() == r + 1
    series = sum(int(basis[i, 0]) * columns[i] for i in range(r + 1))
    vanishing = next(i for i in range(precision) if int(series[i]))
    assert vanishing >= r
    print(f"Interpolation columns={r+1}, rank in first {r} rows={initial.rank()}, "
          f"order of the chosen section={vanishing}.")


if __name__ == "__main__":
    for p in (5, 7, 11):
        q, count = local_models(p)
        weights = (2,) if p == 5 else (2, 4)
        sizes = [check_orbits(p, kappa, mu, weights)
                 for kappa, mu in ((p, 1), (1, 1), (1, p))]
        print(f"p={p}, q={q}, local branches={count}, nontrivial orbits={sizes}")
    check_sizes()
    interpolation_check()
    print("Interpolation dimensions and height comparisons passed.")

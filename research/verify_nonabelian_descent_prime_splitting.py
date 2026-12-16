"""Exact checks for SECOND_CASE_NONABELIAN_SPLITTING_AT_DESCENT_PRIMES.md."""

from itertools import combinations, product
from math import comb

from flint import fmpq, fmpz_mod_poly_ctx, fq_default_ctx, nmod_mat
from sympy import isprime, primitive_root


def unit_vectors(p, i):
    g = (p - 1) // 2

    def vector(terms):
        result = {}
        for j, coefficient in terms:
            j %= p
            j = min(j, p - j)
            if j > 1:
                result[j] = result.get(j, 0) + coefficient
        return {j: v for j, v in result.items() if v}

    assert 2 <= i <= g
    return (vector([(i - 1, 1), (i + 1, -1)]),
            vector([(2 * i, 1), (i, -1), (i + 1, -1)]))


def wedge_rank(p):
    pivots = {}
    for i in range(2, (p + 1) // 2):
        a, b = unit_vectors(p, i)
        column = {}
        for j, k in combinations(sorted(a.keys() | b.keys()), 2):
            value = (a.get(j, 0) * b.get(k, 0)
                     - a.get(k, 0) * b.get(j, 0)) % p
            if value:
                column[j, k] = value
        assert column
        while column:
            pivot = min(column)
            value = column[pivot]
            if pivot not in pivots:
                inv = pow(value, -1, p)
                pivots[pivot] = {k: v * inv % p for k, v in column.items()}
                break
            for k, v in pivots[pivot].items():
                reduced = (column.get(k, 0) - value * v) % p
                if reduced:
                    column[k] = reduced
                else:
                    column.pop(k, None)
    return len(pivots)


def eta(xi, j, p, q):
    phase = pow(xi, ((1 - j) * pow(2, -1, p)) % p, q)
    return phase * (1 - pow(xi, j, q)) * pow(1 - xi, -1, q) % q


def symbols(p, q):
    assert isprime(q) and (q - 1) % p == 0
    generator = int(primitive_root(q))
    xi = pow(generator, (q - 1) // p, q)
    lookup = {pow(xi, t, q): t for t in range(p)}

    def symbol(value):
        return lookup[pow(value % q, (q - 1) // p, q)]

    return xi, symbol


def unit_certificate(p, q):
    g = (p - 1) // 2
    xi, symbol = symbols(p, q)
    rows = [[symbol(eta(pow(xi, b, q), j, p, q))
             for j in range(2, g + 1)] for b in range(1, g + 1)]
    return xi, nmod_mat(rows, p).rank(), int(nmod_mat(rows[:-1], p).det())


def check_exponent(p, q, b, expected_spectrum):
    assert isprime(p) and isprime(q)
    e = (q - 1) // p
    spectrum = [k for k in range(2, p - 1, 2)
                if int(fmpq.bernoulli(k).p) % p == 0]
    assert spectrum == expected_spectrum
    assert all(pow(b, k, p) == 1 for k in spectrum)
    assert 2 * b * e < p - 5
    xi, rank, determinant = unit_certificate(p, q)
    assert rank == (p - 3) // 2 and determinant
    first_case = {pow(int(primitive_root(q)), p * k, q) for k in range(e)}
    assert len(first_case) == e and not any((1 - u) % q in first_case for u in first_case)
    assert pow(p, e, q) != 1
    print(f"two cases: p={p}, q={q}, J={spectrum}, b={b}, xi={xi}, "
          f"unit rank={rank}, determinant={determinant}, p^e mod q={pow(p, e, q)}")
    print(f"nonzero pth powers mod {q}: {sorted(first_case)}")


def split_base_example(p, limit):
    g = (p - 1) // 2
    for q in range(1 + 2 * p * p, limit + 1, 2 * p * p):
        if not isprime(q):
            continue
        xi, symbol = symbols(p, q)
        if any(symbol(eta(xi, j, p, q)) for j in range(2, g + 1)):
            continue
        roots = {}
        for value in range(1, q):
            roots.setdefault(pow(value, p, q), value)
        witnesses = []
        for m in range(1, g + 1):
            z = pow(xi, m, q)
            for i in range(2, g + 1):
                c = (z - pow(z, i, q)) * pow(1 - pow(z, i + 1, q), -1, q) % q
                d = eta(z, 2 * i, p, q) * pow(
                    eta(z, i, p, q) * eta(z, i + 1, p, q), -1, q) % q
                assert c == eta(z, i - 1, p, q) * pow(eta(z, i + 1, p, q), -1, q) % q
                assert (1 - c) % q == d and c in roots and d in roots
                x = roots[c]
                table = [symbol(1 - pow(xi, t, q) * x) for t in range(p)]
                assert sum(table) % p == 0
                if len(set(table)) > 1:
                    witnesses.append((m, i, x, table))
                    break
        if len(witnesses) == g:
            return q, xi, witnesses
    raise ValueError("No example in the search interval")


def check_degree_29_example():
    p, ell, f = 59, 137, 29
    assert [k for k in range(2, p - 1, 2) if int(fmpq.bernoulli(k).p) % p == 0] == [44]
    assert unit_certificate(p, 709) == (551, 28, 17)
    assert ell % p != 1 and pow(ell, f, p * p) == 1
    w, rem = divmod(ell**f - 1, p * p)
    assert rem == 0 and w % p
    polynomials = fmpz_mod_poly_ctx(ell)
    factors = polynomials([1] * p).factor()[1]
    modulus = min((a for a, _ in factors), key=lambda a: tuple(map(int, a.coeffs())))
    assert modulus.degree() == f
    field = fq_default_ctx(modulus=modulus)
    z = field.gen()
    roots_of_unity = [z**t for t in range(p)]
    symbol_exponent = p * w
    for j in range(2, (p + 1) // 2):
        phase = ((1 - j) * pow(2, -1, p)) % p
        unit = z**phase * (1 - z**j) / (1 - z)
        assert unit**symbol_exponent == 1
    c = (z - z**2) / (1 - z**3)
    s = c**pow(p, -1, w)
    rho = (z + 2)**w
    assert rho**p == z**23 and c / s**p == z**32
    x = s * (rho**pow(23, -1, p))**32
    assert x**p == c
    table = [roots_of_unity.index((1 - z**t * x)**symbol_exponent) for t in range(p)]
    assert table[:2] == [1, 43] and sum(table) % p == 0
    print(f"irregular p={p}, ell={ell}, residue degree={f}, "
          f"first two symbols={table[:2]}, distinct symbols={len(set(table))}")


def check_phase_counts(p):
    g = (p - 1) // 2
    reflected = excluded = 0
    for prefix in product(range(p), repeat=p - 1):
        table = prefix + ((-sum(prefix)) % p,)
        reflected += any(all((table[(a + t) % p] + table[(a - t) % p] - 2 * table[a]) % p == 0
                             for t in range(1, g + 1)) for a in range(p))
        excluded += all((table[(a + 1) % p] + table[(a - 1) % p] - table[(a + 2) % p]
                         - table[(a - 2) % p]) % p != 0 for a in range(p))
    assert reflected == p * (p**(g + 1) - p**2) + p**2
    expected = sum((-1)**s * comb(p, s) * p**max(p - 3 - s, 0) for s in range(p + 1))
    assert excluded == expected * p**2
    print(f"all zero-sum tables: p={p}, reflection={reflected}/{p**(p-1)}, "
          f"no phase admits the second pair={expected}/{p**(p-3)}")


if __name__ == "__main__":
    for p in (7, 11, 13, 17, 19, 23, 29, 31, 37, 59, 101, 157, 257, 421, 659):
        rank = wedge_rank(p)
        g = (p - 1) // 2
        assert rank == (1 if p == 7 else g - 1)
        print(f"p={p}, wedge rank={rank}, abelian-closure degree exponent="
              f"{(g - 1) * (p - 3) + rank}")
    check_exponent(421, 4211, 12, [240])
    check_exponent(659, 1319, 12, [224])
    check_degree_29_example()
    for p in (5, 7):
        check_phase_counts(p)
    q, xi, witnesses = split_base_example(7, 65000)
    assert q == 60271
    print(f"split base but excluded at every label: p=7, q={q}, xi={xi}")
    for witness in witnesses:
        print(witness)

"""Finite checks of the integral pushforward, its graded symmetries and examples."""

from math import comb

from sympy import Symbol, bernoulli, cyclotomic_poly, isprime, numer, primerange, resultant


def column_rank(columns, prime):
    basis = {}
    for column in columns:
        v = [x % prime for x in column]
        for j, value in enumerate(v):
            if not value:
                continue
            if j not in basis:
                inverse = pow(value, -1, prime)
                basis[j] = [x*inverse % prime for x in v[j:]]
                break
            for k, coefficient in enumerate(basis[j], j):
                v[k] = (v[k]-value*coefficient) % prime
    return len(basis)


def rectangle_columns(p, depth):
    """Draw the four translated edges of a graph cycle in each quotient dessin.

    Each quotient has two vertices and p parallel edges.  Depth j retains
    degrees 1,...,j of its augmentation ideal in F_p[u]/u^p, z=1+u.
    """
    coefficients = [[comb(k, d) % p if k >= d else 0
                     for d in range(1, depth+1)] for k in range(p)]
    for i in range(p):
        for j in range(p):
            column = []
            for m in range(1, p-1):
                h = (i+m*j) % p
                edges = [coefficients[k % p] for k in (h, h+1, h+m, h+m+1)]
                column.extend(a-b-c+d for a, b, c, d in zip(*edges))
            yield column


def symmetric_dimension(p, d, sign):
    """Kernel for the two generating transpositions on binary degree-d forms."""
    columns = []
    for i in range(d+1):
        # The i-th basis element is a**(d-i)*b**i, with c=-a-b.
        flip = [int(k == d-i) - sign*int(k == i) for k in range(d+1)]
        fix_a = [((-1)**i * comb(i, k) if k <= i else 0) - sign*int(k == i)
                 for k in range(d+1)]
        columns.append(flip+fix_a)
    return d+1-column_rank(columns, p)


def check_graph():
    for p in (5, 7, 11, 13, 17):
        n = p-2
        for depth in sorted({1, 2, min(5, n), n, p-1}):
            actual = column_rank(rectangle_columns(p, depth), p)
            expected = sum(max(0, depth-t) for t in range(1, n+1))
            assert actual == expected, (p, depth, actual, expected)
        print(f"p={p}: joint mod-p graph map has rank {actual}.")


def check_forms():
    for p in primerange(11, 150):
        for d in range(min(15, p-2)):
            for sign in (1, -1):
                degree = d if sign == 1 else d-3
                expected = sum((degree-3*j) % 2 == 0 for j in range(degree//3+1))
                assert symmetric_dimension(p, d, sign) == expected
        for m in range(1, p-1):
            a, b, c = 1, m, -1-m
            q, u = a*a+a*b+b*b, a*b*c
            disc = (a-b)*(b-c)*(c-a)
            assert (disc**2 - 4*q**3 + 27*u**2) % p == 0
            assert (disc % p == 0) == (len({v % p for v in (a, b, c)}) != 3)
    print("Two transpositions, invariant dimensions and the depth-eight kernel verified.")


def check_arithmetic():
    for p, weights in ((37, [5]), (59, [15]), (67, [9]), (103, [79])):
        computed = [(1-k) % (p-1) for k in range(2, p-1, 2)
                    if numer(bernoulli(k)) % p == 0]
        assert computed == weights
        sector = {(-1-3*i) % (p-1) for i in range((p-1)//3)}
        if p % 3 == 1:
            assert sector == set(range(2, p-1, 3))
            print(f"p={p}: class weights {weights}, strict upper bound {len(sector & set(weights))}.")
        dim = symmetric_dimension(p, weights[0]-2, 1)
        assert dim == {37: 1, 59: 2, 67: 1, 103: 13}[p]


def check_prime_67():
    import numpy as np
    from numba import njit
    from sympy import GF
    from sympy.polys.matrices import DomainMatrix

    p, ell, z = 67, 186221543, 23226802
    n = (ell-1)//p
    assert isprime(ell) and pow(z, p, ell) == 1 and z != 1
    logs = {pow(z, i, ell): i for i in range(p)}
    weights = (64, 62, 60, 58)
    symbols = [sum(pow(i, -k, p)*logs[pow(1-pow(z, i, ell), n, ell)]
                   for i in range(1, p)) % p for k in weights]
    assert symbols == [0, 0, 0, 3]

    x = Symbol("X")
    primitive = [pow(2, i, p) for i in range(p-1)]
    assert len(set(primitive)) == p-1
    rel = abs(int(resultant(x**33+1, sum(v*x**i for i, v in enumerate(primitive)), x)))
    assert rel == 853513 * 134**32 and 853513 % p == 0 and 853513 % p**2
    tiny_logs = {pow(16, i, 269): i for i in range(p)}
    rows = []
    for i in range(1, 33):
        q = pow(16, i, 269)
        rows.append([tiny_logs[pow(pow(q, 34*(1-a), 269)*(1-pow(q, a, 269))
                                   *pow(1-q, -1, 269), 4, 269)] for a in range(2, 34)])
    assert int(DomainMatrix.from_list(rows, GF(p)).det()) % p == 55
    e_symbol = sum(i*i*tiny_logs[pow(1-pow(16, i, 269), 4, 269)] for i in range(1, p)) % p
    assert e_symbol != 0
    print(f"Relative class number 853513; real unit determinant 55; E symbol at 269 = {e_symbol}.")

    @njit
    def factorials_at(indices, modulus):
        output = np.empty(len(indices), dtype=np.int64)
        last, product = 0, 1
        for i, target in enumerate(indices):
            for j in range(last+1, target+1):
                product = product*j % modulus
            output[i] = product
            last = target
        return output

    # Recover the exact integer counts by Fourier inversion in F_ell.
    indices = [n*k for k in range(p)]
    factorial = dict(zip(indices, map(int, factorials_at(np.array(indices), ell))))
    moments = [ell-2] + [0]*((p-1)//2)
    for k in range((p+1)//2, p):
        a, b = n*k, ell-1-n*k
        binomial = factorial[a]*pow(factorial[b]*factorial[a-b], -1, ell)
        moments.append((-(-1)**b * binomial) % ell)
    counts = [sum(s*pow(z, -d*k, ell) for k, s in enumerate(moments))
              * pow(p, -1, ell) % ell for d in range(p)]
    assert sum(counts) == ell-2

    def moment(a, b):
        if a == b == 0:
            return ell-2
        if not a or not b:
            return -1
        if a+b < p:
            return 0
        j = (p-a)*n
        return -(-1)**j * factorial[b*n]*pow(factorial[j]*factorial[b*n-j], -1, ell) % ell

    assert sum(moment(a, b) for a in range(p) for b in range(p))*pow(p*p, -1, ell) % ell == 42390
    assert moments == [moment(k, k) for k in range(p)]
    inverse_fourier = [[pow(z, -d*k, ell) for k in range(p)] for d in range(p)]
    for m in range(1, p-1):
        sums = [moment(k, m*k % p) for k in range(p)]
        frequencies = [sum(s*u for s, u in zip(sums, row))*pow(p, -1, ell) % ell
                       for row in inverse_fourier]
        assert sum(frequencies) == ell-2
        for i in range(9):
            assert (int(i == 0)+sum(c*comb(k, i) for k, c in enumerate(frequencies) if k >= i)) % p == 0
    print("All 65 Jacobi Frobenius scalars fix the ninth torsion layer.")

    # Second enumeration uses Legendre symbols of 1-4*w with w=5**j.
    @njit
    def direct_counts(modulus, generator, step):
        squares = np.zeros((modulus+7)//8, dtype=np.uint8)
        for i in range(1, (modulus+1)//2):
            r = (i*i) % modulus
            squares[r//8] |= 1 << (r % 8)
        output = np.zeros(p, dtype=np.int64)
        w, d = 1, 0
        for j in range(modulus-1):
            delta = (1-4*w) % modulus
            output[d] += 1 if delta == 0 else 2*((squares[delta//8] >> (delta % 8)) & 1)
            w, d = generator*w % modulus, (d+step) % p
        return output

    assert all(pow(5, (ell-1)//q, ell) != 1 for q in (2, 13, 53, 67, 2017))
    assert 2*13*53*67*2017 == ell-1
    assert counts == list(direct_counts(ell, 5, logs[pow(5, n, ell)]))

    @njit
    def power(base, exponent):
        value = 1
        while exponent:
            if exponent % 2:
                value = value*base % ell
            base = base*base % ell
            exponent //= 2
        return value

    @njit
    def by_logs(step, inverse):
        table = np.empty(ell, dtype=np.uint8)
        table[0] = 255
        w, d = 1, 0
        for j in range(ell-1):
            table[w] = d
            w, d = w*5 % ell, (d+step) % p
        stages = np.zeros(4, dtype=np.int64)
        for t in range(2, ell):
            s = ell+1-t
            if table[t] or table[s]:
                continue
            stages[0] += 1
            for side, target in enumerate((t, s)):
                w = power(target, inverse)
                first, second = 0, 0
                for j in range(1, p):
                    w = w*z % ell
                    d = int(table[(1-w) % ell])
                    first += j*d
                    second += j*j*d
                if first % p:
                    assert side == 0  # f_1(r) f_1(s) is a 67th power
                    break
                if side == 0:
                    stages[1] += 1
                if second % p:
                    break
                stages[2+side] += 1
        return stages

    @njit
    def by_products(inverse, zinv):
        stages = np.zeros(4, dtype=np.int64)
        t, generator = 1, power(5, p)
        for k in range(1, n):
            t = t*generator % ell
            s = ell+1-t
            if power(s, n) != 1:
                continue
            stages[0] += 1
            for side, target in enumerate((t, s)):
                w = power(target, inverse)*zinv % ell
                tail, first, triangular = 1, 1, 1
                for j in range(p-1, 0, -1):
                    tail = tail*(1-w) % ell
                    first = first*tail % ell
                    triangular = triangular*first % ell
                    w = w*zinv % ell
                if power(first, n) != 1:
                    assert side == 0
                    break
                if side == 0:
                    stages[1] += 1
                if power(triangular, n) != 1:
                    break
                stages[2+side] += 1
        return stages

    inverse = pow(p, -1, n)
    assert list(by_logs(logs[pow(5, n, ell)], inverse)) == [42390, 726, 12, 0]
    assert list(by_products(inverse, pow(z, -1, ell))) == [42390, 726, 12, 0]
    print("Both exhaustive entrance algorithms: 42390 -> 726 -> 12 -> 0.")
    digits = [(int(i == 0)+sum(c*comb(k, i) for k, c in enumerate(counts) if k >= i)) % p
              for i in range(10)]
    assert digits[:9] == [0]*9 and digits[9] != 0
    x = Symbol("X")
    group_order = int(resultant(cyclotomic_poly(p, x), 1+sum(c*x**k for k, c in enumerate(counts)), x))
    assert group_order > 0 and group_order % p**9 == 0 and group_order % p**10 != 0
    print(f"p=67, ell={ell}: unit symbols {symbols}, first nonzero Frobenius digit {digits[9]} at 9.")
    print("Prime-to-67 cofactor =", group_order // p**9)
    return group_order // p**9


if __name__ == "__main__":
    check_graph()
    check_forms()
    check_arithmetic()
    check_prime_67()

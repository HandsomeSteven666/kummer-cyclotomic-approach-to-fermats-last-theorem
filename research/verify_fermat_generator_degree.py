"""Exact checks of the cyclotomic reflection and the two 2-adic degree bounds."""

from collections import Counter
from fractions import Fraction
from math import comb, factorial, gcd

from sympy import Matrix, n_order, primerange


def v2(n):
    if not n:
        raise ValueError("valuation of zero")
    return (abs(n) & -abs(n)).bit_length() - 1


def coefficients(p, sign, last):
    value = Fraction(1)
    entries = [value]
    for i in range(last):
        value *= Fraction(sign-i*p, (i+1)*p)
        assert value.denominator % 2
        entries.append(value)
    return entries


def reduce_2adic(number, modulus):
    return number.numerator * pow(number.denominator, -1, modulus) % modulus


def hankel_order(p, sign, size, start):
    total = 0
    for i in range(size):
        total += v2(factorial(i)) - v2(factorial(start+i+size-1))
        total += sum(v2(sign-j*p) for j in range(start+i))
        total += sum(v2(sign+j*p) for j in range(1, size-i))
    return total


def check_binary(count):
    for p in (7, 11, 13, 23, 37):
        for x, y in ((1, 2), (2, -3), (p, 1), (6, 5)):
            assert gcd(x, y) == 1
            shifts = [comb(p, i)*y**i*x**(p-i) for i in range(p)]
            shifts[0] += y**p
            for r in range(1, p):
                columns = [[shifts[(offset-j) % p] for j in range(p)] for offset in (0, r)]
                for h in range(p):
                    for sign in (-1, 1):
                        pairs = [tuple(c[j]-sign*c[(h-j) % p] for c in columns)
                                 for j in range(p)]
                        a, b = pairs[0]
                        diffs = [(x-a, y-b) for x, y in pairs[1:]]
                        u, v = next((pair for pair in diffs if any(pair)), (0, 0))
                        assert any(u*y-v*x for x, y in diffs)
                        count["exact binary reflection ranks"] += 1


def check_mixed_parity(count):
    # Direct cyclic coefficient sums for (8), after the row and column scalings.
    precision = 36
    modulus = 2**precision
    for p in (23, 29, 31, 37, 59, 67):
        expected = hankel_order(p, 1, 3, 3)
        coeff = [reduce_2adic(x, modulus) for x in coefficients(p, 1, precision+10)]
        for ell in range(5):
            middle = (p-ell)//2
            for sign in (-1, 1):
                for r in (2, -2, 4):
                    def entry(i, j):
                        total = 0
                        for index, multiplier in ((-i, 1), (ell+i, -sign),
                                                  (-middle, -1), (ell+middle, sign)):
                            first = (j-index) % p
                            for n in range(first, precision+i+j, p):
                                assert n >= i+j
                                total += multiplier*coeff[n]*pow(r, n-i-j, modulus)
                        return total % modulus
                    matrix = Matrix([[entry(i, j) for j in range(3)] for i in (3, 4, 5)])
                    assert v2(int(matrix.det())) == expected
                    count["mixed-parity local matrices"] += 1


def local_power_table(p, t, modulus, max_power):
    n = p-1
    relation = [0]*(n+1)
    for power in range(n+1):
        for j in range(power+1):
            relation[n-power+j] += comb(power, j)*pow(-t, j, modulus)
    normalize = pow(relation[n], -1, modulus)
    rewrite = [-x*normalize % modulus for x in relation[:n]]
    powers = [[int(i == j) for i in range(n)] for j in range(n)]
    while len(powers) <= max_power:
        previous = powers[-1]
        up = [0]+previous[:-1]
        powers.append([(a+previous[-1]*b) % modulus for a, b in zip(up, rewrite)])
    return powers


def check_odd_coordinate_matrix(p, d, sign, count):
    # t=-1+2^p gives the minimum Fermat depth. Reduce actual powers of w.
    precision = 128
    modulus = 2**precision
    t = 2**p-1
    r = (pow(t, -1, modulus)-t) % modulus
    depth = v2(r)
    assert depth == p+1
    shift = d
    max_power = 2*d+shift+1+precision//depth+1
    powers = local_power_table(p, t, modulus, max_power)
    coeff = [reduce_2adic(x, modulus) for x in coefficients(p, sign, max_power)]
    def entry(row, col):
        k, j = d+shift+1+row, shift+col
        return sum(coeff[m-j]*powers[m][k]*pow(r, m-k, modulus)
                   for m in range(k, max_power+1)) % modulus
    matrix = Matrix([[entry(i, j) for j in range(d+1)] for i in range(d+1)])
    expected = hankel_order(p, sign, d+1, 1)
    assert v2(int(matrix.det(method="domain-ge"))) == expected
    count["odd-coordinate high-degree local matrices"] += 1


def determinant_valuation(matrix, modulus):
    # Eliminate with a pivot of least 2-adic valuation, preserving det up to sign.
    total = 0
    for k in range(len(matrix)):
        val, row, col = min((v2(x), i, j) for i in range(k, len(matrix))
                            for j in range(k, len(matrix)) if (x := matrix[i][j]))
        matrix[k], matrix[row] = matrix[row], matrix[k]
        for entries in matrix:
            entries[k], entries[col] = entries[col], entries[k]
        inverse = pow(matrix[k][k] >> val, -1, modulus)
        for i in range(k+1, len(matrix)):
            factor = ((matrix[i][k] >> val)*inverse) % modulus
            for j in range(k+1, len(matrix)):
                matrix[i][j] = (matrix[i][j]-factor*matrix[k][j]) % modulus
        total += val
    assert 2**total < modulus
    return total


def check_optimal_degree(p, sign, expected_max, count):
    precision = max(96, p+24)
    modulus = 2**precision
    n, d, t = p-1, (p-3)//2, 2**p-1
    r = (pow(t, -1, modulus)-t) % modulus
    point = pow(t, -1, modulus)
    depth = v2(r)
    cutoff = (precision-1)//depth
    powers = local_power_table(p, t, modulus, n+cutoff)
    coeff = [reduce_2adic(x, modulus) for x in coefficients(p, sign, n+cutoff)]
    jets = [[comb(i, h)*pow(point, i-h, modulus) % modulus if i >= h else 0
             for i in range(n)] for h in range(d)]
    actual_orders = []
    for shift in range(d+1):
        rows = [[] for _ in range(d+1)]
        for j in range(d+1):
            leading_power = max(j-shift+1, 0)
            for h in range(shift):
                val = 0
                for m in range(max(0, cutoff-leading_power+1)):
                    jet = sum(a*b for a, b in zip(jets[h], powers[shift+j+m]))
                    val += coeff[m]*pow(r, m+leading_power, modulus)*jet
                rows[h].append(val % modulus)
            offset = max(shift-1-j, 0)
            for row_index, i in enumerate(range(d+shift+1, 2*d+2), shift):
                val = sum(coeff[i+k-shift-j]*pow(r, k+offset, modulus)*powers[i+k][i]
                          for k in range(max(0, cutoff-offset+1)))
                rows[row_index].append(val % modulus)
        order = determinant_valuation(rows, modulus)
        assert order == hankel_order(p, sign, d+1-shift, 1)
        actual_orders.append(order)
        count["optimal-degree local matrices with Taylor conditions"] += 1
    assert max(actual_orders) == expected_max < depth


def check_bounds(count):
    margins = [(3*(p-10)-hankel_order(p, 1, 5, 1),
                (p-4)//2-5-hankel_order(p, 1, 3, 3)) for p in primerange(23, 256)]
    assert tuple(map(min, zip(*margins))) == (37, 1)
    count["primes in universal quadratic bound"] = len(margins)
    for p, d, residue, expected, peak in ((37, 11, 38, 2, 5), (59, 18, 473, 18, 48),
                                          (67, 21, 671, 4, 22)):
        assert n_order(2, p) == p-1 and pow(2, p-1, p*p) == residue
        for sign in (-1, 1):
            assert hankel_order(p, sign, d+1, 1) == expected < (p+1)*(p-3*d-2)
            check_odd_coordinate_matrix(p, d, sign, count)
            check_optimal_degree(p, sign, peak, count)
    assert n_order(2, 103) == 51 and pow(2, 102, 103**2) == 6078
    for sign in (-1, 1):
        check_optimal_degree(103, sign, 16, count)
    for p in (7, 19, 37, 59):
        for sign in (-1, 1):
            coeff = coefficients(p, sign, 14)
            for size in range(1, 6):
                for start in (1, 3):
                    determinant = Fraction(Matrix(size, size, lambda i, j: coeff[start+i+j]).det())
                    assert v2(determinant.numerator)-v2(determinant.denominator) == hankel_order(p, sign, size, start)
                    count["exact rational Hankel determinants"] += 1


def check_canonical_branch(p, count):
    # Compute U, its p-th root, and the normalized null vector in the full
    # cyclotomic algebra, including at primes where this algebra splits.
    s = 2**p
    modulus = 2**(2*p+7)
    one = [1]+[0]*(p-1)
    inv_p = pow(p, -1, modulus)
    def canonical(values):
        return [(x-values[-1]) % modulus for x in values]
    def multiply(a, b):
        values = [0]*p
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                values[(i+j) % p] += x*y
        return canonical(values)
    def add_scaled(a, scale, b):
        return canonical([x+scale*y for x, y in zip(a, b)])
    def shift(a, j):
        return [a[(i-j) % p] for i in range(p)]
    inverse = canonical([i*inv_p for i in range(p)])
    delta = add_scaled(inverse, 1, shift(inverse, 1))
    # delta = (1+z)/(z-1); U+1 = S*delta/(1+S/(z-1)).
    u_plus_one = [0]*p
    term = [s*x for x in delta]
    for _ in range((2*p+6)//p+1):
        u_plus_one = add_scaled(u_plus_one, 1, term)
        term = [-s*x for x in multiply(term, inverse)]
    theta = [0]*p
    term = one
    for j, cj in enumerate(coefficients(p, 1, (2*p+6)//p)):
        theta = add_scaled(theta, -(-1)**j*reduce_2adic(cj, modulus), term)
        term = multiply(term, u_plus_one)
    power = one
    for _ in range(p):
        power = multiply(power, theta)
    assert power == add_scaled(u_plus_one, -1, one)
    n = (p-1)//2
    def column(j):
        v = add_scaled(shift(one, j), -1, shift(theta, -j))
        return [(v[i]-v[0]) % modulus for i in range(1, n+1)]
    columns = [column(j) for j in range(n+1)]
    rows = [[columns[j][i] for j in range(1, n+1)]+[-columns[0][i]] for i in range(n)]
    for j in range(n):
        pivot = pow(rows[j][j], -1, modulus)
        rows[j] = [v*pivot % modulus for v in rows[j]]
        for i in range(n):
            if i != j:
                factor = rows[i][j]
                rows[i] = [(a-factor*b) % modulus for a, b in zip(rows[i], rows[j])]
    g = [1]+[row[-1] for row in rows]+[0]*n
    assert multiply(theta, [g[-i % p] for i in range(p)]) == canonical(g)
    assert all((g[j]-2-(2*j-1)*s*inv_p) % (s*s) == 0 for j in range(1, n+1))
    count["canonical root and first derivatives in the full local algebra"] += 1


if __name__ == "__main__":
    count = Counter()
    check_binary(count)
    check_mixed_parity(count)
    check_bounds(count)
    for p in (5, 7, 11, 23, 31, 37, 59, 67, 103):
        check_canonical_branch(p, count)
    for label, total in count.items():
        print(f"{label}: {total}")

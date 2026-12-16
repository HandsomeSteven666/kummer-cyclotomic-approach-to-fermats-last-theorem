"""Exact finite checks of reflected rows, cumulant products, and difference primes."""

from collections import Counter
from math import comb

from flint import fmpz, nmod_poly, nmod_mat
from sympy import bernoulli, primerange

from verify_fermat_difference_norm_artin import wild_table
from verify_fermat_joint_jacobi_weights import missing_weights


def cumulants(p, t):
    coefficients = [0, 1]
    values = [0]
    for _ in range(1, p - 1):
        values.append(sum(c * pow(t, i, p) for i, c in enumerate(coefficients)) % p)
        derivative = [i * c for i, c in enumerate(coefficients)]
        coefficients = [(a - b) % p for a, b in zip(derivative + [0], [0] + derivative)]
    return values


def verify_first_case_transform():
    entries = exchanges = 0
    for p in (5, 7, 11, 13):
        tables = {x: wild_table(p, x) for x in range(1, p - 1)}
        for x, table in tables.items():
            inverse = pow(x, -1, p)
            a, b = cumulants(p, 1 + x), cumulants(p, 1 + inverse)
            if x != 1:
                d = cumulants(p, pow(1 - x, -1, p))
                for s in range(1, p):
                    value = sum((-1)**m * b[m] * d[p-m] * pow(s, m, p) for m in range(2, p-1))
                    assert value % p == table[s]
                    entries += 1
            for s in range(1, p - 1):
                value = sum((-1)**(m+1) * a[m] * b[p-m] * pow(-s, m, p) * pow(-1-s, p-m, p)
                            for m in range(2, p - 1))
                assert (value - tables[inverse][s] - table[-1-s]) % p == 0
                exchanges += 1
    print("First-case coefficient and exchange comparisons:", entries, exchanges)


def scan_difference_primes(limit):
    totals = Counter()
    for p in primerange(37, 1 + int(fmpz(limit).root(3))):
        if p**3 + 2*p*p + 1 > limit:
            break
        step = 2*p*p
        for k in range((p + 3)//2, (limit - 1)//step + 1):
            q = step*k + 1
            if not fmpz(q).is_prime():
                continue
            totals["prime"] += 1
            m = 2*k*p
            if pow(2, m, q) != 1:
                continue
            totals["two"] += 1
            h = 3
            while pow(h, m, q) == 1:
                h += 1
            z = pow(h, m, q)
            assert z != 1 and pow(z, p, q) == 1
            for j in range(1, (p + 1)//2):
                if pow(1 + pow(z, j, q), m, q) != 1:
                    totals[j] += 1
                    break
            else:
                raise AssertionError(("surviving prime", p, q))
    assert totals == {"prime": 2825544, "two": 45255, 1: 44342, 2: 894, 3: 19}
    print("Second-case difference primes:", dict(totals))


def check_degree_bound():
    records = {}
    for p in [*primerange(5, 1000), 1093, 3511, 16843]:
        inv_factorial = [1] * (p - 1)  # (p-2)! = 1 by Wilson's theorem.
        for i in range(p - 2, 0, -1):
            inv_factorial[i - 1] = i * inv_factorial[i] % p
        z = nmod_poly([0, 1], p)
        exponential = nmod_poly(inv_factorial, p)
        y = 1 + (2*exponential - 1).inverse_series_trunc(p - 1)
        quotient = (pow(2, p - 1, p*p) - 1)//p
        r = ((quotient + z) * y).truncate(p - 1)
        assert not (r*r + (quotient+z)*r.derivative() - (1+quotient+z)*r).truncate(p-2)
        assert (p-1)//2 <= r.degree() <= p-3
        if p in (37, 59, 157, 1093, 3511, 16843):
            records[p] = r.degree()
    assert records == {37: 34, 59: 56, 157: 154, 1093: 1090, 3511: 3508, 16843: 16839}
    print("Highest local degree witnesses:", records)


def verify_spectra():
    determinants = {}
    doubling = []
    for p in primerange(37, 10000):
        odd = set(missing_weights(p))
        even = {p - m for m in odd}
        doubling.extend((p, n) for n in odd if pow(2, n, p) == 1 or n + 1 in even)
        if (3 not in odd and all(n-1 not in odd and n+1 not in odd for n in even)
                and all(n-2 not in odd for n in odd)):
            continue
        columns = sorted(even | odd)
        rows = [j for j in range(3, p-1, 2) if j not in odd][:len(columns)]
        matrix = [[(-1)**(m-j) * comb(m, j) % p if j <= m else 0 for m in columns] for j in rows]
        determinants[p] = int(nmod_mat(matrix, p).det())
    assert determinants == {491: 284, 587: 403} and doubling == [(631, 405)]
    p, n = doubling[0]
    N = n + 1
    coefficients = []
    for k in range(N+1):
        # The two standard B_1 conventions differ in sign.
        b = bernoulli(N-k, 0)
        coefficients.append(comb(N, k) * int(b.p) * pow(int(b.q) * 2**k, -1, p) % p)
    coefficients[n] = (coefficients[n] + N * pow(2, -1, p)) % p
    v = nmod_poly(coefficients, p)
    for x in range(p):
        assert v(x) == v(-x)
        assert (int(v(2*x+2) - v(x+1) - v(x)) - N * pow(2, -1, p) * pow(x, n, p)) % p == 0
    assert v[N] and pow(2, N, p) != 1
    print("Exceptional minors and formal doubling row:", determinants, doubling)


if __name__ == "__main__":
    verify_first_case_transform()
    check_degree_bound()
    verify_spectra()
    scan_difference_primes(10**10)

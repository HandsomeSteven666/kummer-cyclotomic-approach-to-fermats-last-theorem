"""Construct the corank-weighted mixed certificates in small denominators."""
from itertools import permutations
from math import gcd

from flint import fmpz_poly, nmod_mat
from verify_full_pollaczek_specialization import PRIMES, exponents


T = fmpz_poly([0, 1])
ONE = T**0


def determinant(rows):
    h = len(rows)
    result = 0*T
    for sigma in permutations(range(h)):
        sign = (-1)**sum(sigma[i] > sigma[j] for i in range(h) for j in range(i+1, h))
        term = ONE*sign
        for i, j in enumerate(sigma):
            term *= rows[i][j]
        result += term
    return result


def mixed_rows(n, units):
    for b in units:
        for numerator, denominator in ((T,ONE), (ONE,T), (1-T,ONE),
                                       (ONE,1-T), (-T,1-T), (T-1,T)):
            row = []
            for j in units:
                s = (j*pow(b, -1, n)) % n
                alpha = b + (j-b*s)//n
                row.append(T**alpha * numerator**s * denominator**(n-s))
            yield row


def select_rows(ordinary, mixed, factor):
    # Fraction-free Gaussian elimination in Q[T]/factor.
    pivots = {}
    indices = []
    for index, row in enumerate(ordinary + mixed):
        v = [a % factor for a in row]
        for k in sorted(pivots):
            if v[k]:
                basis = pivots[k]
                v = [(basis[k]*a-v[k]*b) % factor for a,b in zip(v, basis)]
        pivot = next((j for j, a in enumerate(v) if a), None)
        if pivot is not None:
            pivots[pivot] = v
            indices.append(index)
        if len(indices) == len(v):
            break
    assert len(indices) == len(ordinary[0])
    return indices


def analyze(n):
    units = [s for s in range(1, n) if gcd(s,n) == 1]
    h = len(units)
    ordinary = [[T**a for a in row] for row in exponents(n)]
    mixed = list(mixed_rows(n, units))
    all_rows = ordinary + mixed
    tail = determinant(ordinary[-h:])
    if tail.leading_coefficient() == -1:
        tail = -tail
    assert tail.leading_coefficient() == 1 and abs(tail[0]) == 1
    factors = tail.factor()[1]
    certificate, budget, defects = 1, 0, []
    for f, multiplicity in factors:
        if f in (T-1, T*T-T+1):
            continue
        indices = select_rows(ordinary, mixed, f)
        defect = sum(i >= len(ordinary) for i in indices)
        assert defect <= multiplicity
        budget += f.degree()*defect
        defects.append((f.degree(), multiplicity, defect))
        minor = determinant([all_rows[i] for i in indices])
        resultant = abs(int(f.resultant(minor)))
        assert resultant > 0
        certificate *= resultant
    assert budget <= tail.degree()
    assert (budget, int(tail.degree()), certificate) == {
        4:(1,6,18), 5:(1,18,85386312), 6:(3,12,40500),
        8:(2,36,1206632911091092152885000)
    }[n]
    for p in PRIMES:
        for t in range(2, p):
            if (t*t-t+1) % p == 0 or int(tail(t)) % p:
                continue
            matrix = nmod_mat([[int(a(t)) % p for a in row] for row in all_rows], p)
            if matrix.rank() < h:
                assert certificate % (p**(h-matrix.rank())) == 0
    print(f"n={n} factors (degree, multiplicity, ordinary corank)={defects}; "
          f"mixed-row budget {budget}/{tail.degree()}, certificate {certificate}", flush=True)


if __name__ == "__main__":
    for denominator in (4, 5, 6, 8):
        analyze(denominator)

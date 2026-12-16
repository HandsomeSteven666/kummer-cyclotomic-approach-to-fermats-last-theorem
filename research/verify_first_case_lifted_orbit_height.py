"""Small exact cyclotomic minors and their projective specialization."""

from math import gcd
from flint import fmpz_poly
from verify_first_case_corank_weighted_mixed_specialization import determinant, select_rows


Z = fmpz_poly([0, 1])
ONE = Z**0


def orbit_pairs(a, b):
    return ((a, b), (b, a), (b-a, b), (b, b-a), (-a, b-a), (a-b, a))


def rows(n, pair, modulus, prime, root):
    a, b = pair
    units = [j for j in range(1, n) if gcd(j, n) == 1]
    ordinary, mixed = [], []
    t = int(a(root)) * pow(int(b(root)), -1, prime) % prime
    for m in units + [n + v for v in units]:
        row = []
        for j in units:
            s = j * pow(m, -1, n) % n
            alpha = m + (j - m*s) // n
            entry = a**alpha * b**(2*n-alpha) % modulus
            assert int(entry(root)) % prime == pow(t, alpha, prime) * pow(int(b(root)), 2*n, prime) % prime
            row.append(entry)
        ordinary.append(row)
        if m >= n:
            continue
        for u, v in orbit_pairs(a, b):
            row = []
            ratio = int(u(root)) * pow(int(v(root)), -1, prime) % prime
            scale = pow(int(b(root) * v(root)), n, prime)
            for j in units:
                s = j * pow(m, -1, n) % n
                alpha = m + (j - m*s) // n
                entry = a**alpha * b**(n-alpha) * u**s * v**(n-s) % modulus
                assert int(entry(root)) % prime == scale * pow(t, alpha, prime) * pow(ratio, s, prime) % prime
                row.append(entry)
            mixed.append(row)
    return ordinary, mixed


def monomial_relations():
    prime, t = 41, 7
    number = 0
    for a in range(-5, 6):
        for b in range(-5, 6):
            size = abs(a) + abs(b)
            if not 1 <= size <= 5:
                continue
            value = pow(t, a, prime) * pow(1-t, b, prime) % prime
            order = next(d for d in range(1, prime) if pow(value, d, prime) == 1)
            phi = fmpz_poly.cyclotomic(order)
            num = Z**max(a, 0) * (1-Z)**max(b, 0)
            den = Z**max(-a, 0) * (1-Z)**max(-b, 0)
            poly = sum((phi[j] * num**j * den**(phi.degree()-j)
                        for j in range(phi.degree()+1)), 0*Z)
            assert int(poly(t)) % prime == 0 and poly.content() == 1
            assert 1 <= poly.degree() <= size * phi.degree()
            assert sum(abs(c) for c in poly) <= 2**((size+1) * phi.degree())
            number += 1
    assert number == 60
    print(f"{number} signed monomials checked over F_{prime}")


def verify():
    prime = 241
    for d in (10, 12):
        modulus = fmpz_poly.cyclotomic(d)
        degree = modulus.degree()
        root = next(x for x in range(2, prime) if int(modulus(x)) % prime == 0)
        assert pow(root, d, prime) == 1
        for n in (4, 5, 8):
            h = sum(gcd(j, n) == 1 for j in range(1, n))
            norms = []
            for i, pair in enumerate(orbit_pairs(Z, ONE)):
                ordinary, mixed = rows(n, pair, modulus, prime, root)
                first, second = (mixed, ordinary) if i % 2 == 0 else (ordinary, mixed)
                selected = select_rows(first, second, modulus)
                minor = determinant([(first + second)[j] for j in selected]) % modulus
                norm = abs(int(modulus.resultant(minor)))
                assert 0 < norm <= h**(degree*h//2) * 2**(degree*2*n*h)
                norms.append(norm)
            print(f"D={d}, n={n}, nonzero norms={len(norms)}, max norm={max(norms)}")
    monomial_relations()


if __name__ == "__main__":
    verify()

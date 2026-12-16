"""Check the central derivative at every marked pole and the double-root density."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, isqrt, prod


def is_prime(q):
    return q >= 2 and all(q % d for d in range(2, isqrt(q) + 1))


def residues(p, q):
    n = (q - 1) // p
    assert (q - 1) % p == 0 and is_prime(q)
    z = next(pow(t, n, q) for t in range(2, q) if pow(t, n, q) != 1)
    roots = [pow(z, i, q) for i in range(p)]
    logs = {root: i for i, root in enumerate(roots)}

    def symbol(x):
        return logs[pow(x, n, q)]

    values = [None] + [symbol(1 - root) for root in roots[1:]]
    return z, roots, symbol, values


def classify(p, q, full_check=False):
    z, roots, symbol, values = residues(p, q)
    barlow, derivative, conjugate_values = [], [], {}
    for j in range(1, p):
        if (symbol(p) + values[j]) % p == 0:
            barlow.append(j)
        # Shift the indices in U_1; the last term is lambda^(p-1)/p.
        unit = sum(pow(i, -1, p) * (values[(i-1)*j % p] - values[i*j % p])
                   for i in range(2, p)) + (p-1)*values[j] - symbol(p)
        conjugate_values[j] = unit % p
        if unit % p == 0:
            derivative.append(j)
        if full_check:
            value = pow(z, -1, q)
            for k in range(1, p):
                base = roots[j] * pow(p, -1, q) if j == k else roots[j] - roots[k]
                value = value * pow(base, (-2*pow(k, -1, p)) % p, q) % q
            assert (j*symbol(value) + 2*unit) % p == 0
    if (q-1) % (p*p) == 0 and full_check:
        coefficients = {k: -sum(values[i]*pow(i, -k, p) for i in range(1, p)) % p
                        for k in range(2, p-1, 2)}
        for j in range(1, p):
            value = sum(c*pow(j, k, p) for k, c in coefficients.items()) % p
            slope = sum(k*c*pow(j, k-1, p) for k, c in coefficients.items()) % p
            assert value == (values[j] + symbol(p)) % p
            assert j*slope % p == conjugate_values[j]
    return z, barlow, derivative, sorted(set(barlow) & set(derivative))


def check_polynomial_counts():
    p = 11
    g = (p-1)//2
    squares = sorted({j*j % p for j in range(1, p)})
    histogram = Counter()
    for coeffs in product(range(p), repeat=g-1):
        count = 0
        for y in squares:
            val = sum(c*pow(y, k, p) for k, c in enumerate(coeffs)) % p
            slope = sum(k*c*pow(y, k-1, p) for k, c in enumerate(coeffs) if k) % p
            count += val == 0 and slope == 0
        histogram[count] += 1
    prob = sum((-1)**(k+1)*comb(g, k)*Fraction(1, p**min(2*k, g-1))
               for k in range(1, g+1))
    assert prob == 1 - Fraction(histogram[0], p**(g-1))
    assert histogram == {0: 14040, 1: 600, 5: 1}
    print(f"p={p}, full polynomial histogram={dict(sorted(histogram.items()))}, "
          f"accepted fraction={prob}")


def check_local_triple(p, q, z, j):
    # a^p+b^p+c^p=0, b=1, c=q to precision q^3; Hensel lifts all three units.
    modulus = q**3
    root = pow(z, q*q, modulus)
    a, b, c = -pow(root, j, modulus), 1, q
    assert (pow(a, p, modulus) + 1 + pow(q, p, modulus)) % modulus == 0
    for x in (a+c, b+c, p*(a+b)):
        assert x % q and pow(x, (q-1)//p, q) == 1
    assert pow(-a, p, q) == 1 and -a % q != 1


def valuation(x, ell):
    assert x
    exponent = 0
    while x % ell == 0:
        x //= ell
        exponent += 1
    return exponent


def central_quotient(p, s, a, modulus):
    # The divided polynomial even when s is zero modulo the modulus.
    return sum(comb(p, k) * (-a)**(p-k) * pow(s, k-1, modulus)
               for k in range(1, p+1)) * pow(p, -1, modulus) % modulus


def check_second_prime():
    total = 0
    for p, ell in ((5, 2), (7, 2), (7, 3), (11, 3), (13, 5),
                   (17, 2), (19, 3), (31, 3), (41, 5)):
        depth = valuation(p-1, ell) + (2 if ell == 2 else 1)
        modulus = ell**depth
        for a, b in product(range(modulus), repeat=2):
            if a % ell == 0 and b % ell == 0:
                continue
            s = a+b
            if s % ell == 0:
                if s % modulus:
                    continue  # In the high branch the full modulus divides s.
                expected = 1
            elif a % ell and b % ell:
                expected = pow(p, -1, modulus)
            else:
                unit = b if a % ell == 0 else a
                expected = unit * pow(p*s, -1, modulus) % modulus
            assert central_quotient(p, s, a, modulus) == expected
            total += 1

    for p, ell, q, root in ((7, 3, 331339, 195851), (11, 3, 2663, 2521)):
        z, _, _, both = classify(p, q, full_check=True)
        assert z == root and both
        check_local_triple(p, q, z, both[0])
        modulus = ell**7
        units = [x for x in range(modulus) if x % ell]
        a = next(x for x in units if pow(x, p-1, modulus) == p*pow(q, p, modulus) % modulus)
        n = next(x for x in units if pow(x, p, modulus) == 2*p*a % modulus)
        c = -n*q
        assert (2*pow(a, p, modulus)+pow(c, p, modulus)) % modulus == 0
        assert any(pow(x, p, modulus) == (a+c) % modulus for x in units)
        assert central_quotient(p, 2*a, a, modulus) == pow(q, p, modulus)
        if p == 7:
            assert both == list(range(1, 7)) and q % 9 == 4
            assert valuation(q*q-1, 3) == valuation(p-1, 3) == 1
        else:
            assert both == [2, 9] and q % 3 == 2
        print(f"p={p}, q={q}: local unit witness mod {modulus}, "
              f"(a,b,c,n)={(a, a, c % modulus, n)}")

    for p, ell, R, d in ((7, 3, 331339**3, 2), (11, 3, 2663**2, 1),
                         (7, 2, 331339**2, 2)):
        modulus = ell**8
        n = ell**d
        s = pow(n, p, modulus)*pow(p, -1, modulus) % modulus
        c = -n*R
        units = [x for x in range(modulus) if x % ell]
        a = next(x for x in units if central_quotient(p, s, x, modulus) == pow(R, p, modulus))
        b = (s-a) % modulus
        assert (pow(a, p, modulus)+pow(b, p, modulus)+pow(c, p, modulus)) % modulus == 0
        assert b % ell and valuation(c, ell) == d and n**p % modulus == p*s % modulus
        pth_powers = {pow(x, p, modulus) for x in units}
        assert (a+c) % modulus in pth_powers and (b+c) % modulus in pth_powers
    print(f"second-prime table: {total} primitive residue pairs and three high local lifts.")


def main():
    check_polynomial_counts()
    check_second_prime()
    cases = [(5, 101), (7, 491), (11, 727), (13, 677), (59, 1181)]
    for p, q in cases:
        classify(p, q, full_check=True)
    for p in (11, 59):
        found = {}
        for k in range(2, 12000, 2):
            q = 1+k*p*p
            if not is_prime(q):
                continue
            z, barlow, derivative, both = classify(p, q)
            kind = "one" if len(both) == 2 else "derivative_only" if derivative and not both else None
            if kind and kind not in found:
                classify(p, q, full_check=True)
                if both:
                    check_local_triple(p, q, z, both[0])
                found[kind] = q, z, barlow, derivative, both
            if len(found) == 2:
                break
        assert len(found) == 2, (p, found)
        print(f"p={p}; (q,z,Barlow,derivative,both)={found}")
    # On a completely split small example all differences lie in a single coset.
    p, q = 5, 1151
    z, roots, symbol, _ = residues(p, q)
    assert (q-1) % (p*p) == 0 and symbol(p) != 0
    colours = {symbol(x-y) for x in roots for y in roots if x != y}
    assert colours == {(-symbol(p)) % p} and q >= p*p*(p-1)+1
    assert prod(pow(1-roots[i], (q-1)//p, q) for i in range(1, p)) % q == pow(p, (q-1)//p, q)
    print("q=1151: all 20 ordered nonzero differences have the same nontrivial class.")


if __name__ == "__main__":
    main()

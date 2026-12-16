"""Finite-field checks of the pair-of-fields thresholds and the signed reciprocity sum."""

from itertools import product
from fractions import Fraction
from math import gcd

from flint import fmpz
from sympy import isprime, primitive_root


def valuation(n, p):
    assert n
    count = 0
    while n % p == 0:
        count += 1
        n //= p
    return count


def local_norm_orders():
    checked = 0
    for p, q in ((5, 31), (5, 151), (5, 751), (7, 43), (7, 883)):
        h = valuation(q-1, p)
        generator = int(primitive_root(q))
        for e, k in product(range(3), repeat=2):
            for delta in range(min(h, e+1)+1):
                unit = pow(generator, (q-1)//p**delta, q)
                ratio = pow(unit, p**e, q)
                weight = p**k
                for n in range(1, 6):
                    root_order = p**max(0, n-1-e)
                    ramification = p**max(0, n-k)
                    for s in (1, p, p**2):
                        size = q**(weight*s)-1
                        root_exists = pow(unit, size//gcd(root_order, size), q) == 1
                        threshold = k+h+e+1-delta
                        assert root_exists == (not delta or valuation(s, p)+threshold >= n)
                        checked += 1
                    for u in (1, 2, p):
                        unit_norm = pow(ratio, u*((q-1)//gcd(ramification, q-1)), q) == 1
                        assert unit_norm == (delta <= e or n < k+h or u % p == 0)
                        checked += 1
    return checked


def phi(p, a, b):
    return (a**p-b**p)//(a-b)


def roots_log(zeta, element, p, q):
    powers = {pow(zeta, j, q): j for j in range(p)}
    return powers[element % q]


def character(zeta, element, p, q):
    return roots_log(zeta, pow(element, (q-1)//p, q), p, q)


def conductor_value(p, x, zeta, q):
    # The prime ideal (x-zeta_p) has norm Phi_p(x,1), a prime in these checks.
    # Project it and the correcting real cyclotomic unit to weight two.
    first = 1
    correction = 1
    for a in range(1, p):
        coef = pow((p-1)*a*a, -1, p)
        first = first*pow(x-pow(zeta, a, q), coef, q) % q
        half = a*pow(2, -1, p) % p
        trace = (pow(zeta, half, q)+pow(zeta, -half, q)) % q
        correction = correction*pow(trace, (p-1)*coef, q) % q
    # The two leading local logarithm coefficients are -x/(2(x-1)^2), (p-1)/8.
    exponent = 4*x*pow((x-1)**2*(p-1), -1, p) % p
    return first*pow(correction, exponent, q) % q


def signed_reciprocity():
    checked = nonzero = 0
    sample = None
    for p, x in ((5, 2), (5, -2), (5, -3), (7, 2), (7, -2)):
        ell = phi(p, x, 1)
        assert isprime(ell) and (x-1) % p != 0
        two_symbol = character(x, 2, p, ell)
        for a in range(1, 13):
            for b in range(-60, 61):
                if not b or abs(b) == a or (a-b) % 2 == 0 or gcd(a, b) != 1:
                    continue
                if a*b % ell == 0:
                    continue
                t = b*pow(a, -1, ell) % ell
                if pow(t, p, ell) != 1:
                    continue
                at_source = roots_log(x, t, p, ell)*two_symbol % p
                G = 1
                for j in range(p):
                    G = G*pow(1+pow(x, j, ell)*t, j, ell) % ell
                assert character(x, G, p, ell) == -at_source % p
                total = 0
                detected = []
                for factor, multiplicity in fmpz(phi(p, a, -b)).factor():
                    q, w = int(factor), int(multiplicity)
                    if q == p:
                        continue
                    zeta = -b*pow(a, -1, q) % q
                    assert zeta != 1 and pow(zeta, p, q) == 1
                    beta = conductor_value(p, x, zeta, q)
                    term = character(zeta, beta, p, q)*w % p
                    total += term
                    if term:
                        detected.append(q)
                assert (p-1)*total % p == at_source
                checked += 1
                if at_source:
                    assert detected
                    nonzero += 1
                    if (p, x, a, b) == (5, 2, 1, 2):
                        sample = (ell, phi(p, a, -b), detected)
    assert sample and nonzero
    return checked, nonzero, sample


def external_rows(p, s, a, b, conductors):
    primitive_factor = phi(s, a**p, b**p)//phi(s, a, b)
    totals = [0 for _ in conductors]
    rows = []
    for raw_q, raw_w in fmpz(primitive_factor).factor():
        q, w = int(raw_q), int(raw_w)
        if q == p:
            continue
        t = b*pow(a, -1, q) % q
        zeta = pow(t, s, q)
        assert pow(t, p*s, q) == 1 and pow(t, p, q) != 1 and zeta != 1
        label = pow(s, -1, p)
        row = [character(zeta, conductor_value(p, x, zeta, q), p, q) for x in conductors]
        rows.append((q, w, row))
        totals = [(acc+value*label*w) % p for acc, value in zip(totals, row)]
    for x, total in zip(conductors, totals):
        ell = phi(p, x, 1)
        t = b*pow(a, -1, ell) % ell
        label = roots_log(x, t, p, ell)
        assert (p-1)*total % p == label*character(x, s, p, ell) % p
    return rows


def two_conductors():
    p = 5
    conductors = (2, -2)  # Their primes are 31 and 11.
    types = (2, 3)
    # The rational parameter has a nonzero phase at both input primes.
    tables = [external_rows(p, s, 1, 64, conductors) for s in types]
    witnesses = [(q, r) for q, v, a in tables[0] for r, w, b in tables[1]
                 if v*w*(a[0]*b[1]-a[1]*b[0]) % p]
    assert witnesses
    for t in (Fraction(64), Fraction(1, 64)):
        power = t**p
        H = 1-(1+power)*(1+power+power**2)/6
        assert H == (1-power)*(power**2+3*power+5)/6
        assert (valuation(H.numerator, 2)-valuation(H.denominator, 2)) % p == p-1
        for source in (11, 31):
            assert valuation(H.numerator, source) == valuation((1-power).numerator, source)
        for q, r in witnesses:
            for prime in (q, r):
                assert (H.numerator-H.denominator) % prime == 0
                assert H.denominator % prime
    checks = 0
    for p, x in ((5, 2), (5, -2), (7, -2)):
        q = phi(p, x, 1)
        for a, b in product(range(1, 6), range(-35, 36)):
            if gcd(a, b) != 1 or not b or a == abs(b) or a % 2 == b % 2 or a*b % q == 0:
                continue
            if pow(b*pow(a, -1, q) % q, p, q) != 1:
                continue
            for s in types:
                external_rows(p, s, a, b, (x,))
                checks += 1
    return checks, witnesses


if __name__ == "__main__":
    print("Normalized pair, local norm orders:", local_norm_orders())
    print("Signed sums, nonzero source symbols, explicit conductor example:", signed_reciprocity())
    print("Primitive sign and third-root sums, and joint witnesses for t=64:", two_conductors())

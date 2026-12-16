"""Exact checks for the real cyclotomic unit and original factor manuscript."""

from itertools import combinations_with_replacement
from math import gcd, lcm

import sympy as sp
from flint import fmpz, fmpz_poly as Poly


X, T = sp.symbols("X T")
CONDUCTORS = (5, 7, 9, 12, 15, 20, 24, 30)
ORDERS = (1, 4, 5, 6, 12)
QUARTICS = {
    15: T**4-T**3-4*T**2+4*T+1,
    20: T**4-5*T**2+5,
    24: T**4-4*T**2+1,
    30: T**4+T**3-4*T**2-4*T+1,
}
DIAGONAL = {
    5: {11}, 7: {2, 43}, 9: {3, 19}, 12: {2, 13},
    15: {2, 5, 31, 331}, 20: {5, 41, 61},
    24: {2, 3, 5, 7, 241}, 30: {2, 31, 151},
}
POLES = {
    15: ({5, 31, 533459}, {2, 3, 5, 331}),
    20: ({5, 19541}, {5, 41}),
    24: ({23, 1103}, {2, 3, 241}),
    30: ({5, 3575251}, {2, 3, 5, 151}),
}


def prime_support(value):
    result = fmpz(abs(int(value))).factor()
    assert value and all(q.is_prime() for q, _ in result)
    assert sp.prod(int(q)**e for q, e in result) == abs(value)
    return {int(q) for q, _ in result}


def check_tables():
    exceptions = set()
    for m in CONDUCTORS:
        phi = sp.cyclotomic_poly(m, X)
        assert phi.subs(X, -1) == 1
        factors = prime_support(sp.resultant(phi, phi.subs(X, -1-X), X))
        assert factors == DIAGONAL[m]
        exceptions.update(factors)
    for m, psi in QUARTICS.items():
        recovered = sp.cancel(X**4*psi.subs(T, X+1/X))
        assert sp.expand(recovered-sp.cyclotomic_poly(m, X)) == 0
        finite_part = (3*(T+2)/((T+1)*(2*T+5))+T/(2*(T*T-4))
                       -sp.diff(psi, T, 2)/(2*sp.diff(psi, T)))
        parts = sp.fraction(sp.cancel(finite_part))
        supports = tuple(prime_support(sp.resultant(psi, v, T)) for v in parts)
        assert supports == POLES[m]
        exceptions.update(set.union(*supports))
    exceptions.update((5, 7, 11, 13))
    assert all(pow(2, p-1, p*p) != 1 for p in exceptions if p >= 5)
    expected = (3, 5, 11, 7, 13, 5, 5, 13, 13, 11, 31, 61, 28, 52, 208)
    for (m, n), target in zip(combinations_with_replacement(ORDERS, 2), expected, strict=True):
        value = abs(sp.resultant(sp.cyclotomic_poly(m, X), sp.cyclotomic_poly(n, -1-X), X))
        assert value == target
        for ell in prime_support(value):
            assert not any((ell-1) % (p*lcm(m, n)) == 0 for p in sp.primerange(5, ell)
                           if m % p and n % p)
    print("8 diagonal, 8 numerator/denominator and 15 cross resultants verified")


def check_pole_rows():
    checked = 0
    for m, psi in QUARTICS.items():
        for p in sp.primerange(7, 2000):
            if (p-1) % m:
                continue
            root = pow(int(sp.primitive_root(p)), (p-1)//m, p)
            roots = {pow(root, k, p) for k in range(m) if gcd(k, m) == 1}
            traces = sorted({(u+pow(u, -1, p)) % p for u in roots})
            assert len(traces) == 4 and all(psi.subs(T, v) % p == 0 for v in traces)
            for x in roots:
                ratios = [x, (-1-x) % p, -x*pow(1+x, -1, p) % p]
                t = [(v+pow(v, -1, p)) % p for v in ratios]
                if len(set(t)) < 3 or any(v in (1, p-1) for v in ratios):
                    continue
                if sum(z in traces for z in t) != 1:
                    assert p in DIAGONAL[m]
                    continue
                rows = [[1]*4]
                for y, z in zip(ratios, t):
                    row = []
                    for s in traces:
                        if s == z:
                            # Expand the two quadratics at 1 modulo pi^3,
                            # cancel their common pi, and inspect the quotient.
                            derivative = (2-s*y) % p
                            coeff = (pow(2, -1, p)+pow(derivative, -1, p)) % p
                        else:
                            coeff = (2-s*y)*pow(y*y-s*y+1, -1, p) % p
                        entry = (coeff-1)*pow((pow(y, -1, p)-y) % p, -1, p) % p
                        predicted = (z*pow(2*(z*z-4), -1, p) if s == z
                                     else pow(z-s, -1, p))
                        assert entry == predicted % p
                        row.append(entry)
                    rows.append(row)
                if sp.det(sp.Matrix(rows)) % p == 0:
                    assert p in POLES[m][0]
                checked += 1
    print(f"{checked} split residue matrices with a pole checked directly")


def check_repeated_orbits():
    trace = [sp.Integer(2), T]
    for _ in range(2, 10):
        trace.append(sp.expand(T*trace[-1]-trace[-2]))
    cubics = {7: T**3+T**2-2*T-1, 9: T**3-3*T+1}
    expected = {7: (-3, -sp.Rational(144, 5461)),
                9: (-1, -sp.Rational(48, 1387)),
                15: (-sp.Rational(1, 5), -sp.Rational(1328, 49981))}
    primes = set()
    for m, psi in {**cubics, 15: QUARTICS[15]}.items():
        d = sp.degree(psi, T)
        assert sp.expand(sp.cancel(X**d*psi.subs(T, X+1/X))-sp.cyclotomic_poly(m, X)) == 0
        g_inverse = sp.rem(trace[(m+1)//2], psi, T)
        for t, target in zip((-1, -sp.Rational(5, 2)), expected[m]):
            rows = [sp.Integer(1)]
            if d == 4:
                rows.append(sp.rem(T+trace[4], psi, T))
            rows.extend([sp.invert(t+T, psi, T),
                         sp.invert(t-g_inverse, psi, T)-sp.invert(t-T, psi, T)])
            determinant = sp.Matrix([[z.expand().coeff(T, i) for i in range(d)]
                                     for z in rows]).det()
            assert determinant == target
            values = [determinant]+[sp.resultant(psi, t+sign*T, T) for sign in (1, -1)]
            for value in values:
                for part in sp.fraction(value):
                    primes.update(prime_support(part))
    assert primes == {2, 3, 5, 19, 43, 73, 83, 127, 151, 331}
    assert all(pow(2, p-1, p*p) != 1 for p in primes | {17} if p >= 5)
    assert abs(sp.resultant(X**4+1, (-1-X)**4+1, X)) == 153
    # Exact versions of the strict trace bounds and the examples of group dimensions.
    assert 64*4**19 < 5**19 and 16*2**19 < 3**19
    assert 128*4**24 < 5**24 and sp.Rational(2, 50)+sp.Rational(2, 2500) < sp.Rational(1, 24)
    assert not any(all(pow(b, p-1, p*p) == 1 for b in (2, 3))
                   for p in sp.primerange(5, 2500))
    assert {k for k in range(60) if k % 15 in (1, 14) and k % 12 in (1, 11)} == {1, 59}
    s = (sp.sqrt(6)+sp.sqrt(2))/2
    conjugate = (sp.sqrt(6)-sp.sqrt(2))/2
    assert sp.expand((2+s)*(2+conjugate)) == 5+2*sp.sqrt(6)
    assert {3+2*sp.n_order(p, 3)+sp.n_order(p, 4) for p in sp.primerange(23, 100)} == {6, 7, 8, 9}
    print("6 repeated-orbit determinants, both pole denominators and the rank bounds verified")


def hom_mod(poly, u, t, modulus):
    degree = poly.degree()
    return sum(int(c)*pow(u, j, modulus)*pow(t, degree-j, modulus)
               for j, c in enumerate(poly.coeffs())) % modulus


def check_depths():
    count = 0
    for p in (5, 7, 11, 13, 37, 59):
        for m in ORDERS:
            if m % p == 0:
                continue
            k = 2 if m in (4, 12) else 1
            phi = Poly.cyclotomic(m*p)
            coeff = int(phi[k])
            assert abs(coeff) == 1 and int(phi(-1)) == 1
            for h in (3, 4, 7):
                modulus = p**(k*h+1)
                for a in (1+p, 2, 1+p*p):
                    c = 3*p**h
                    b = -a+2*p**(p*h-1)
                    z = c*pow(a, -1, modulus) % modulus
                    scale = pow(a, phi.degree(), modulus)
                    for (u, t), signed in zip(((a, b), (c, a), (c, b)),
                                              (0, coeff, (-1)**k*coeff)):
                        value = hom_mod(phi, u, t, modulus)
                        assert value == scale*(1+signed*pow(z, k, modulus)) % modulus
                        count += 1
    print(f"{count} homogeneous polynomial digits at second-case local inputs")


def check_residue_points():
    # These are points on the actual equation over finite fields, not integer solutions.
    hits = {m: 0 for m in ORDERS}
    for p in (5, 7, 11, 13):
        for ell in sp.primerange(3, 6000):
            if (ell-1) % p:
                continue
            gen = int(sp.primitive_root(ell))
            for m in ORDERS:
                if m % p == 0 or (ell-1) % (m*p):
                    continue
                order = m*p
                base = pow(gen, (ell-1)//order, ell)
                for j in range(1, order):
                    if gcd(j, order) != 1:
                        continue
                    x = pow(base, j, ell)
                    eta = pow(x, p, ell)
                    if pow((-1-eta) % ell, (ell-1)//p, ell) != 1:
                        continue
                    value = (2+eta+pow(eta, -1, ell)) % ell
                    assert pow(value, (ell-1)//p, ell) == 1
                    if m in (1, 4, 6):
                        target = 3 if m == 6 else 2
                        assert pow(target, (ell-1)//p, ell) == 1
                    else:
                        tr = 3 if m == 5 else 4
                        assert (value*value-tr*value+1) % ell == 0
                    hits[m] += 1
    assert all(hits.values())
    print("finite-field Fermat residues satisfying the splitting conclusions:", hits)


if __name__ == "__main__":
    check_tables()
    check_pole_rows()
    check_repeated_orbits()
    check_depths()
    check_residue_points()

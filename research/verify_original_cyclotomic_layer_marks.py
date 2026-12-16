"""Check actual cyclotomic polynomials independently of the geometric quotient."""

from itertools import product
from math import gcd, prod

from flint import fmpz_mod_poly_ctx
from sympy import Poly, Symbol, cyclotomic_poly, factorint, isprime, n_order, primerange


T = Symbol("T")


def certified_factors(value):
    factors = {int(q): int(v) for q, v in factorint(value).items()}
    assert prod(q**v for q, v in factors.items()) == value
    assert all(q < 2**64 and isprime(q) for q in factors)
    return factors


def symbol(p, q, root, value):
    assert pow(root, p, q) == 1 and root != 1 and value % q
    target = pow(value % q, (q - 1) // p, q)
    return next(i for i in range(p) if pow(root, i, q) == target)


def coefficients(index):
    return [int(a) for a in Poly(cyclotomic_poly(index, T), T).all_coeffs()]


def homogeneous_mod(coeffs, numerator, denominator, modulus):
    """Simultaneous homogeneous Horner evaluation."""
    result = coeffs[0]
    denominator_power = 1
    for coefficient in coeffs[1:]:
        denominator_power = denominator_power * denominator % modulus
        result = (result * numerator + denominator_power * coefficient) % modulus
    return result


def direct_layer(p, ell, j, X, Y):
    k = ell**(j-1)
    u, v = X**k, Y**k
    def homogeneous_cyclotomic(a, b):
        return (a**p-b**p)//(a-b)
    quotient, rem = divmod(homogeneous_cyclotomic(u**ell, v**ell),
                           homogeneous_cyclotomic(u, v))
    assert rem == 0
    return quotient


def old_factors(p, X, Y):
    assert X != Y and gcd(X, Y) == 1 and (X-Y) % p == 0
    return certified_factors((X**p-Y**p)//(p*(X-Y)))


def check_periods(p, X, Y, bases):
    checked = 0
    rows = {}
    for q in old_factors(p, X, Y):
        x = X*pow(Y, -1, q) % q
        for ell in bases:
            if ell in {q, p}:
                continue
            length = int(n_order(ell, p))
            coeffs = coefficients(p*ell)
            digits = []
            for j in range(1, 3*length+1):
                k = pow(ell, j-1, q-1)
                actual = homogeneous_mod(coeffs, pow(X, k, q), pow(Y, k, q), q)
                predicted = (ell * pow(Y, (p-1)*(ell-1)*k, q)
                             * (pow(x, k, q)-1) * pow(pow(x, k*ell, q)-1, -1, q)) % q
                assert actual == predicted
                digits.append(symbol(p, q, x, actual))
                checked += 1
            assert digits == digits[:length]*3
            for b in range(2*length+1):
                assert (sum(digits[b:b+length])-length*symbol(p, q, x, ell)) % p == 0
            rows[q, ell] = digits[:length]
    return checked, rows


def check_dyadic_extracted(p, X, Y, j):
    H = direct_layer(p, 2, j, X, Y)
    factors = certified_factors(H)
    t = min(valuation(v, p) for v in factors.values())
    d = valuation(abs(X-Y), p)
    k = 2**(j-1)
    assert t <= d-1
    def psi(z):
        total = 0
        for r, v in factors.items():
            x = X*pow(Y, -1, r) % r
            assert n_order(x, r) == p*2**j
            root = -pow(x, k, r) % r
            total += (v//p**t) * symbol(p, r, root, z)
        return total % p
    for axis, sign in ((X, 1), (Y, -1)):
        for s in certified_factors(axis):
            digit, remainder = divmod(pow(s, p-1, p**(t+2))-1, p**(t+1))
            assert remainder == 0 and (2*psi(s)-sign*digit) % p == 0
    slope = -k*((X-Y)//p**d)*pow(4*Y, -1, p) if t == d-1 else 0
    assert psi(p) == slope % p and (k*psi(X*Y)-2*psi(p)) % p == 0
    return t, d


def valuation(n, p):
    assert n > 0
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def check_determinants():
    p, X, Y = 7, 8, 1
    qs = tuple(sorted(old_factors(p, X, Y)))
    assert qs == (127, 337)
    def column(z):
        return tuple(symbol(p, q, X, z) for q in qs)
    def det(a, b):
        return (a[0]*b[1]-b[0]*a[1]) % p
    factors = [certified_factors(direct_layer(p, ell, 1, X, Y)) for ell in (2, 3)]
    cols = [column(prod(r**v for r, v in fs.items())) for fs in factors]
    assert det(*cols) != 0
    total = 0
    witnesses = 0
    for (r, v), (s, w) in product(*(fs.items() for fs in factors)):
        assert n_order(X, r) == 14 and n_order(X, s) == 21 and r != s
        term = v*w*det(column(r), column(s)) % p
        total += term
        witnesses += term != 0
    assert total % p == det(*cols) and witnesses
    selected = {}
    for ell in primerange(8, 10000):
        if ell not in qs and ell % p == 1:
            vec = column(int(ell))
            if vec in ((1, 0), (0, 1)) and vec not in selected:
                selected[vec] = int(ell)
        if len(selected) == 2:
            break
    assert len(selected) == 2
    for vector, ell in selected.items():
        # Evaluate a geometric sum in each residue field, without dividing a
        # vanishing cyclotomic polynomial. This avoids huge integer coefficients.
        for j in (1, 2, 7, 15):
            for i, q in enumerate(qs):
                z = pow(X, pow(ell, j-1, q-1), q)
                geometric = sum(pow(z, a, q) for a in range(ell)) % q
                assert symbol(p, q, X, ell*pow(geometric, -1, q)) == vector[i]
    return selected, witnesses


def check_original_aggregate(p, X, Y, bases):
    factors = old_factors(p, X, Y)
    t = min(valuation(v, p) for v in factors.values())
    d = valuation(abs(X-Y), p)
    Q = prod(q**(v//p**t) for q, v in factors.items())
    marks = {q: X*pow(Y, -1, q) % q for q in factors}
    def chi(function):
        return sum((v//p**t)*symbol(p, q, marks[q], function(q)) for q, v in factors.items()) % p
    delta = (Q-1)//p % p
    u = (X-Y)//p**d * pow(Y, -1, p) % p
    curvature = u*pow(12, -1, p) % p if d == t+1 else 0
    wild = chi(lambda q: p)
    assert wild == (-curvature) % p
    assert chi(lambda q: p*(X-Y)) == 2*wild % p
    assert (chi(lambda q: (X-Y)//p**d) - (1-d)*wild) % p == 0
    for i in range(1, p):
        actual = chi(lambda q: 1-pow(marks[q], i, q))
        assert actual == (-wild+delta*i*pow(2, -1, p)+curvature*i*i) % p
        actual_unit = chi(lambda q: (1-pow(marks[q], i, q))*(1-pow(marks[q], -i, q))
                          * pow((1-marks[q])*(1-pow(marks[q], -1, q)), -1, q))
        assert actual_unit == 2*curvature*(i*i-1) % p
    for m in [n for n in range(1, 30) if n % p] + [36]:
        coeffs_m = coefficients(m)
        actual_m = chi(lambda q: homogeneous_mod(coeffs_m, X, Y, q))
        phi, jordan = m, m*m
        for prime in certified_factors(m):
            phi = phi//prime*(prime-1)
            jordan = jordan//(prime*prime)*(prime*prime-1)
        assert actual_m == curvature*(jordan-3*phi+int(m == 1)) % p
    layers = 0
    for ell in bases:
        if ell in factors or ell == p:
            continue
        coeffs = coefficients(p*ell)
        for j in range(1, int(n_order(ell, p))+1):
            actual = chi(lambda q: homogeneous_mod(coeffs, pow(X, pow(ell, j-1, q-1), q),
                                                   pow(Y, pow(ell, j-1, q-1), q), q))
            k = pow(ell, j-1, p)
            predicted = chi(lambda q: ell)-3*(ell-1)*k*wild+(1-ell*ell)*k*k*curvature
            assert actual == predicted % p
            layers += 1
    return p-1, layers


def check_high_norms():
    """Take the true residue norm at all primes over one mark in mu_(p^(t+1))."""
    p = 7
    seen = set()
    tests = 0
    for q in (43, 197, 1373):
        assert isprime(q)
        ring = fmpz_mod_poly_ctx(q)
        Z = ring.gen()
        x = next(x for x in range(2, q) if pow(x, p, q) == 1)
        for t in (1, 2):
            factors = (Z**(p**t) - x).factor()[1]
            assert all(m == 1 and g.is_irreducible() for g, m in factors)
            seen.add((len(factors), factors[0][0].degree()))
            for i in range(1, p):
                total = 1
                for g, _ in factors:
                    v = (1-Z**i).pow_mod((q**g.degree()-1)//p, g)
                    assert v.degree() == 0
                    total = total*int(v[0]) % q
                assert total == pow(1-pow(x, i, q), (q-1)//p, q)
                tests += 1
    assert {(1, 49), (7, 7), (49, 1)} <= seen
    return tests


def main():
    total = 0
    coefficients_checked = layers_checked = 0
    for p, X, Y in [(7, 8, 1), (7, 9, 2), (7, 10, 3), (7, 50, 1),
                    (7, 4803, 1), (11, 12, 1), (11, 13, 2), (13, 14, 1)]:
        checked, rows = check_periods(p, X, Y, (2, 3, 5, 7, 11))
        total += checked
        count_f, count_h = check_original_aggregate(p, X, Y, (2, 3, 5, 7, 11))
        coefficients_checked += count_f
        layers_checked += count_h
        if X == 4803:
            qs = (9293203039, 188756747341)
            assert [rows[q, 2] for q in qs] == [[1, 1, 2], [6, 6, 5]]
            assert [symbol(7, q, X, 2) for q in qs] == [6, 1]
            factors = certified_factors(direct_layer(p, 2, 1, X, Y))
            assert factors == {6663976747: 1, 1841838873001: 1}
            assert [[symbol(7, q, X, r) for q in qs] for r in sorted(factors)] == [[1, 6], [0, 0]]
    depths = [check_dyadic_extracted(p, X, Y, j)
              for p, X, Y, j in ((7, 8, 1, 1), (7, 8, 1, 2), (7, 9, 2, 1),
                                 (7, 10, 3, 1), (7, 4, 11, 1), (7, 50, 1, 1),
                                 (7, 4803, 1, 1), (11, 12, 1, 1),
                                 (11, 13, 2, 1), (13, 14, 1, 1))]
    assert {t == d-1 for t, d in depths} == {True, False}
    selected, witnesses = check_determinants()
    assert [n_order(2, p) for p in (1093, 3511)] == [364, 1755]
    for p in (1093, 3511):
        assert pow(2, p-1, p**2) == 1 and pow(2, p-1, p**3) != 1
    print(f"{total} exact layer residues; {len(depths)} dyadic endpoint and wild checks")
    print(f"basis primes {selected}; {witnesses} nonzero determinant terms; cancellation verified")
    print(f"{coefficients_checked} original cyclotomic sums and {layers_checked} aggregate layers")
    print(f"{check_high_norms()} finite-field norm products after division at positive depths")


if __name__ == "__main__":
    main()

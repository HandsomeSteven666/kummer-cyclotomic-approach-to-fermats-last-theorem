"""Exact checks for the two cyclic cubics attached to the three linear roots."""

from fractions import Fraction
from itertools import product
from math import gcd, prod

from flint import fmpz_poly
from sympy import primerange


def traces(t):
    return sum(t), 3 - sum(1 / x for x in t)


def f(m, x):
    return x**3 - m*x*x + (m-3)*x + 1


def valuation(x, q):
    assert x
    x = Fraction(x)
    num, den = abs(x.numerator), x.denominator
    e = 0
    while num % q == 0:
        e += 1
        num //= q
    while den % q == 0:
        e -= 1
        den //= q
    return e


def is_local_power(x, p, r):
    e = valuation(x, p)
    unit = Fraction(x) / Fraction(p)**e
    modulus = p**(r+1)
    residue = unit.numerator * pow(unit.denominator, -1, modulus) % modulus
    return e % p**r == 0 and pow(residue, p-1, modulus) == 1


def rational_mod(x, modulus):
    x = Fraction(x)
    return x.numerator * pow(x.denominator, -1, modulus) % modulus


def hensel(x, q, digits, value, derivative):
    modulus = q
    for _ in range(1, digits):
        y = value(x)
        assert y % modulus == 0
        x += modulus * (-(y // modulus)*pow(derivative(x), -1, q) % q)
        modulus *= q
    assert value(x) % modulus == 0
    return x


def check_norms():
    count = 0
    for roots in product(range(-6, 7), repeat=3):
        a, b, c = roots
        if 0 in roots or gcd(a*b, c) != 1 or gcd(a, b) != 1:
            continue
        for n in (5, 7, 25):
            x, y, z = (s**n for s in roots)
            t = (Fraction(-y, x), Fraction(-z, y), Fraction(-x, z))
            m0, m1 = traces(t)
            d = x*y*z
            common = Fraction((x+y+z)*(x*y+y*z+z*x), d)
            assert m1 - m0 == common
            for j, m in enumerate((m0, m1)):
                assert m.denominator == abs(d)
                assert all(f(m, ti) == -common * ti**(1+j) for ti in t)
            count += 1
    for a in range(-40, 41):
        for c in range(1, 41):
            if a in (0, c) or gcd(a, c) != 1:
                continue
            x = Fraction(a, c)
            assert ((x**3-3*x+1)/(x*(x-1))).denominator == abs(a*(c-a)*c)
    return count


def check_poles(q, p, r, roots):
    n = p**r
    x, y, z = (i**n for i in roots)
    assert x % q == 0
    t = (Fraction(-y, x), Fraction(-z, y), Fraction(-x, z))
    s, b = valuation(x+y+z, q), valuation(x, q)
    digits = max(3*b+3, s+2*b+4)
    modulus = q**digits
    for j, m in enumerate(traces(t)):
        # The two integral roots lift in the chart q^b*f_m. The pole is
        # recovered by applying g to the integral root congruent to one.
        num, den = m.numerator, m.denominator
        value = lambda w: den*(w**3-3*w+1)+num*w*(1-w)
        deriv = lambda w: den*(3*w*w-3)+num*(1-2*w)
        zero, one = (hensel(i, q, digits, value, deriv) for i in (0, 1))
        pole = Fraction(1, 1-one)
        predicted = (s-j*b, s, s+(1+j)*b)
        assert tuple(valuation(ti-ui, q) for ti, ui in zip(t, (pole, one, zero))) == predicted
        assert valuation(zero, q) == b and valuation(one-1, q) == b
        assert value(zero) % modulus == 0


def modtrace(t, k):
    return sum(t) % k, (3-sum(pow(a, -1, k) for a in t)) % k


def local_traces(U, V, k):
    return modtrace(((-V*pow(U, -1, k)) % k, -pow(V, -1, k) % k, -U % k), k)


def rank_witness(roots, p, j):
    for q in primerange(p+1, 4000):
        if (q-1) % p or any(a % q == 0 for a in roots):
            continue
        X, Y, Z = (pow(a, p, q) for a in roots)
        m = local_traces(X*pow(Z, -1, q) % q, Y*pow(Z, -1, q) % q, q)[j]
        if (m*m-3*m+9) % q == 0:
            continue
        for u in range(2, q):
            if f(m, u) % q:
                continue
            v = pow(1-u, -1, q)
            w = pow(1-v, -1, q)
            residues = [pow(a, (q-1)//p, q) for a in (u, v, w)]
            gen = next((a for a in residues if a != 1), None)
            if gen is None:
                continue
            logs = {pow(gen, i, q): i for i in range(p)}
            a, b, c = (logs[x] for x in residues)
            if (a*c-b*b) % p:
                return q, (a, b, c)
    raise AssertionError("Missing residue witness")


def check_common_locus():
    total = 0
    for q in primerange(5, 160):
        third_roots = {x for x in range(q) if (x*x+x+1) % q == 0}
        quartic = {x for x in range(q) if (x**4+5*x**3+15*x*x+5*x+1) % q == 0}
        expected = {(x, x*x % q) for x in third_roots}
        expected.update(pair for z in quartic for pair in ((z, z), (z, 1), (1, z)))
        actual = set()
        for u, v in product(range(1, q), repeat=2):
            if all((m*m-3*m+9) % q == 0 for m in local_traces(u, v, q)):
                actual.add((u, v))
        assert expected == actual
        total += len(actual)
    return total


def common_constants(p):
    z = fmpz_poly([0, 1])
    quartic = z**4+5*z**3+15*z*z+5*z+1
    prev, curr = 2, 2
    for _ in range(2, p+1):
        prev, curr = curr, 2*curr-(1+3*p*p)*prev
    g1 = 2+(2*p*z-1)**p
    g2 = (1+p*(1-z))**p+(1+p*(z-1))**p+(p*(1+z)-1)**p
    eq = curr-(p+1)**p
    other = [int(quartic.resultant(g)) for g in (g1, g2, 2+(2*z-1)**p)]
    assert all(x % p == 1 for x in (eq, *other[:2]))
    assert other[2] % p != 0
    return eq, *other


def check_equilateral_coefficients():
    checks = 0
    for p, q in product((5, 7, 11, 13, 37, 59, 67, 101), primerange(7, 100)):
        if q == p or q % 3 != 1:
            continue
        modulus = q**4
        for w in range(2, q):
            if (w*w+w+1) % q:
                continue
            rho = hensel(w, q, 4, lambda u: u*u+u+1, lambda u: 2*u+1)
            b = rho*(1+q) % modulus
            c = hensel(w*w % q, q, 4, lambda u: 1+pow(b, p, modulus)+pow(u, p, modulus),
                       lambda u: p*pow(u, p-1, q))
            x, y, z = (b+c) % modulus, (1+c) % modulus, (1+b) % modulus
            ms = local_traces(x*pow(z, -1, modulus) % modulus,
                              y*pow(z, -1, modulus) % modulus, modulus)
            coeffs = ((-(2+w)*(3*p-4+w), (w-1)*(3*p-5-w)) if p % 3 == 1
                      else ((2+w)*(3*p+13+8*w), (1-w)*(3*p+5-8*w)))
            constant = -3*rho
            # At (a,b,c)=(1,rho,rho^2) the three ratios are -rho.
            for m, coeff in zip(ms, coeffs):
                assert (3*(m-constant)-q**3*coeff) % modulus == 0
            assert any(a % q for a in coeffs)
            checks += 1
    return checks


def common_ramification_example():
    p, q = 37, 229
    modulus = q**3
    def equation(u, v):
        return sum(pow(a, p, modulus) for a in (1+p*(v-u), 1+p*(u-v), -1+p*(u+v)))
    for U in range(2, q):
        if (U*U+U+1) % q:
            continue
        V = U*U % q
        derivative = lambda v: p*p*(pow(1+p*(v-U), p-1, q)-pow(1+p*(U-v), p-1, q)
                                    +pow(-1+p*(U+v), p-1, q))
        if derivative(V) % q == 0:
            continue
        for i in range(q):
            lifted_u = U+i*q
            lifted_v = hensel(V, q, 3, lambda v: equation(lifted_u, v), derivative)
            ms = local_traces(lifted_u, lifted_v, modulus)
            if all(valuation(m*m-3*m+9, q) == 2 for m in ms):
                assert gcd(p, q-1) == 1
                w = -ms[0]*pow(3, -1, q) % q
                rho = hensel(w, q, 3, lambda t: t*t+t+1, lambda t: 2*t+1)
                units = [((m+3*rho)//(q*q))*pow(m+3*rho*rho, -1, q) % q for m in ms]
                symbol = pow(units[0]*pow(units[1], -1, q) % q, (q-1)//3, q)
                assert (lifted_u, lifted_v, ms, rho, units, symbol) == (
                    94, 4010153, (7908462, 514281), 5859288, [130, 146], 134)
                return lifted_u, lifted_v, ms, units, symbol
    raise AssertionError("No local double ramification found")


def check_returns():
    for p in (5, 7, 11, 13):
        for N in range(1, 420):
            n0 = N
            while n0 % p == 0:
                n0 //= p
            power, order = p % n0, 1
            while power != 1 % n0:
                power = power*p % n0
                order += 1
            assert (pow(p, 1+order, N) == p % N) == (N % (p*p) != 0)


def check_mixed_norms_and_places():
    checked = 0
    for p, r, h in ((5,1,3), (7,1,2), (7,2,2), (5,2,4)):
        n = p**r
        # Arrange the pole, unit and zero input ratios in this order.
        roots = (p**h, 1, p**(h-1)-1)
        x, y, z = (s**n for s in roots)
        t = Fraction(-y,x), Fraction(-z,y), Fraction(-x,z)
        cprime = Fraction((x+y+z)*(x*y+y*z+z*x), x*y*z)
        s = valuation(x+y+z, p)
        assert s == h+r-1
        fields = []
        for m in traces(t):
            num, den = m.numerator, m.denominator
            digits = 5*n*h+2*s+8
            value = lambda w: den*(w**3-3*w+1)+num*w*(1-w)
            deriv = lambda w: den*(3*w*w-3)+num*(1-2*w)
            zero, one = (hensel(i, p, digits, value, deriv) for i in (0, 1))
            fields.append([Fraction(1, 1-one), Fraction(one), Fraction(zero)])
        for a, u in enumerate(fields[0]):
            theta_norm = Fraction(1)
            for b, v in enumerate(fields[1]):
                theta = u-v
                theta_norm *= theta
                ratios = []
                for i, ti in enumerate(t):
                    zi = (ti-v)/theta
                    ratios.append(zi/(1-zi))
                    assert (valuation(zi,p)-s*((b == i)-(a == b))) % n == 0
                    assert (valuation(1-zi,p)-s*((a == i)-(a == b))) % n == 0
                    assert is_local_power(zi/cprime**((b == i)-(a == b)), p, r)
                    assert is_local_power((1-zi)/cprime**((a == i)-(a == b)), p, r)
                residue = prod(ratios)/(-v*v/u)-1
                assert residue == 0 or valuation(residue,p) >= 2
                checked += 1
            residue = theta_norm/(cprime*u*(1-u))-1
            assert residue == 0 or valuation(residue,p) >= 2
    return checked


def check_original_unit():
    counts = [0, 0]
    for p, h, unit_c in product((5,7,11), (3,4,5), range(1,19)):
        if unit_c % p == 0:
            continue
        c = unit_c * p**h
        depth = p*h+8
        modulus = p**depth
        # The first binomial correction already gives the required precision.
        lift = 1 + c**p//p
        b = -lift
        assert (1+b**p+c**p) % modulus == 0
        A, B = b+c, 1+c
        dx = Fraction(-A, B)-1
        assert valuation(dx,p) == h
        # For j>15 the terms dx^j/j have valuation greater than h+10.
        log_unit = sum((-1)**(j-1)*dx**j/j for j in range(1, 16)) / p**h
        trace_unit = pow(A, p**9, p**10)
        for r in range(1, 10):
            e = p**(r-1)
            s = h+r-1
            sigma = sum(pow(a, e, modulus) for a in (b+c, 1+c, p*(1+b))) % modulus
            assert valuation(sigma, p) == s
            assert depth >= s+r+1
            assert (sigma//p**s - trace_unit*rational_mod(log_unit, p**(r+1))) % p**(r+1) == 0
            exceptional = is_local_power(sigma, p, 1)
            assert exceptional == (s % p == 0 and pow(2*unit_c, p-1, p*p) == 1)
            counts[exceptional] += 1
    assert all(counts)
    return counts


if __name__ == "__main__":
    print("Exact norm and denominator triples:", check_norms())
    for q, p, r, roots in ((2,5,1,(2,-3,11)), (5,5,1,(5,2,-3)), (7,7,2,(7,2,-3)),
                           (3,7,1,(3,2,7)), (13,5,1,(13,1,12))):
        check_poles(q, p, r, roots)
    for p, roots in ((7,(2,-3,7)), (79,(1,-12,11))):
        print("Full rank local witnesses", p, [rank_witness(roots, p, j) for j in (0, 1)])
    print("Common finite-field configurations:", check_common_locus())
    print("Equilateral Taylor checks:", check_equilateral_coefficients())
    for p in (5,7,11,37,59,67,101,103,131,149,157):
        common_constants(p)
    print("Local double ramification at (37, 229):", common_ramification_example())
    check_returns()
    print("Mixed norm and valuation matrices, local entries:", check_mixed_norms_and_places())
    print("Original-unit criterion, ordinary and exceptional:", check_original_unit())

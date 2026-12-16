"""Exact polynomial identities and local Fermat lifts for the secant manuscript."""

from collections import Counter
from itertools import product
from math import gcd, inf

from sympy import Poly, gcd as poly_gcd, resultant, symbols


def valuation(n, q):
    if n == 0:
        return inf
    v = 0
    while n % q == 0:
        n //= q
        v += 1
    return v


def norm(p, a, b):
    prev, curr = 2, -b
    for _ in range(2, p + 1):
        prev, curr = curr, -b * curr - a * a * prev
    return 2 * a**p - curr


def polynomial_checks(counts):
    t, a, b = symbols("t a b")
    for p in (5, 7, 11, 13, 17, 19):
        assert (resultant(t**p - 1, a*t**2 + b*t + a, t) - norm(p, a, b)).expand() == 0
        assert norm(p, 1, -1) == 1
        assert Poly(t**p - 1, t, modulus=2).gcd(Poly(t*t+t+1, t, modulus=2)).degree() == 0
        assert poly_gcd(t**p + (1-t)**p, t*(1-t)).expand() == 1
        counts["symbolic norms and boundary units"] += 1
        x, y = symbols("x y")
        for i, j in product(range(p), repeat=2):
            if i+j < 2:
                continue
            if j == 0:
                f = x*x+x+1 if i == 2 else x**i+y*(y-1)
            elif i == 0:
                f = y**j+x*(1-y)
            elif j == 1:
                f = 1+y*(x**i-1)
            else:
                f = 1+x**i*y**(j-1)*(1-y)
            terms = Poly(f, x, y).terms()
            poles = sorted(((p-1)*r+p*s, coeff) for (r, s), coeff in terms)
            assert poles[-1][0] == i*(p-1)+j*p and abs(poles[-1][1]) == 1
            assert poles[-2][0] < poles[-1][0]
            for cusp_value in (0, 1):
                value = f.subs(y, cusp_value).subs(x, -t)
                assert abs(resultant(t**p-1, value, t)) == 1
            # On the third axis y and 1-y are units outside p.
            at_zero = Poly(f.subs(x, 0), y)
            for factor in (Poly(y, y), Poly(y-1, y)):
                while at_zero.rem(factor).is_zero:
                    at_zero = at_zero.exquo(factor)
            assert at_zero.degree() == 0 and abs(at_zero.LC()) == 1
            counts["unit sections"] += 1


def lift_root(target, residue, p, q, precision):
    root, exponent = residue, 1
    while exponent < precision:
        exponent = min(2 * exponent, precision)
        modulus = q**exponent
        derivative = p * pow(root, p-1, modulus)
        root = (root - (pow(root, p, modulus) - target) * pow(derivative, -1, modulus)) % modulus
    assert (root**p - target) % modulus == 0
    return root


def shortest_vector(modulus, slope):
    first, second = (modulus, 0), (slope, 1)
    while True:
        if sum(v*v for v in second) < sum(v*v for v in first):
            first, second = second, first
        length = sum(v*v for v in first)
        dot = sum(a*b for a, b in zip(first, second))
        if 2*abs(dot) <= length:
            return first
        multiple = (2*dot+length) // (2*length)
        second = tuple(b-multiple*a for a, b in zip(first, second))


def check_reconstruction(counts):
    for p in (7, 11, 13, 17, 37, 59):
        for u, v in product(range(-9, 10), range(1, 10)):
            if u == v or gcd(u, v) != 1:
                continue
            target = (u**p-v**p)//(u-v)
            target //= p**valuation(target, p)
            if target == 1:
                continue
            slope = u*pow(v, -1, target) % target
            assert shortest_vector(target, slope) in {(u, v), (-u, -v)}
            counts["synthetic binary norm reconstructions"] += 1


def check_point(p, q, coord, e, phase, counts):
    precision = 4*p*e+12
    coords = [0, 0, 0]
    coords[coord] = q**e
    coords[(coord+1) % 3] = 1
    coords[(coord+2) % 3] = lift_root(-1-q**(p*e), -phase, p, q, precision)
    a, b, c = coords
    val = lambda n: valuation(n, q)
    s = a+b
    g = gcd(c, s)
    t, k = c//g, s//g
    b_form = (s**p-a**p-b**p)//(p*a*b*s)
    assert val(t**p+k**p) - val(a*b) == val(b_form)
    assert (p-1)*val(t)+val(k)-2*val(c) == (p-3)*val(c)
    counts["cusp secants"] += 1

    n = c*c+c*s+s*s
    u, v = a*c//g, n//g
    assert val(gcd(n, a*c)) == val(g) and val(gcd(n, a*b)) == 0
    den1 = (2*p-1)*val(u)+val(v)+val(norm(p, u, v-u))-val(a*b*c)
    den2 = 2*p*val(a*b)+val(norm(p, a*b, n-2*a*b))-2*val(a*b*c)
    assert min(den1, den2) >= 0
    if val(g):
        assert den1 == den2 == 0
    if val(u):
        assert den1 == 2*(p-1)*val(u)
    if val(a*b):
        assert den2 == 2*(p-1)*val(a*b)
    counts["conic pairs"] += 1

    if q == 2 and coord == 2:
        for ub, uc in product(range(8), repeat=2):
            ua = -(ub*b+uc*c)  # a=1
            if len({ua, ub, uc}) < 3 or gcd(gcd(ua, ub), uc) != 1:
                continue
            entries = (ub**p-uc**p, uc**p-ua**p, ua**p-ub**p)
            exponents = [val(entry)-val(axis) for entry, axis in zip(entries, coords)]
            assert min(exponents) >= 0
            total = sum(exponents)
            if ua % 2 == 0:
                assert total == (p-1)*min(val(ua), val(ub))
            elif uc % 2:
                assert total == val(ua-uc)+val(ub-uc)
            else:
                bound = min((p-1)*e, val(uc))
                assert total >= bound
                if (p-1)*e != val(uc):
                    assert total == bound
            assert total >= 1
            counts["2-adic lines"] += 1


if __name__ == "__main__":
    counts = Counter()
    polynomial_checks(counts)
    check_reconstruction(counts)
    for p, split in ((5, 11), (7, 29), (11, 23), (13, 53)):
        for q in (2, split):
            phases = [x for x in range(1, q) if pow(x, p, q) == 1]
            for coord, e, phase in product(range(3), (1, 2), phases):
                check_point(p, q, coord, e, phase, counts)
    for check, total in counts.items():
        print(f"{check}: {total}")

"""Check the three-axis finite dilogarithm and independent primitive local tests."""

from fractions import Fraction
from math import comb

from sympy import Poly, Symbol, isprime, primerange, primitive_root


def polynomial_identity(p):
    # Coefficients of twice the homogeneous sum of L_2 in manuscript (2).
    coefficients = [0] * (2*p + 1)
    for m in range(1, p):
        weight = 2 * pow(m, -2, p)
        for j in range(m + 1):
            term = weight * (-1)**m * comb(m, j)
            coefficients[m+j] += term
            coefficients[2*p-2*m+j] += term
        for j in range(2*p-2*m + 1):
            coefficients[m+j] += weight * comb(2*p-2*m, j)
    s = [0] + [-comb(p, m)//p for m in range(1, p)]
    for i, v in enumerate(s):
        for j, w in enumerate(s):
            coefficients[i+j] += 3*v*w
    assert not any(value % p for value in coefficients)


def slopes(p):
    admissible = {}
    for x in range(1, p-1):
        if (pow(1+x, p, p*p) - 1 - pow(x, p, p*p)) % (p*p):
            continue
        t = [-x*(1+x) % p, -(1+x)*pow(x, -2, p) % p, x*pow(1+x, -2, p) % p]
        if 1 in t:
            continue
        f = [sum(pow(m, -2, p)*pow(z, m, p) for m in range(1, p)) *
             pow(1-z, -1, p) % p for z in t]
        assert sum(f) % p == 0
        admissible[x] = f
    return admissible


def local_example(p, q, marking, coordinate_root, alpha):
    assert isprime(q) and (q-1) % p == 0
    assert marking != 1 and pow(marking, p, q) == 1
    assert coordinate_root != 1 and pow(coordinate_root, p, q) == 1
    assert pow(alpha, p, q) == 2
    exponent = (q-1)//p
    sums = {pow(v, exponent, q) for v in
            (1+coordinate_root, 1-alpha, coordinate_root-alpha)}
    assert len(sums) == 1 and 0 not in sums
    b = (1 << p) - 1
    g = 1
    g_minus = 1
    g_quarter = 1
    quarter = pow(4, -1, q)
    for j in range(1, p):
        phase = pow(marking, j, q)
        g = g * pow(1-2*phase, j, q) % q
        g_minus = g_minus * pow(1+2*phase, j, q) % q
        g_quarter = g_quarter * pow(1-quarter*phase, j, q) % q
    assert pow(g_quarter * (g*g_minus)**2, exponent, q) == 1
    for c in range(p):
        point_value = pow(g_quarter * g_minus, c, q) * g_minus
        table_value = pow(g, -2*c, q) * pow(g_minus, 1-c, q)
        assert pow(point_value, exponent, q) == pow(table_value, exponent, q)
    logs = {pow(marking, k, q): k for k in range(p)}
    h = ((1 << p) + 1)//3
    row = [logs[pow(v, exponent, q)] for v in (b, h, g, g_minus)]
    determinant = (row[0]*row[3] - row[1]*row[2]) % p
    return row, determinant


def wild_valuations():
    def valuation(x, p):
        n = 0
        while x % p == 0:
            x //= p
            n += 1
        return n

    for p in (5, 7, 11):
        for a, b in ((p, 1), (1, p), (1+p, 1), (1, -1-p), (2, 1)):
            t = Fraction(b, a)**p
            # Norm in Q(zeta_p) for every h != 0 is the same.
            local_norm = sum(t**k for k in range(p))
            wild = valuation(local_norm.numerator, p) - valuation(local_norm.denominator, p)
            assert (sum(range(1, p))*wild) % p == 0
            integral = a**(p*(p-1)) * local_norm
            assert integral.denominator == 1
            assert valuation(integral.numerator, p) == int((a-b) % p == 0)


def auxiliary_tests():
    x = Symbol("x")
    for p, q in ((5, 11), (5, 31), (7, 43), (7, 127), (11, 23), (11, 683)):
        assert isprime(q) and (q-1) % p == 0
        u = Poly(x, x, modulus=q)
        one = u**0
        pairs = ((one, -u*(1+u)), (u*u, -1-u), ((1+u)**2, u))
        polynomials = [sum(a**(p-1-j) * b**j for j in range(p)) for a, b in pairs]
        roots = [v.sqf_part().monic() for v in polynomials]
        common = roots[0].gcd(roots[1])
        assert roots[0].gcd(roots[2]) == roots[1].gcd(roots[2]) == common
        assert all(r.degree() > common.degree() for r in roots)
    for p in primerange(5, 101):
        for m in (2, 4, 6):
            q = m*p+1
            if not isprime(q):
                continue
            root = pow(int(primitive_root(q)), p, q)
            h = {pow(root, e, q) for e in range(m)}
            possible = {1}
            for u in h:
                if (-1-u) % q not in h:
                    continue
                axes = [-u*(1+u) % q, (-1-u)*pow(u, -2, q) % q,
                        u*pow(1+u, -2, q) % q]
                chars = {pow(sum(pow(t, k, q) for k in range(p)), m, q) for t in axes}
                if len(chars) == 1:
                    possible.update(chars)
            assert possible == ({1, pow(p, m, q)} if m == 6 else {1})
    from verify_common_primes_of_the_three_exact_prime_power_layers import second_layer_candidates
    candidates, records = second_layer_candidates(53)
    assert candidates == {2157313}
    assert max(dict(factors).get(2157313, 0) for _, _, factors in records) == 1
    assert pow(2157313, 2, 107) == 13


if __name__ == "__main__":
    primes = list(primerange(5, 128))
    for p in primes:
        polynomial_identity(p)
    values = slopes(59)
    assert len(values) == 12
    assert all(all(f) for f in values.values())
    print("All coefficients in identity (2) checked for", len(primes), "primes")
    print("p=59: full wild triples for slopes", sorted(values))
    assert local_example(59, 5282861, 280903, 3766591, 2864643) == ([0, 37, 11, 9], 6)
    assert local_example(59, 8262479, 1369910, 7648285, 3463982) == ([53, 17, 0, 1], 53)
    print("Primitive local points: the four-character determinants are 6, 53 mod 59")
    wild_valuations()
    print("Wild poles, wild zeros and the p-divisible common difference checked")
    auxiliary_tests()
    print("Good and double-root auxiliary fibers, and the p=53 diagonal exclusion checked")

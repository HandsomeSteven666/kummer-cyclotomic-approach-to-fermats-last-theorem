"""Finite-field checks of the first and second weights and the quadratic sieve."""

from itertools import product
from math import comb, factorial, isqrt


def prime(n):
    return n > 1 and all(n % i for i in range(2, isqrt(n) + 1))


def multiplicative_data(q, p, g):
    assert prime(q) and prime(p) and (q-1) % p == 0
    chi = {}
    x = 1
    for exponent in range(q-1):
        assert x not in chi
        chi[x] = exponent % p
        x = x*g % q
    assert x == 1
    return pow(g, (q-1)//p, q), chi


def weights(q, p, zeta, chi, s):
    first = second = 0
    for j in range(1, p):
        z = pow(zeta, j, q)
        c = chi[(s*s+s*z+z*z) % q]
        first += j*c
        second += j*j*c
    return first % p, second % p


def all_points(q, p, g, max_twists):
    zeta, chi = multiplicative_data(q, p, g)
    roots = {}
    for x in range(1, q):
        roots.setdefault(pow(x, p, q), x)
    phases = [pow(zeta, i, q) for i in range(min(p, max_twists))]
    cp = sum(j*j*chi[(1-pow(zeta, j, q)) % q] for j in range(1, p)) % p
    count = 0
    for t, a0 in roots.items():
        v = (t*t+t+1) % q
        if (-1-t) % q not in roots or v not in roots:
            continue
        b0 = roots[(-1-t) % q]
        theta = roots[v]
        for r, s in product(phases, repeat=2):
            a, b = a0*r % q, b0*s % q
            gvalue = 0
            first_edges = [0, 0, 0]
            for j in range(1, p):
                tj = theta*pow(zeta, j, q) % q
                for i, coord in enumerate((a, b, 1)):
                    c = chi[(1-tj*pow(coord, -2, q)) % q]
                    first_edges[i] -= j*c
                    gvalue += (j*(j-1)//2)*c
            ja, ha = weights(q, p, zeta, chi, a)
            jb, hb = weights(q, p, zeta, chi, b)
            jc, hc = weights(q, p, zeta, chi, a*pow(b, -1, q) % q)
            assert (3*(gvalue+ha+hb+hc)-5*cp) % p == 0
            expected = (ja+jc, jb-jc, -ja-jb)
            assert all((x-y) % p == 0 for x, y in zip(first_edges, expected))
            count += 1
    assert count > 0
    return count


def check_sieve(p, q, g, t, expected):
    # Compute the products themselves before reducing to the order-p subgroup.
    assert prime(q) and pow(t, p, q) == q-2
    m = (q-1)//p
    zeta = pow(g, m, q)
    assert pow(zeta, p, q) == 1 and zeta != 1
    logs = {pow(zeta, j, q): j for j in range(p)}

    def chi(value):
        return logs[pow(value % q, m, q)]

    def value(s, degree):
        val = 1
        for j in range(1, p):
            z = pow(zeta, j, q)
            val = val*pow((s*s+s*z+z*z) % q, j**degree, q) % q
        return val

    cp = 1
    for j in range(1, p):
        cp = cp*pow((1-pow(zeta, j, q)) % q, j*j, q) % q
    coef = (2*chi(3) % p, 4*chi(value(t, 1)) % p,
            (2*chi(value(t, 2))+chi(value(1, 2))) % p)
    assert chi(cp) == 0 and coef == expected
    for r in range(p):
        actual = chi(value(1, 2)*value(t*pow(zeta, r, q) % q, 2)**2)
        assert actual == (coef[0]*r*r+coef[1]*r+coef[2]) % p != 0


def check_first_case_unit(p, s):
    """Compute H_p(s) directly, removing one uniformizer per vanishing factor."""
    m = p-3
    one = [1]+[0]*m

    def mul(a, b):
        return [sum(a[i]*b[j-i] for i in range(j+1)) % p for j in range(m+1)]

    def power(a, exp):
        result = one
        while exp:
            if exp % 2:
                result = mul(result, a)
            a = mul(a, a)
            exp //= 2
        return result

    h = one
    shift = int((s*s+s+1) % p == 0)
    for j in range(1, p):
        terms = []
        for i in range(shift, m+1+shift):
            terms.append(((s*s if i == 0 else 0)+s*comb(j, i)+comb(2*j, i)) % p)
        h = mul(h, power(terms, j*j))

    bernoulli = [1]
    for n in range(1, m+1):
        total = sum(comb(n+1, j)*b for j, b in enumerate(bernoulli))
        bernoulli.append(-total*pow(n+1, -1, p) % p)
    b = bernoulli[m]*pow(m, -1, p)
    if s == 1:
        value = -8*b*pow(9, -1, p)
    elif shift:
        value = 5*b*pow(9, -1, p)
    else:
        def li3(v):
            return sum(pow(v, j, p)*pow(j, -3, p) for j in range(1, p)) % p
        value = li3(s**3)*pow(9*(s**3-1), -1, p)-li3(s)*pow(s-1, -1, p)
    reference = one.copy()
    reference[-1] = value*pow(factorial(m), -1, p) % p
    assert power(h, p-1) == reference


if __name__ == "__main__":
    # Test all available nonzero Fermat base points with V split, and multiple
    # twists of each. The 37-row contains the example with nonzero third moment.
    for p, q, g, limit in ((5, 191, 19, 5), (37, 17317, 2, 10)):
        print("Verified four identities; exponent, modulus, points:",
              p, q, all_points(q, p, g, limit))
    for args in ((7, 38711, 7, 12427, (0, 0, 5)),
                 (11, 48731, 6, 5260, (2, 2, 1)),
                 (37, 1026677, 3, 600126, (2, 25, 9))):
        check_sieve(*args)
        print("Verified every root in the obstruction sieve:", args[:2], args[-1])
    for p, s in ((13, 1), (13, 3), (13, 9), (13, 2), (37, 10),
                 (59, 3), (59, 55), (59, 14)):
        check_first_case_unit(p, s)
    print("Eight first-case wild-unit products checked by direct multiplication")

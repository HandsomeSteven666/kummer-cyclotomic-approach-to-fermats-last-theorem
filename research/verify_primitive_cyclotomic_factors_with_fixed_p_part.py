"""Exact finite checks for the four endpoints and fixed p-part primitive factors."""

from math import gcd

from sympy import cyclotomic_poly, factorint, n_order, primerange, resultant, symbols


def check_wild_digit():
    """Evaluate in F_p[pi]/pi^2, cancelling the uniformizer in the singular case."""
    checked = 0
    for p in (5, 7, 11, 13, 17):
        for a in range(p):
            for b in range(p):
                if not a and not b:
                    continue
                for i in range(1, p):
                    if a == b:
                        # (1-T)/(1-T^{-1})=-T in characteristic p.
                        sign, digit = -1, i
                        t = 1
                    else:
                        # Numerator (a-b)-bi*pi, denominator (a-b)+bi*pi.
                        sign = 1
                        digit = (-b*i-b*i)*pow(a-b, -1, p) % p
                        t = -2*b*pow(a-b, -1, p) % p
                    assert sign in (-1, 1) and (digit-i*t) % p == 0
                assert (t == 0) == (b == 0)
                assert (t == 2) == (a == 0)
                assert (t == 1) == ((a*a-b*b) % p == 0)
                checked += 1
    return checked


def exponent_valuation(x, n, r):
    v, modulus = 0, r
    while pow(x, n, modulus) == 1:
        v += 1
        modulus *= r
    return v


def check_valuation_comparison():
    checked = 0
    for p, d, r, e in ((5, 1, 11, 1), (5, 1, 31, 3),
                        (5, 2, 101, 4), (7, 1, 43, 3)):
        n = e*p**d
        x = next(x for x in range(2, r) if n_order(x, r) == n)
        k = (e*r)**p
        assert n_order(pow(x, k, r), r) == p**d
        primitive = exponent_valuation(x, n, r)
        enlarged = exponent_valuation(x, k*p**d, r)
        assert enlarged == primitive+p
        assert enlarged % p == primitive % p
        checked += 1
    return checked


def finite_field_comparison(p, q, x, theta, baseline_sign, baseline_phase):
    """Return p-power status in F_(q^2) for every conjugate of zeta."""
    ns = next(n for n in range(2, q) if pow(n, (q-1)//2, q) != 1)
    one = (1, 0)

    def mul(a, b):
        return ((a[0]*b[0]+ns*a[1]*b[1]) % q,
                (a[0]*b[1]+a[1]*b[0]) % q)

    def power(a, n):
        n %= q*q-1
        result = one
        while n:
            if n % 2:
                result = mul(result, a)
            a = mul(a, a)
            n //= 2
        return result

    def subtract(a, y):
        return ((a-y[0]) % q, -y[1] % q)

    def normalized_projected(a, eta, sign, t):
        value = one
        for i in range(1, p):
            z = power(eta, i)
            ratio = mul(subtract(a, z), power(subtract(a, power(z, -1)), -1))
            term = mul((sign % q, 0), mul(power(z, -t), ratio))
            value = mul(value, power(term, -pow(i, -1, p) % p))
        return power(value, (q*q-1)//p) == one

    eta = one
    for a in range(1, q):
        eta = power((a, 1), (q*q-1)//p)
        if eta != one:
            break
    assert eta != one and power(eta, p) == one
    return [(normalized_projected(x, power(eta, i), baseline_sign, baseline_phase),
             normalized_projected(theta, power(eta, i), 1, 1))
            for i in range(1, p)]


def find_auxiliary(x, p=5, ell=3):
    for q in primerange(10, 2_000_000):
        if q % 8 != 7 or q % p != p-1 or q % (ell*ell) != 1+2*ell:
            continue
        k0 = (q-1)//(2*ell)
        theta = pow(x, k0, q)
        if theta in (0, 1, q-1):
            continue
        assert k0 % (2*ell) == 1 and pow(x, k0**p, q) == theta
        status = finite_field_comparison(p, q, x % q, theta,
                                         -1 if x % p == 1 else 1, 1)
        if all(old and not new for old, new in status):
            return q, k0, theta
    raise AssertionError("no finite-field certificate found in the searched range")


def actual_primitive_primes(p, d, a, b, excluded):
    """Find three coprime prime-to-p parts without factoring large values."""
    excluded = set(excluded)
    found = []
    for r in primerange(3, 160_000):
        if r in excluded or a*b % r == 0 or (r-1) % p**d:
            continue
        x = a*pow(b, -1, r) % r
        n = int(n_order(x, r))
        e, remainder = divmod(n, p**d)
        if remainder or e <= 1 or e % p == 0 or any(e % q == 0 for q in excluded):
            continue
        if any(gcd(e, prior_e) != 1 for prior_e, _, _ in found):
            continue
        v, mod = 0, r
        while pow(a, n, mod) == pow(b, n, mod):
            v += 1
            mod *= r
        if v % p:
            found.append((e, r, v))
            if len(found) == 3:
                return found
    raise AssertionError("insufficient primitive support in the searched range")


def check_wendt():
    x = symbols("x")
    expected = {2: {3}, 3: {2, 7}, 5: {11, 31},
                11: {23, 67, 89, 199},
                23: {47, 139, 461, 599, 691, 1151, 2347, 3313, 178481}}
    for k, support in expected.items():
        w = abs(int(resultant(cyclotomic_poly(k, x), cyclotomic_poly(k, 1-x), x)))
        assert set(factorint(w)) == support
        exceptions = {p for r in support if (r-1) % k == 0
                      for p in factorint((r-1)//k) if p >= 59}
        assert exceptions == ({97} if k == 23 else set())
        print(f"k={k}, resultant={factorint(w)}, exceptional p>=59: {sorted(exceptions)}")


def vp(n, p):
    value = 0
    while n % p == 0:
        n //= p
        value += 1
    return value


def check_prescribed_square_orders():
    x = symbols("x")
    for p, d, a, b, ell in ((5, 1, 2, 5, 2), (5, 1, 7, 5, 3),
                             (7, 1, 2, 7, 2), (5, 2, 2, 5, 2)):
        n = ell**2*p**d
        coeff = cyclotomic_poly(n, x, polys=True).all_coeffs()
        value = int(sum(c*a**(len(coeff)-1-j)*b**j for j, c in enumerate(coeff)))
        bound = vp(a**(p-1)-1, p)+d-1
        assert vp(value-1, p) == bound
        factors = factorint(value)
        assert all(n_order(a*pow(b, -1, r) % r, r) == n for r in factors)
        best = min(vp(r-1, p)+vp(m, p) for r, m in factors.items())
        assert best <= bound
        print(f"prescribed order {n}, x={a}/{b}: minimum={best}, bound={bound}")


if __name__ == "__main__":
    print("wild residual pairs:", check_wild_digit())
    print("valuation comparisons including r|k:", check_valuation_comparison())
    for a in (6, 4):
        q, k, theta = find_auxiliary(a)
        print(f"p=5, x={a}, auxiliary q={q}, (q-1)/6={k}, theta={theta}")
    for p, d, a, b in ((5, 2, 2, 1), (5, 2, 3, 5), (5, 2, 6, 1),
                       (5, 2, 4, 1), (7, 1, 8, 1)):
        print(f"x={a}/{b}, p={p}, d={d}:", actual_primitive_primes(p, d, a, b, (2, 3, 7, 11)))
    check_wendt()
    check_prescribed_square_orders()

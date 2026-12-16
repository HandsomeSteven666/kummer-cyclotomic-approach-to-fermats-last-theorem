"""Exact checks for the visible harmonic weights, cubic remainders and split primes."""

from math import gcd
from flint import fmpz, fmpz_mod_poly_ctx, fmpz_poly as Poly
from sympy import isprime, primerange


def check_remainders():
    z = Poly([0, 1])
    field = 1+z+z*z
    raw = field
    for n in range(2, 257):
        raw = field*(z*raw.derivative()-(n-1)*raw)
        if n % 2:
            continue
        reciprocal, rem = divmod(raw, (z**3-1)*(z+1))
        assert not rem
        primitive = reciprocal//reciprocal.content()
        m = n-2
        assert primitive.degree() == 2*m
        assert all(primitive[m-j] == primitive[m+j] for j in range(m+1))
        polynomial = Poly([primitive[m]])
        previous, current = Poly([2]), z
        for j in range(1, m+1):
            polynomial += primitive[m+j]*current
            previous, current = current, z*current-previous
        assert polynomial.degree() == m and polynomial(1) != 0
        # Independent integer substitutions check both changes of variables.
        assert sum(polynomial[j]*5**j*2**(m-j) for j in range(m+1)) == primitive(2)
        u = v = w = Poly([])
        for a in reversed(polynomial.coeffs()):
            u, v, w = z*w+a, u+3*w, v
        # Polynomial identity, so this also checks all specializations.
        t = z**3-3*z
        assert polynomial == u(t)+z*v(t)+z*z*w(t)
        if n <= 4:
            assert m < 3
            continue
        assert u and v and w
        divisor = gcd(int(u.resultant(v)), gcd(int(v.resultant(w)), int(w.resultant(u))))
        assert divisor
        for prime in primerange(2, n+2):
            while divisor % prime == 0:
                divisor //= prime
        assert divisor == 1, n
    print("128 even orders through 256; generic triple-root exclusions for all primes p>n+1")


def check_rational_orbits():
    for p in primerange(5, 500):
        order = p-1 if p % 3 == 1 else p+1
        counts = {}
        for x in range(1, p-1):
            phi = (x*x+x+1) % p
            if not phi:
                continue
            t = (2-27*x*x*(x+1)**2*pow(phi, -3, p)) % p
            counts[t] = counts.get(t, 0)+1
        for t in range(p):
            if t in (2, p-2):
                continue
            a, b = 2, t
            for _ in range(order//3):
                a, b = b, (t*b-a) % p
            assert counts.get(t, 0) == (6 if a == 2 else 0)
        assert counts.get(p-2) == 3 and 2 not in counts
        assert len(counts)-1 == (order-6)//6
    print("every rational orbit and all six lifts for primes 5..499")


def check_moments():
    small = 0
    for p in primerange(7, 10000):
        h = p//3
        assert sum(pow(v, -2, p) for v in range(1, h+1)) % p
        small += 1
    print(f"{small} primes 7..9973: both scalar factors and the second moment are nonzero")
    for p in primerange(7, 150):
        h, d = p//3, p//6
        multiplicity = [0]*p
        for r in (h, d):
            for a in range(p):
                if min(3*a % p, -3*a % p) <= r:
                    multiplicity[a] += 1
                if min(a, -a % p) > r:
                    multiplicity[a] += 3
        assert multiplicity[0] == 2 and sum(multiplicity) == 6*p-4-4*(h+d)
        for n in range(2, p-1, 2):
            original = sum(pow(a, -n, p) for a in range(1, h+1))
            weighted = sum(multiplicity[a]*pow(a, -n, p) for a in range(1, p))
            rhs = 12*(pow(2, n-1, p)+1)*(pow(3, n-1, p)-1)*original
            assert (rhs-weighted) % p == 0
    p = 205129
    weights = [pow(a, -2, p) for a in range(1, p//3+1)]
    assert sum(weights) % p == 0
    assert (2**3+1)*(3**3-1)*sum(v*v for v in weights) % p != 0
    print("all even weighted identities for primes below 150; first usable order 4 at p=205129")


def check_translated_polynomials():
    for p, k in ((101, 2), (157, 4)):
        ring = fmpz_mod_poly_ctx(p)
        t = ring([0, 1])
        h, d = p//3, p//6
        g = poly = ring.one()
        for r in (h, d):
            scaled = {(a*pow(3, -1, p)) % p for a in range(-r, r+1)}
            outer = set(range(p))-{a % p for a in range(-r, r+1)}
            for roots, copies in ((scaled, 1), (outer, 3)):
                block = union = ring.one()
                for a in roots:
                    block *= t-a
                for a in {(v-u) % p for v in roots for u in range(k+1)}:
                    union *= t-a
                poly *= block**copies
                g *= union**copies
        assert g(d-k) and g.degree() == poly.degree()+12*k
        for u in range(k+1):
            quotient, rem = divmod(g, poly(t+u))
            assert not rem and quotient.degree() == 12*k
        derivative = g
        for _ in range(12*k+3):
            derivative = derivative.derivative()
        assert derivative and derivative.degree() <= 4*p-1
    print("positive-characteristic derivatives and all shifted common multiples at 101 and 157")


def check_upper_weights():
    # Differences of integer partial sums give a rational interpolation whose
    # construction uses no Bernoulli numbers.
    from fractions import Fraction

    def v3(n):
        count = 0
        while n % 3 == 0:
            n //= 3
            count += 1
        return count

    for m in range(3, 64, 2):
        values = [0]
        for a in range(1, m+1):
            values.append(values[-1]+a**(m-1))
        differences = []
        while values:
            differences.append(values[0])
            values = [b-a for a, b in zip(values, values[1:])]
        for r in (1, 2):
            x, coeff, total = Fraction(-r, 3), Fraction(1), Fraction(0)
            for j, a in enumerate(differences):
                total += coeff*a
                coeff *= (x-j)/(j+1)
            assert total and v3(total.numerator)-v3(total.denominator) == -m-v3(m)
            for p in (101, 103, 127, 131):
                if p % 3 == r:
                    exact = sum(pow(a, -(p-m), p) for a in range(1, p//3+1))
                    assert (total.numerator-total.denominator*exact) % p == 0
    print("62 rational upper-end moments: exact ternary valuations and finite-field checks")


def subgroup(q, order):
    assert (q-1) % order == 0 and isprime(order)
    for a in range(2, q):
        u = pow(a, (q-1)//order, q)
        if u != 1:
            return {pow(u, i, q) for i in range(order)}
    raise AssertionError("missing prime-order subgroup")


def check_split(p, q):
    assert isprime(q) and (q-1) % (3*p*p) == 0
    m = (q-1)//p
    h = subgroup(q, p)
    cubic = subgroup(q, 3)
    delta = next(iter(cubic-{1}))
    power = lambda x: pow(x % q, m, q) == 1
    if not all(power(1+delta*u) for u in h):
        return 0
    b = {0} | {a*u % q for a in cubic-{1} for u in h}
    assert all((x+y) % q == 0 or power(x+y) for x in h|{0} for y in b)
    assert m >= 2*p*p+3*p
    if not all(power(1-u) for u in h-{1}):
        return 1
    a = {0} | {v*u % q for v in cubic for u in h}
    assert all(power(x+y) for x in a for y in a if x != y)
    assert 2*m >= 3*p*(3*p+1)
    if not power(2):
        return 2
    assert m >= (3*p+1)**2-1
    return 3


def check_index_37():
    p = 37
    counts = [0]*4
    for ell in range(6*p*p+1, 10**10+1, 6*p*p):
        if not fmpz(ell).is_prime():
            continue
        counts[0] += 1
        m = (ell-1)//p
        a = 2
        while (u := pow(a, m, ell)) == 1:
            a += 1
        a = 2
        while (delta := pow(a, (ell-1)//3, ell)) == 1:
            a += 1
        if pow(1+delta*u, m, ell) != 1:
            continue
        counts[1] += 1
        if pow(1+delta*u*u, m, ell) != 1:
            continue
        counts[2] += 1
        if all(pow(1+delta*pow(u, j, ell), m, ell) == 1 for j in range(3, p)):
            counts[3] += 1
    assert counts == [170908, 4617, 120, 0]
    print("p=37 through 10^10: progression primes, first entry, two entries, whole row:", counts)


def check_places():
    assert check_split(5, 289951) == 1
    assert check_split(5, 3345451) == 2
    assert check_split(5, 4760251) == 3
    # Find positive examples of the two larger sumsets with an auxiliary
    # power index 2 using cyclic subsets of odd order. This tests the sumset
    # reasoning independently of the cyclotomic source of the local hypotheses.
    found = {False: None, True: None}
    for q in primerange(31, 100000):
        if (q-1) % 30:
            continue
        m = (q-1)//2
        h, cubic = subgroup(q, 5), subgroup(q, 3)
        power = lambda x: pow(x % q, m, q) == 1
        delta = next(iter(cubic-{1}))
        if not all(power(1+delta*u) for u in h) or not all(power(1-u) for u in h-{1}):
            continue
        a = {0} | {v*u % q for v in cubic for u in h}
        assert all(power(x+y) for x in a for y in a if x != y)
        assert m >= len(a)*(len(a)-1)//2
        if power(2):
            assert m >= len(a)**2-1
        found[power(2)] = q
        if all(found.values()):
            break
    assert all(found.values()), found
    print("p=5: actual power-index examples for all three hypotheses, plus square-index checks:", found)


if __name__ == "__main__":
    check_moments()
    check_translated_polynomials()
    check_rational_orbits()
    check_upper_weights()
    check_places()
    check_index_37()
    check_remainders()

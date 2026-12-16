"""Build and check fifth-layer functions in two residue fields using python-flint."""

from math import prod
from random import Random

from flint import fmpz, fmpz_poly, nmod_mat, nmod_poly


class HyperellipticJacobian:
    def __init__(self, p, q, zeta):
        self.p = p
        self.q = q
        self.zeta = zeta
        self.genus = (p - 1) // 2
        self.x = self.poly([0, 1])
        self.f = 1 - 4 * self.x**p
        self.zero = (self.poly([1]), self.poly([]))

    def poly(self, coefficients):
        return nmod_poly(coefficients, self.q)

    def point(self, x, y):
        x, y = int(x), int(y)
        assert (y * y - int(self.f(x))) % self.q == 0
        return (self.x - x, self.poly([y]))

    def monic(self, poly):
        return poly * pow(int(poly[poly.degree()]), -1, self.q)

    def check(self, pair):
        u, v = pair
        assert 0 <= u.degree() <= self.genus and u[u.degree()] == 1
        assert v.degree() < u.degree() and not (self.f - v * v) % u

    def add(self, first, second):
        u1, v1 = first
        u2, v2 = second
        d0, s1, s2 = u1.xgcd(u2)
        d, c, t = d0.xgcd(v1 + v2)
        u = (u1 * u2) // (d * d)
        v = ((c * (s1 * u1 * v2 + s2 * u2 * v1) + t * (v1 * v2 + self.f)) // d) % u
        while u.degree() > self.genus:
            u = self.monic((self.f - v * v) // u)
            v = -v % u
        result = (u, v)
        self.check(result)
        return result

    def multiply(self, n, pair):
        result = self.zero
        while n:
            if n & 1:
                result = self.add(result, pair)
            pair = self.add(pair, pair)
            n //= 2
        return result

    def alpha(self, pair):
        u, v = pair
        inverse = pow(self.zeta, -1, self.q)
        u = u(self.x * inverse) * pow(self.zeta, u.degree(), self.q)
        return (u, v(self.x * inverse))

    def lambda_power(self, n, pair):
        for _ in range(n):
            u, v = self.alpha(pair)
            pair = self.add(pair, (u, -v))
        return pair

    def function(self, pair):
        u, v = pair
        assert (2 * v).gcd(u).is_one()
        # Hensel lift the branch y = v at u = 0, retaining multiplicities.
        lifted = v
        for exponent in range(2, self.p + 1):
            modulus = u**exponent
            g, inv, _ = (2 * lifted).xgcd(modulus)
            assert g.is_one()
            lifted = (lifted + (self.f - lifted * lifted) * inv) % modulus
        assert not (lifted * lifted - self.f) % modulus

        pole = self.p * u.degree()
        bases_a = [self.x**i for i in range(pole // 2 + 1)]
        bases_b = [self.x**i for i in range((pole - self.p) // 2 + 1)]
        bases = bases_a + [lifted * term for term in bases_b]
        columns = [term % modulus for term in bases]
        rows = [[int(column[i]) for column in columns] for i in range(pole)]
        rref, rank = nmod_mat(rows, self.q).rref()
        assert rank == len(bases) - 1
        assert all(int(rref[i, i]) == 1 for i in range(rank))
        coeffs = [-int(rref[i, rank]) for i in range(rank)] + [1]
        a = self.poly(coeffs[: len(bases_a)])
        b = self.poly(coeffs[len(bases_a) :])
        check_function(self, pair, a, b)
        return (a, b)


def check_function(jac, pair, a, b):
    u, v = pair
    # The norm and the specified branch certify all zero multiplicities.
    assert u.gcd(jac.f).is_one()
    assert u.gcd(b).is_one()
    assert not (a + v * b) % u
    assert jac.monic(a * a - jac.f * b * b) == u**jac.p
    assert max(2 * a.degree(), jac.p + 2 * b.degree()) == jac.p * u.degree()


def leading_at_infinity(jac, a, b):
    # With parameter w^g/y, w times the square of the parameter tends to -1/4.
    q = jac.q
    base = pow(-4, -1, q)
    if 2 * a.degree() > jac.p + 2 * b.degree():
        return int(a[a.degree()]) * pow(base, a.degree(), q) % q
    return int(b[b.degree()]) * pow(base, jac.genus + b.degree(), q) % q


def jacobi_order(p, q, zeta):
    """Use the norm of 1 + J(chi,chi) for w^p = t(1-t)."""
    residue_symbol = {pow(zeta, i, q): i for i in range(p)}
    counts = [0] * p
    for t in range(2, q):
        chi = pow(t * (1 - t), (q - 1) // p, q)
        counts[residue_symbol[chi]] += 1
    counts[0] += 1
    return int(fmpz_poly([1] * p).resultant(fmpz_poly(counts)))


def split_primes(p, bound):
    for q in range(p + 1, bound, p):
        if not fmpz(q).is_prime():
            continue
        for base in range(2, q):
            zeta = pow(base, (q - 1) // p, q)
            if zeta != 1:
                break
        order = jacobi_order(p, q, zeta)
        if order % p**5 == 0 and order % p**6:
            yield q, zeta, order


def torsion_example(p, q, zeta, order):
    jac = HyperellipticJacobian(p, q, zeta)
    rng = Random(0)
    prime_to_p = order // p**5
    p1 = jac.point(0, 1)
    for _ in range(200):
        a = jac.zero
        for _ in range(jac.genus):
            while True:
                x = rng.randrange(q)
                f = int(jac.f(x))
                if pow(f, (q - 1) // 2, q) in (0, 1):
                    y = int(fmpz(f).sqrtmod(q))
                    break
            a = jac.add(a, jac.point(x, y))
        a = jac.multiply(prime_to_p, a)
        l4 = jac.lambda_power(4, a)
        if l4 == jac.zero:
            continue
        assert jac.lambda_power(1, l4) == jac.zero
        scale = next(i for i in range(1, p) if jac.multiply(i, l4) == p1)
        a = jac.multiply(scale, a)
        if not (2 * a[1]).gcd(a[0]).is_one():
            continue
        assert jac.lambda_power(4, a) == p1
        assert jac.multiply(p, a) == jac.zero
        return jac, a
    raise RuntimeError("no suitable fifth-layer torsion point found")


def trace_example(jac, a, b, order):
    q, p = jac.q, jac.p
    p1 = jac.point(0, 1)
    # Match the affine equation over the same residue field.
    roots = {}
    for r in range(1, q):
        roots.setdefault(pow(r, p, q), []).append(r)
    for r in range(1, q):
        for s in roots.get((1 - pow(r, p, q)) % q, ()):
            z = -s * pow(r, -1, q) % q
            cycles = [(r, s), (z, pow(r, -1, q)), (pow(s, -1, q), pow(z, -1, q))]
            points = [(x * y % q, (1 - 2 * pow(x, p, q)) % q) for x, y in cycles]
            if len({x for x, _ in points}) != 3:
                continue
            total = jac.zero
            for x, y in points:
                total = jac.add(total, jac.point(x, y))
            projected = jac.multiply(order // p**5, total)
            label = next((i for i in range(p) if jac.multiply(i, p1) == projected), None)
            if label is None or label == 0:
                continue
            values = [(int(a(x)) + y * int(b(x))) % q for x, y in points]
            if not all(values):
                continue
            f_infinity = leading_at_infinity(jac, a, b)
            symbol = pow(prod(values) * pow(f_infinity, -3, q), (q - 1) // p, q)
            if symbol != 1:
                p1_value = (int(a(0)) + int(b(0))) % q
                p1_symbol = pow(p1_value * pow(f_infinity, -1, q), (q - 1) // p, q)
                assert p1_symbol != 1
                exponent = (label * pow(order // p**5, -1, p)) % p
                assert symbol == pow(p1_symbol, exponent, q)
                return r, s, points, label, values, f_infinity, symbol, p1_symbol, exponent
    return None


def coefficients(poly):
    return list(map(int, poly))


def circular_unit_symbol(p, q, zeta, weight):
    value = prod(pow(1 - pow(zeta, i, q), pow(i, weight, p), q) for i in range(1, p))
    return pow(value, (q - 1) // p, q)


def irregular_indices(p):
    """Read B_k/k! from the inverse of (exp(x)-1)/x below degree p-2."""
    assert fmpz(p).is_prime()
    factorial = 1
    terms = []
    for n in range(1, p - 1):
        factorial = factorial * n % p
        terms.append(pow(factorial, -1, p))
    series = nmod_poly(terms, p).inverse_series_trunc(p - 2)
    return [k for k in range(2, p - 1, 2) if series[k] == 0]


def verify_short_divisor_examples():
    p, q = 271, 29
    assert fmpz(p).is_prime() and fmpz(q).is_prime()
    assert pow(q, 3, p) == p - 1 and q % p != p - 1
    assert q**3 + 1 == 90 * p and 3 * 90 < p
    assert [pow(a, p, q) for a in (1, 8, 2)] == [1, 2, q - 3]
    p, q = 16843, 909521
    assert fmpz(q).is_prime() and q + 1 == 54 * p and 3 * 54 < p
    assert irregular_indices(p) == [16840]
    assert irregular_indices(37) == [32]
    assert irregular_indices(7) == []


def main():
    verify_short_divisor_examples()
    for p in (7, 37):
        first_prime = next(split_primes(p, 10_000))
        jac, torsion = torsion_example(p, *first_prime)
        symbols = [circular_unit_symbol(p, jac.q, jac.zeta, j) for j in (2, 4)]
        assert symbols == {7: [1, 125], 37: [1, 1908]}[p]
        a, b = jac.function(torsion)
        print("p, q, zeta, #J:", p, *first_prime, flush=True)
        print("circular unit symbols:", symbols, flush=True)
        print("u, v:", [coefficients(poly) for poly in torsion], flush=True)
        print("a, b:", coefficients(a), coefficients(b), flush=True)
        sample = trace_example(jac, a, b, first_prime[2])
        if p == 7:
            assert sample == (
                10, 199, [(95, 210), (305, 164), (297, 371)], 1,
                [1, 301, 123], 149, 125, 125, 1,
            )
        print("trace sample:", sample, flush=True)


if __name__ == "__main__":
    main()

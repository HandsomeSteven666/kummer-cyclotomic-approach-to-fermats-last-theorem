"""Exact finite checks for the quadratic norm and Lucas divisibility formulas."""

from math import gcd, isqrt, prod


def is_prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n) + 1))


def split_period_checks(p):
    """Test the oriented norm and signs, including at prime-square precision."""
    ell = next(q for q in range(p + 1, 100 * p) if q % p == 1 and is_prime(q))
    modulus = ell * ell
    z = next(
        pow(a, ell * (ell - 1) // p, modulus)
        for a in range(2, ell)
        if pow(a, ell * (ell - 1) // p, ell) != 1
    )
    residues = sorted({i * i % p for i in range(1, p)})
    assert sum(residues) % p == 0 and len(residues) % 2 == 1

    def conjugate_periods(u, v):
        positive = prod((u + pow(z, i, modulus) * v) % modulus for i in residues)
        negative = prod((u + pow(z, -i, modulus) * v) % modulus for i in residues)
        return positive % modulus, negative % modulus

    for b in range(1, 11):
        for c in range(1, 11):
            a = b + modulus
            for triple, sign in [((a, b, c), 1), ((modulus, b, -b), -1)]:
                a1, b1, c1 = triple
                terms = [conjugate_periods(u, v) for u, v in
                         ((a1, b1), (b1, c1), (c1, a1))]
                assert (prod(t[0] for t in terms) - sign * prod(t[1] for t in terms)) % modulus == 0
            left, right = conjugate_periods(a, b)
            assert left == right
    return ell


def lucas_terms(trace, norm, p):
    u0, u1 = 0, 1
    v0, v1 = 2, trace
    for _ in range(1, p):
        u0, u1 = u1, trace * u1 - norm * u0
        v0, v1 = v1, trace * v1 - norm * v0
    assert v1 % trace == 0
    return u1, v1 // trace


def lucas_checks(p):
    count = 0
    orders = set()
    for a in range(1, 25):
        for b in range(1, 13):
            if (a - b) % 2 or (a * a + p * b * b) % 4:
                continue
            norm = (a * a + p * b * b) // 4
            if gcd(norm, 2 * p * a * b) > 1:
                continue
            u, c = lucas_terms(a, norm, p)
            assert u % p == 0 and u % (p * p) != 0 and c % p != 0
            assert gcd(u, b) in (1, p) and gcd(c, a) == 1
            assert gcd(u * c, 6) == 1
            for ell in range(5, 12 * p):
                if ell == p or not is_prime(ell) or (u * c) % ell:
                    continue
                symbol = pow((-p) % ell, (ell - 1) // 2, ell)
                split_sign = 1 if symbol == 1 else -1
                assert (ell - split_sign) % p == 0
                orders.add((split_sign, 'U' if u % ell == 0 else 'C'))
            count += 1
    assert count and orders
    return count, sorted(orders)


def signed_class_checks():
    p = 59
    rows = ((709, -8, 11, 519), (1889, 3, 19, 694), (2243, -27, 7, 663))
    squares = {k * k % p for k in range(1, p)}
    for q, x, y, signed_root in rows:
        assert is_prime(q) and (q - 1) % p == 0
        assert 3 * x * x + x * y + 5 * y * y == q
        assert ((6 * x + y) + y * signed_root) % q == 0
        assert (signed_root ** 2 + p) % q == 0
        assert (6 * x + y) ** 2 + p * y * y == 12 * q
        roots = [t for t in range(2, q) if pow(t, p, q) == 1]
        periods = [sum((1 if i in squares else -1) * pow(t, i, q)
                       for i in range(1, p)) % q for t in roots]
        assert periods.count(signed_root) == periods.count(q - signed_root) == (p - 1) // 2
        print(f"q={q}, oriented class root={signed_root}, each sign has {len(roots) // 2} phases")


if __name__ == '__main__':
    for prime in (7, 11, 19, 23, 31, 43, 59):
        witness_prime = split_period_checks(prime)
        count, orders = lucas_checks(prime)
        if prime >= 19:
            assert 2 ** (prime - 2) > 16 * prime ** 3
        print(f"p={prime}, split modulus={witness_prime}^2, quadratic inputs={count}, local factors={orders}")
    signed_class_checks()

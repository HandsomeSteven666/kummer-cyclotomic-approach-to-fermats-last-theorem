"""Finite checks for first-denominator distributions and the two rank models."""

from functools import lru_cache
from math import gcd, isqrt


def is_prime(number):
    return number > 1 and all(number % d for d in range(2, isqrt(number) + 1))


def units(modulus):
    return [j for j in range(1, modulus) if gcd(j, modulus) == 1]


def prime_divisors(number):
    return [q for q in range(2, number + 1) if number % q == 0 and is_prime(q)]


def has_order(value, order, p):
    return pow(value, order, p) == 1 and all(
        pow(value, order // q, p) != 1 for q in prime_divisors(order)
    )


def fermat_quotient(p, value):
    return (pow(value, p - 1, p * p) - 1) // p


@lru_cache(maxsize=None)
def derivative_value(p, t, j, n):
    return sum(pow(t, a, p) * pow(j + n * a, p - 2, p) for a in range(p)) * pow(
        1 - t, -1, p
    ) % p


def verify_distribution():
    checked = 0
    for p in (11, 19, 37, 73):
        for n in range(2, min(p // 2, 20) + 1):
            for q in prime_divisors(n):
                h = n // q
                for root in range(2, p):
                    t = pow(root, q, p)
                    if t == 1:
                        continue
                    for j in range(h):
                        distribution = sum(
                            pow(root, k, p) * derivative_value(p, t, j + k * h, n)
                            for k in range(q)
                        )
                        assert distribution % p == derivative_value(p, root, j, h)
                        checked += 1
    print(f"{checked} exact distribution identities")


def rank(rows, p):
    basis = {}
    for row in rows:
        row = [x % p for x in row]
        for j in range(len(row)):
            pivot = row[j]
            if pivot == 0:
                continue
            if j not in basis:
                inverse = pow(pivot, -1, p)
                basis[j] = [inverse * x % p for x in row]
                break
            row = [(x - pivot * y) % p for x, y in zip(row, basis[j])]
    return len(basis)


def ordinary_row(n, m):
    return [(-1) ** ((j * pow(n, -1, m) - 1) % m + 1) for j in units(n)]


def mixed_rows(p, n, parameter):
    for m in units(n):
        beta = [j * pow(m, -1, n) % n for j in units(n)]
        yield [
            sign * pow(parameter, index, p) % p
            for sign, index in zip(ordinary_row(n, m), beta)
        ]


def reflection_and_distribution_rows(n):
    indices = units(n)
    for j in indices:
        if j <= n - j:
            yield [int(k == j) + int(k == n - j) for k in indices]
    for q in prime_divisors(n):
        if q == 2:
            continue
        h = n // q
        for j in range(h):
            yield [(-1) ** (k // h) if k % h == j else 0 for k in indices]


def verify_resonant_rank():
    samples = ((13, 6), (17, 4), (37, 18), (41, 10), (97, 24), (257, 8),
               (31, 5), (43, 7), (73, 9), (151, 15))
    for p, n in samples:
        assert is_prime(p) and p > 2 * n
        assert has_order(2, 2 * n, p) or (n % 2 == 1 and has_order(2, n, p))
        rows = list(mixed_rows(p, n, 2)) + list(reflection_and_distribution_rows(n))
        assert rank(rows, p) == len(units(n))
    print(f"{len(samples)} resonant rank checks for odd and even denominators")


def verify_rank_models():
    examples = (
        (457, 8, (1, 109, -109, -1), 255),
        (28126121, 20,
         (-1, 7732625, 7732625, 1, -1, -7732625, -7732625, 1), 16475965),
    )
    for p, n, vector, quotient in examples:
        assert is_prime(p)
        assert fermat_quotient(p, 2) == quotient
        assert any(v % p for v in vector)
        orbit = (p - 1, 2, pow(2, -1, p))
        assert all(pow(u, n, p) != p - 1 for u in orbit)
        plain_rows = [ordinary_row(n, m) for m in range(1, 2 * n) if gcd(m, n) == 1]
        for u in orbit:
            plain_rows.extend(mixed_rows(p, n, u))
        rows = plain_rows + list(reflection_and_distribution_rows(n))
        assert all(sum(a * b for a, b in zip(row, vector)) % p == 0 for row in rows)
        assert rank(rows, p) == len(vector) - 1
        print(f"p={p}, n={n}: rank {len(vector) - 1}, q_p(2)={quotient}")

    assert pow(109, 2, 457) == 456
    assert (2 + 8 * 109 - 32 * 109 - 128) % 457 == 0
    old_vector = (-1, 1, 1, -1, -1, 1)
    h = 6
    row = [(-1) ** (k // h) if k % h == 1 else 0 for k in units(18)]
    assert sum(a * b for a, b in zip(row, old_vector)) == -3


def verify_twisted_fibres():
    for p, n, d in ((97, 12, 4), (193, 24, 6), (257, 16, 8), (401, 20, 10)):
        assert is_prime(p) and d * n < p
        t = next(a for a in range(2, p) if has_order(a, d, p))
        w = [(j * j + j + 1) % p if gcd(j, n) == 1 else 0 for j in range(n)]

        def lifted(index):
            k, j = divmod(index, n)
            return pow(t, -k, p) * w[j] % p

        for q in prime_divisors(d):
            assert n % q == 0
            step = d * n // q
            for b in units(d * n):
                assert sum(lifted((1 + k * step) * b) for k in range(q)) % p == 0
        for q in prime_divisors(n):
            if d % q == 0:
                continue
            h = n // q
            root = pow(t, pow(q, -1, d), p)
            for j in range(h):
                value = sum(pow(root, k, p) * w[j + k * h] for k in range(q))
                for r in range(d):
                    fibre = sum(lifted(j + (r + d * k) * h) for k in range(q))
                    assert fibre % p == pow(root, -r, p) * value % p
    print("Twisted fibre sums agree with lower-denominator rows")


if __name__ == "__main__":
    verify_distribution()
    verify_resonant_rank()
    verify_rank_models()
    verify_twisted_fibres()

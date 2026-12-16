"""First-case exclusions from the real cubic unit of conductor 7."""

import csv
from math import comb, prod
from pathlib import Path

from flint import fmpq, fmpz, fmpz_mat


def times_alpha(v):
    a, b, c = v
    return c, a + 2*c, b - c


def ring_multiply(v, w, modulus):
    columns = v, times_alpha(v), times_alpha(times_alpha(v))
    return tuple(sum(a * b for a, b in zip(row, w)) % modulus for row in zip(*columns))


def alpha_power(exponent, modulus):
    value, base = (1, 0, 0), (0, 1, 0)
    while exponent:
        if exponent % 2:
            value = ring_multiply(value, base, modulus)
        base = ring_multiply(base, base, modulus)
        exponent //= 2
    return value


def cubic_digits(p):
    residues = {1: (0, 1, 0), 2: (-2, 0, 1), 3: (1, -1, -1)}
    frobenius = residues[min(p % 7, (-p) % 7)]
    difference = [a - b for a, b in zip(alpha_power(p, p*p), frobenius)]
    assert all(a % p == 0 for a in difference)
    return tuple(a // p % p for a in difference)


def norm(v):
    matrix = fmpz_mat([list(v), list(times_alpha(v)), list(times_alpha(times_alpha(v)))])
    return int(matrix.det())


def check_prime_terms():
    prime_indices = []
    v = (1, 0, 0)
    for n in range(1, 338):
        v = times_alpha(v)
        value = abs(norm((v[0] - 1, v[1], v[2])))
        if value > 2**64 and fmpz(value).is_prime():
            assert any(cubic_digits(value))
            prime_indices.append(n)
    assert prime_indices == [79, 107, 191, 337]
    print("Prime norm terms above 2^64 through index 337:", prime_indices)


def check_irregular_prime():
    p = 159562251828620181390358590156239282938769
    assert fmpz(p).is_prime() and p % 7 == 5
    assert fmpq.bernoulli(66) == fmpq(9229*p, 64722)
    exponent = p*p + p + 1
    power = alpha_power(exponent, p*p)
    delta = (power[0] - 1, power[1], power[2])
    assert all(a % p == 0 for a in delta)
    divided = tuple(a // p % p for a in delta)
    assert norm(divided) % p != 0
    print("Irregular prime, cubic Frobenius digits:", p, cubic_digits(p))
    print("Norm-one exponent, first digit of each coefficient:", divided)


def check_diagonal_exceptions():
    path = Path(__file__).with_name("first_case_diagonal_exception_factors.csv")
    factors = {}
    with path.open(encoding="utf-8") as f:
        for row in csv.DictReader(f):
            factors.setdefault(int(row["weight"]), []).append((int(row["prime"]), int(row["exponent"])))
    seen = set()
    bell = [1]
    limit = max(factors)
    for n in range(1, limit):
        bell.append(sum(comb(n, j) * b for j, b in enumerate(bell)))
        if (n + 1) not in factors:
            continue
        row = factors[n+1]
        assert all(fmpz(q).is_prime() and exponent >= 1 for q, exponent in row)
        assert prod(q**exponent for q, exponent in row) == bell[n]
        for q, _ in row:
            if q > 500000:
                assert any(cubic_digits(q))
                assert pow(2, q - 1, q*q) != 1
                seen.add(q)
    continuous = 1
    while continuous + 2 in factors:
        continuous += 2
    assert set(factors) == set(range(3, 74, 2)) | {111, 283}
    assert len(seen) == 70 and len(str(max(seen))) == 608
    print("Completely factored odd rows:", len(factors), "continuous through", continuous)
    print("Distinct prime divisors >500000:", len(seen), "largest digits:", len(str(max(seen))))


if __name__ == "__main__":
    check_prime_terms()
    check_irregular_prime()
    check_diagonal_exceptions()

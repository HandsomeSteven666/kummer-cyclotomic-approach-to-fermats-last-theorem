"""Read the published half-sums and check Vandiver's Bernoulli condition."""

import argparse
from collections import Counter
import gzip
from hashlib import md5
from math import isqrt
from pathlib import Path

from verify_half_cyclotomic_bernoulli_digit import AUTHOR_MD5, BOUND
from fermat_hho_wolstenholme_table import odd_primes


def singular_digits(p, k):
    """Direct power sum modulo p^4, independently checked by two multiplier identities."""
    n = k * p
    square = p * p
    fourth = square * square
    bases = [c for c in range(2, 16) if pow(c, k, p) != 1][:2]
    assert len(bases) == 2
    multipliers = [-pow(p, -1, c) % c for c in bases]
    sum_powers = 0
    sums = [0, 0]
    for b in range(1, p):
        sum_powers = (sum_powers + pow(b, n, fourth)) % fourth
        previous_power = pow(b, n-2, square)
        for i, (c, m) in enumerate(zip(bases, multipliers)):
            carry = m * b % c
            sums[i] += carry * previous_power * (2*b - p*carry)
            sums[i] %= square
    assert sum_powers % (p**3) == 0
    digit = sum_powers // (p**3) * pow(k, -1, p) % p
    for c, doubled in zip(bases, sums):
        residue = doubled * pow(2*(pow(c, n, square)-1), -1, square) % square
        assert residue == digit * p
    return bases, digit


def prime_by_division(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


def check_hart_values(table):
    indices = 0
    irregular_primes = 0
    for raw in table:
        fields = raw.partition(b";")[0].split()
        p = int(fields[0])
        if p >= 1000:
            break
        if len(fields) == 1:
            continue
        irregular_primes += 1
        e = next(e for e in range(2, p-1, 2) if prime_by_division(e*p+1))
        q = e*p+1
        w = pow(2, e//2, q)
        assert pow(w, 2, q) != 1 and pow(w, 2*p, q) == 1
        for field in fields[1:]:
            index, data = field.split(b":")
            k = int(index)
            expected_v = int(data.split(b",")[0])
            product = 1
            for a in range(1, (p+1)//2):
                factor = (pow(w, a, q) - pow(w, -a, q)) % q
                product = product * pow(factor, pow(a, p-1-k, p), q) % q
            assert pow(product, e, q) == expected_v
            indices += 1
    assert (irregular_primes, indices) == (64, 81)
    print("Hart product against the published values:", irregular_primes, indices)


def endpoint_check():
    records = []
    for p in range(163577357, BOUND, 2):
        if prime_by_division(p):
            multiplier = next(e for e in range(2, p-1, 2) if prime_by_division(e*p+1))
            records.append((multiplier, p))
    assert len(records) == 34 and max(records) == (92, 163577489)
    print("Buhler-Harvey endpoint:", len(records), max(records))


def scan_table(table):
    digest = md5()
    primes = iter(odd_primes(BOUND))
    expected, last = 2, 0
    counts = Counter()
    zeros, gaps = [], []
    for raw in table:
        digest.update(raw)
        fields = raw.partition(b";")[0].split()
        p = int(fields[0])
        if p <= last:
            counts["replayed"] += 1
            continue
        if expected < p:
            omitted = 0
            first = expected
            while expected < p:
                end = expected
                omitted += 1
                expected = next(primes)
            gaps.append((first, end, omitted))
        assert expected == p
        expected = next(primes, BOUND)
        last = p
        counts["distinct_primes_including_two"] += 1
        counts["irregular_primes"] += int(len(fields) > 1)
        for field in fields[1:]:
            index, data = field.split(b":")
            k = int(index)
            _, s, t = map(int, data.split(b","))
            assert 2 <= k <= p-3 and k % 2 == 0 and 0 <= s < p and 0 <= t < p
            counts["irregular_pairs"] += 1
            if ((1-k)*s + k*t) % p == 0:
                zeros.append((p, k))
    assert expected == BOUND and digest.hexdigest() == AUTHOR_MD5
    assert gaps == [(63917461, 64984559, 59200), (153567569, 153660851, 5000)]
    assert zeros == [(130811, 52324), (599479, 359568), (2010401, 1234960)]
    assert counts == dict(distinct_primes_including_two=9099631, irregular_primes=3579130,
                          irregular_pairs=4546287, replayed=64200)
    print(dict(counts), gaps, flush=True)
    for (p, k), expected_digit in zip(zeros, (113879, 594742, 2008864)):
        assert pow(2, k, p) == 1
        bases, digit = singular_digits(p, k)
        assert digit == expected_digit
        print(p, k, bases, digit, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("to163_gz", type=Path)
    data_file = parser.parse_args().to163_gz
    with gzip.open(data_file, "rb") as source:
        check_hart_values(source)
    with gzip.open(data_file, "rb") as source:
        scan_table(source)
    endpoint_check()

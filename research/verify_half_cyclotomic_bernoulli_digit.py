"""Scan Buhler–Harvey's To163.gz and optionally compare its indices with HHO."""

import argparse
from collections import Counter
from contextlib import ExitStack
import gzip
import hashlib
import json
from pathlib import Path
import tarfile

from fermat_hho_wolstenholme_table import odd_primes


BOUND = 39 * 2**22
AUTHOR_MD5 = "a9b0eb7c97a5e9d2163936ea145d70a6"


def read_hho(stack, path):
    if path is None:
        return None
    archive = stack.enter_context(tarfile.open(path, "r|bz2"))
    for member in archive:
        if member.name == "twobillion/indices.txt":
            return archive.extractfile(member)
    raise ValueError("HHO indices are missing")


def checked_digits(p, r, s, t):
    if not (2 <= r <= p-3 and r % 2 == 0 and 0 <= s < p and 0 <= t < p):
        raise ValueError((p, r, s, t))
    half_digit = ((3-2*r)*s + (2*r-1)*t) % p
    if p < 2000:
        mod = p*p
        k = r + (p-1)*((r-(p+1)//2) % p)
        for exponent, expected in ((r-1, s), (r+p-2, t), (k-1, half_digit*pow(2,-1,p) % p)):
            observed = sum(pow(a,exponent,mod) for a in range(1,(p+1)//2)) % mod
            assert observed == p*expected, (p, r, exponent)
    return half_digit


def bernoulli_second_digit(p, r, c):
    """Evaluate the Voronoi congruence modulo p², grouping a=x+py by x."""
    n = p*p
    k = r + (p-1)*((r-(p+1)//2) % p)
    scale = (pow(c, k, n)-1) % n
    if scale % p == 0:
        raise ValueError("choose c with c^r different from one modulo p")
    weighted = 0
    for x in range(1, p):
        count = 0
        total_y = 0
        for step in range(1, c):
            lower = max(0, min(p, (step*n - c*x + c*p - 1)//(c*p)))
            count += p-lower
            total_y += (p-lower)*(p-1+lower)//2
        power = pow(x, k-2, n)
        weighted += power*(x*count + p*((k-1)*total_y % p)) % n
    value = weighted*k*pow(c,k-1,n)*pow(scale,-1,n) % n
    assert value % p == 0
    return value//p


def scan(path, hho_path):
    digest = hashlib.md5()
    histogram = Counter()
    residue_classes = Counter()
    first_interval = Counter()
    missing_histogram = Counter()
    cubic_subfield_rank = Counter()
    gaps = []
    repeated_rows = 0
    repeat_records = {}
    survivors = []
    single_hits = []
    primes = iter(odd_primes(BOUND))
    expected = 2
    rows = 0
    last_prime = 0
    with ExitStack() as stack:
        table = stack.enter_context(gzip.open(path, "rb"))
        hho = read_hho(stack, hho_path)
        for raw in table:
            digest.update(raw)
            entries = raw.partition(b";")[0].split()
            p = int(entries[0])
            rows += 1
            # Two stretches of the authors' released file are replayed.
            if p < expected:
                assert repeat_records[p] == raw, (p, "inconsistent repeated row")
                repeated_rows += 1
                continue
            if 62855957 <= p <= 63917459 or 153189437 <= p <= 153284431:
                repeat_records[p] = raw
            if expected < p:
                first = expected
                count = 0
                while expected < p:
                    if hho is not None:
                        fields = list(map(int, hho.readline().split()))
                        assert fields[0] == expected
                        missing_histogram[len(fields)-1] += 1
                    last_missing = expected
                    count += 1
                    expected = next(primes)
                gaps.append((first, last_missing, count))
            assert expected == p
            last_prime = p
            expected = next(primes, BOUND)
            digits = []
            indices = []
            for item in entries[1:]:
                key, record = item.split(b":")
                r = int(key)
                _, s, t = map(int, record.split(b","))
                indices.append(r)
                digits.append(checked_digits(p, r, s, t))
            assert indices == sorted(set(indices))
            if hho is not None and p != 2:
                assert list(map(int, hho.readline().split())) == [p, *indices], (p, indices)
            histogram[len(indices)] += 1
            if len(indices) == 2:
                residue_classes[p % 3] += 1
                if p % 3 == 1:
                    cubic_subfield_rank[sum(r % 3 == 1 for r in indices)] += 1
                if not gaps:
                    first_interval[p % 3] += 1
                passing = [r for r, digit in zip(indices, digits) if digit == 0]
                if passing:
                    single_hits.append((p, passing))
                if len(passing) == 2:
                    survivors.append((p, indices))
    assert expected == BOUND and len(repeat_records) == repeated_rows
    assert digest.hexdigest() == AUTHOR_MD5
    second_digits = []
    for p, passing in single_hits:
        for r in passing:
            bases = [c for c in range(2, 20) if pow(c,r,p) != 1][:2]
            digits = [bernoulli_second_digit(p,r,c) for c in bases]
            assert len(digits) == 2 and digits[0] == digits[1]
            second_digits.append((p,r,bases,digits[0]))
    return dict(rows=rows, endpoint=BOUND, last_prime=last_prime, md5=digest.hexdigest(),
                histogram=histogram, rank_two_by_mod_three=residue_classes,
                rank_two_1_mod_three_by_subfield_rank=cubic_subfield_rank,
                repeated_rows=repeated_rows, gaps=gaps, missing_histogram=missing_histogram,
                first_interval_rank_two_by_mod_three=first_interval,
                rank_two_any_digit_zero=single_hits, rank_two_both_digits_zero=survivors,
                direct_bernoulli_second_digits=second_digits,
                compared_with_hho=hho_path is not None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("to163_gz", type=Path)
    parser.add_argument("--hho", type=Path,
                        help="HHO tar.bz2 or a prefix containing all indices up to the bound")
    args = parser.parse_args()
    print(json.dumps(scan(args.to163_gz, args.hho), indent=2))

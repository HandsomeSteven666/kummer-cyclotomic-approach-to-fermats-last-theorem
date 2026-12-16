"""Check first-case multiplicative orders and the additional diagonal rows.

Requires python-flint. With no flag only the two small local CSVs are read.
With --cunningham DIR the two pinned source tables are read from DIR, and
retrieved with a digest check when missing. --joint runs the integer-only
100000 joint-order enumeration.
"""

import argparse
import csv
import hashlib
import json
from collections import defaultdict
from math import comb, prod
from pathlib import Path
from urllib.request import urlopen

from flint import fmpz


HERE = Path(__file__).resolve().parent
COMMIT = "dff2e282ff15399b16b4fb840a410aa2a37076b7"
DIGEST = {
    "-": "ba4b26c692c25808e173f9b64e29c315e9c50c0198a1ad25c88dd237d2257f1c",
    "+": "6c6c2698354a5946d249c679e82bd95dc33a7e01ad49dc3384de88590b8ea177",
}


def factor_rows(filename, key, power):
    rows = defaultdict(list)
    with (HERE / filename).open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            q, k = int(row["prime"]), int(row[power])
            assert q >= 2 and k > 0
            rows[int(row[key])].append((q, k))
    return rows


def diagonal():
    rows = factor_rows("first_case_additional_diagonal_factors.csv", "weight", "exponent")
    bell = [1]
    for n in range(1, max(rows)):
        bell.append(sum(comb(n, j) * value for j, value in enumerate(bell)))
    tested = set()
    for m, factors in rows.items():
        assert prod(q**k for q,k in factors) == bell[m-1]
        for q, _ in factors:
            assert fmpz(q).is_prime()
            if q > 500000:
                assert pow(2, q-1, q*q) != 1
                tested.add(q)
    print("Additional weights", sorted(rows), "distinct factors >500000", len(tested),
          "largest decimal length", len(str(max(tested))))
    assert sorted(rows) == [75, 77, 79, 81, 83, 87, 89, 91, 93, 97, 99, 101,
                            123, 209, 335, 369]
    assert len(tested) == 52 and len(str(max(tested))) == 829


def read_pinned_table(directory, sign):
    filename = f"pmain422_table2{sign}.json"
    path = directory / filename
    if path.is_file():
        data = path.read_bytes()
    else:
        url = ("https://raw.githubusercontent.com/postvakje/"
               f"Reformatted-Cunningham-Project-tables/{COMMIT}/{filename}")
        with urlopen(url, timeout=60) as stream:
            data = stream.read()
    assert hashlib.sha256(data).hexdigest() == DIGEST[sign]
    table = json.loads(data)[f"table2{sign}_data"]
    return {int(n): factors for n, factors in table.items()}


def cunningham(directory):
    orders, primes = set(), set()
    for sign in ("-", "+"):
        rows = read_pinned_table(directory, sign)
        if sign == "-":
            extra = factor_rows("first_case_extra_cunningham_rows.csv", "exponent",
                                "multiplicity")
            for n, factors in extra.items():
                assert n not in rows
                rows[n] = [q for q,k in factors for _ in range(k)]
        for n, factors in rows.items():
            expected = 2**n + (1 if sign == "+" else -1)
            assert all(q > 1 for q in factors) and prod(factors) == expected
            primes.update(factors)
            cap = n if sign == "-" else 2*n
            orders.update(d for d in range(1, cap+1)
                          if cap % d == 0 and (sign == "-" or n % d != 0))
    assert all(fmpz(q).is_prime() for q in sorted(primes, reverse=True))
    assert {q for q in primes if pow(2, q-1, q*q) == 1} == {1093}
    assert (pow(3,1092,1093**2)-1)//1093 == 312
    assert len(orders) == 2341 and max(orders) == 5988
    assert next(n for n in range(1, max(orders)) if n not in orders) == 1229
    assert len(primes) == 10782 and sum(q > 2**64 for q in primes) == 5475
    assert len(str(max(primes))) == 431
    print("10782 prime factors, 5475 above 2**64; 2341 excluded orders, "
          "all orders 1..1228; largest listed order 5988")


def joint():
    limit = 100000
    a = b = fmpz(1)
    primitive = [fmpz(0)]
    for _ in range(limit):
        a *= 2
        b *= 3
        primitive.append((a-1).gcd(b-1))
    for n in range(1, limit+1):
        part = primitive[n]
        if part == 1:
            continue
        for multiple in range(2*n, limit+1, n):
            assert primitive[multiple] % part == 0
            primitive[multiple] //= part
    found = {}
    for n, part in enumerate(primitive[1:], 1):
        factors = part.factor()
        assert prod(q**k for q,k in factors) == part
        for q, k in factors:
            assert q.is_prime()
            q = int(q)
            if n % q == 0:
                continue
            assert k == 1 and q not in found and (q-1) % n == 0
            assert pow(2,n,q) == pow(3,n,q) == 1
            for ell, _ in fmpz(n).factor():
                m = n//int(ell)
                assert pow(2,m,q) != 1 or pow(3,m,q) != 1
            assert pow(2,n,q*q) != 1 or pow(3,n,q*q) != 1
            found[q] = n
    assert len(found) == 14856 and max(found) == 2839915919
    assert found[max(found)] == 83719 and max(primitive) == 1860411020004029131741
    print("14856 primes with joint order <=100000, all primitive valuations one; "
          "largest prime 2839915919 has joint order 83719")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cunningham", type=Path, metavar="DIRECTORY")
    parser.add_argument("--joint", action="store_true")
    args = parser.parse_args()
    diagonal()
    if args.cunningham is not None:
        cunningham(args.cunningham)
    if args.joint:
        joint()

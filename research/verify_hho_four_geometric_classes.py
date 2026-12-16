"""Verify the four-class criterion against all HHO rows of rank at least six."""

import argparse
import csv
import hashlib
from collections import Counter
from itertools import combinations
from pathlib import Path

from fermat_hho_wolstenholme_table import AUTHOR_MD5, PUBLISHED_COUNTS, scan_archive


CERTIFICATE = Path(__file__).with_name("hho_four_geometric_classes.csv")
ARCHIVE_HASH = "5f65daf864e58adf3a7eaceed7a0fc6443de5250b607700d93b95c4d9206f5ca"
FIELDS = ("p", "indices", "selected", "block", "initial", "rule", "J_upper", "J_limit")


def upper(r):
    return 1 + max(2, 2 * ((r - 2) // 12))


def disjoint(rows):
    return all(y - x > upper(y) - 3 for x, y in zip(rows, rows[1:]))


def cost(selected, block, initial, rule):
    """Return the cost of the rows specified by a single witness."""
    if not block:
        assert rule == "heads" and not initial and disjoint(selected)
        return sum(map(upper, selected))
    assert 1 <= block <= min(4, len(selected))
    last = selected[:block]
    assert disjoint(selected[block - 1:])
    assert tuple(x for x in last if x in initial) == initial
    if rule == "heads":
        assert disjoint(initial)
        best = sum(map(upper, initial))
    else:
        assert rule == "pair" and len(initial) == 2
        best = max(initial)
    rest = [r for r in last if r not in initial]
    n = len(rest)
    return sum(map(upper, selected[block:])) + best + sum(rest) - n * (n + 2)


def limit(prime, rank, size):
    # J-size is the univariate degree bound, and p-7 is a uniform root count.
    return (size - rank + 4) * (prime - 7) + 3 * size


def find_witness(prime, indices):
    rank = len(indices)
    for size in range(rank - 3, rank + 1):
        cutoff = limit(prime, rank, size)
        for selected in combinations(indices, size):
            if disjoint(selected):
                bound = cost(selected, 0, (), "heads")
                if bound < cutoff:
                    return selected, 0, (), "heads", bound, cutoff
    for size in range(rank - 3, rank + 1):
        cutoff = limit(prime, rank, size)
        for selected in combinations(indices, size):
            for block in range(min(4, size), 0, -1):
                if not disjoint(selected[block - 1:]):
                    continue
                for k in range(block + 1):
                    for initial in combinations(selected[:block], k):
                        if disjoint(initial):
                            rule = "heads"
                        elif k == 2:
                            rule = "pair"
                        else:
                            continue
                        bound = cost(selected, block, initial, rule)
                        if bound < cutoff:
                            return selected, block, initial, rule, bound, cutoff
    raise ValueError(f"No witness at p={prime}, indices={indices}")


def scan_high_rows(table):
    counts = Counter()
    high = []
    digest = hashlib.md5()
    size = 0
    tail = b""
    while chunk := table.read(2**20):
        size += len(chunk)
        digest.update(chunk)
        lines = (tail + chunk).split(b"\n")
        tail = lines.pop()
        for line in lines:
            fields = line.split()
            h = len(fields) - 1
            counts[h] += 1
            if h >= 6:
                p, *r = map(int, fields)
                high.append((p, tuple(r)))
    assert not tail and digest.hexdigest() == AUTHOR_MD5
    assert sorted(counts.values()) == sorted(PUBLISHED_COUNTS)
    assert all(counts[h] == n for h, n in enumerate(PUBLISHED_COUNTS))
    return {"high": high, "indices_bytes": size}


def write_certificate(rows):
    output = []
    for p, indices in rows:
        selected, block, initial, rule, bound, cutoff = find_witness(p, indices)
        output.append((p, " ".join(map(str, indices)), " ".join(map(str, selected)),
                       block, " ".join(map(str, initial)), rule, bound, cutoff))
    with CERTIFICATE.open("w", encoding="ascii", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(FIELDS)
        writer.writerows(output)


def verify_certificate():
    high = []
    counts = Counter()
    previous = 0
    with CERTIFICATE.open(encoding="ascii", newline="") as stream:
        reader = csv.DictReader(stream)
        assert tuple(reader.fieldnames) == FIELDS
        for row in reader:
            p = int(row["p"])
            indices, selected, initial = (tuple(map(int, row[key].split()))
                                          for key in ("indices", "selected", "initial"))
            assert previous < p and indices == tuple(sorted(set(indices)))
            assert all(r % 2 == 0 and 4 <= r <= p - 3 for r in indices)
            assert tuple(r for r in indices if r in selected) == selected
            h, size, block = len(indices), len(selected), int(row["block"])
            assert 6 <= h <= 9 and h - 3 <= size <= h
            assert cost(selected, block, initial, row["rule"]) == int(row["J_upper"])
            assert limit(p, h, size) == int(row["J_limit"])
            assert int(row["J_upper"]) < int(row["J_limit"])
            high.append((p, indices))
            counts[h, bool(block), size] += 1
            previous = p
    assert Counter(len(rs) for _, rs in high) == {6: 1384, 7: 86, 8: 4, 9: 1}
    return high, counts


def verify_five_class_short_proof(rows):
    """Use the elementary half-index bound and the fifth geometric class."""
    def half(r):
        return (r - 1) // 2

    def earlier(r, other):
        return r - other > half(r) - 3

    counts = Counter()
    for prime, indices in rows:
        h = len(indices)
        if h <= 6:
            continue
        k = h - 4
        cutoff = prime - 7 + 3 * k
        if prime == 717636389:
            a, b, c, d = indices[:4]
            assert k == 4 and earlier(d, b) and earlier(b, a)
            bound = half(a) + half(b) + half(d) + c - 3
            assert bound == 710191912
            rule = "three_heads"
        elif prime == 1767218027:
            a, b, c, d, _, outside = indices[:6]
            assert k == 5 and earlier(outside, d)
            bound = half(outside) + a + b + max(c, d) - 8
            assert bound == 1596974265
            rule = "one_head_and_four_columns"
        else:
            assert k in (3, 4)
            chosen = indices[:k]
            bound = sum(chosen[:-2]) + chosen[-1] - k * (k - 2)
            rule = "last_pair"
        assert bound < cutoff
        counts[h, rule] += 1
    assert counts == {(7, "last_pair"): 86, (8, "last_pair"): 3,
                      (8, "three_heads"): 1, (9, "one_head_and_four_columns"): 1}
    return counts


def verify_six_direction_proof(rows):
    """Check the five remaining rows after the rank-seven theorem."""
    bounds = {}
    for prime, indices in rows:
        k = len(indices) - 5
        if k < 3:
            continue
        assert k in (3, 4)
        chosen = indices[:k]
        bound = sum(chosen[:-2]) + chosen[-1] - k * (k - 2)
        cutoff = prime - 7 + 3 * k
        assert bound < cutoff
        bounds[prime] = (bound, cutoff)
    assert len(bounds) == 5
    return bounds


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    source = None
    if args.archive:
        with args.archive.open("rb") as stream:
            report = scan_archive(stream, scan_high_rows)
        assert report["archive_sha256"] == ARCHIVE_HASH
        source = report["high"]
    if args.write:
        if source is None:
            parser.error("--write requires --archive")
        write_certificate(source)
    rows, counts = verify_certificate()
    if source is not None:
        assert rows == source
    print("Certified high-rank prime rows:", len(rows))
    print("Counts by (rank, block required, minor size):", sorted(counts.items()))
    print("Five-class check without a Hecke bound on the first row:",
          sorted(verify_five_class_short_proof(rows).items()))
    print("Six-direction check (prime, upper bound and strict cutoff):",
          sorted(verify_six_direction_proof(rows).items()))
    print("Total odd primes covered:", sum(PUBLISHED_COUNTS[:6]) + len(rows))


if __name__ == "__main__":
    main()

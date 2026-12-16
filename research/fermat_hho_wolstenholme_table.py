"""Scan the Hart--Harvey--Ong source archive. Give its path, or - for standard input."""

import argparse
import bz2
from contextlib import nullcontext
import hashlib
import json
from math import isqrt
from pathlib import Path
import re
import sys
import tarfile


BOUND = 2**31
AUTHOR_MD5 = "1058f8add5f70c71d578c7cd87e00a7e"
# Hart, Harvey and Ong, Irregular primes to two billion, Table 2.
PUBLISHED_COUNTS = [63751120, 31873681, 7963496, 1326171, 165211, 16410, 1384, 86, 4, 1]
SOURCE = "https://web.maths.unsw.edu.au/~davidharvey/research/twobillion.tar.bz2"


class ArchiveReader:
    def __init__(self, source):
        self.source = source
        self.size = 0
        self.sha256 = hashlib.sha256()

    def read(self, size=-1):
        data = self.source.read(size)
        self.size += len(data)
        self.sha256.update(data)
        return data


def odd_primes(bound):
    """Segmented sieve of the odd primes strictly below bound."""
    root = isqrt(bound - 1)
    small = bytearray(b"\x01") * (root + 1)
    for p in range(2, isqrt(root) + 1):
        if small[p]:
            small[p*p::p] = bytes(1 + (root - p*p) // p)
    divisors = [p for p in range(3, root + 1, 2) if small[p]]
    segment = 2**20
    for low in range(3, bound, 2 * segment):
        high = min(bound, low + 2 * segment)
        flags = bytearray(b"\x01") * ((high - low + 1) // 2)
        for p in divisors:
            if p*p >= high:
                break
            first = max(p*p, ((low + p - 1) // p) * p)
            if first % 2 == 0:
                first += p
            start = (first - low) // 2
            if start < len(flags):
                flags[start::p] = bytes(1 + (len(flags) - 1 - start) // p)
        for match in re.finditer(b"\x01", flags):
            yield low + 2 * match.start()


def scan_indices(table):
    sha256 = hashlib.sha256()
    md5 = hashlib.md5()
    counts = [0] * len(PUBLISHED_COUNTS)
    primes = odd_primes(BOUND)
    hits = []
    total_bytes = 0
    last_prime = None
    partial = b""
    while data := table.read(2**20):
        sha256.update(data)
        md5.update(data)
        total_bytes += len(data)
        rows = (partial + data).split(b"\n")
        partial = rows.pop()
        for row in rows:
            fields = row.split()
            p = next(primes, None)
            if not fields or int(fields[0]) != p:
                raise ValueError(f"Prime column mismatch, expected {p}, got {row!r}")
            k = len(fields) - 1
            if k >= len(counts):
                raise ValueError(f"Unexpected index of irregularity at {p}")
            counts[k] += 1
            previous = 0
            for entry in fields[1:]:
                index = int(entry)
                if index % 2 or not previous < index <= p - 3:
                    raise ValueError(f"Invalid Bernoulli index at {p}: {entry!r}")
                previous = index
            if k and previous == p - 3:
                hits.append({"p": p, "indices": list(map(int, fields[1:]))})
            last_prime = p
    if partial or next(primes, None) is not None:
        raise ValueError("Incomplete prime table or missing final newline")
    if counts != PUBLISHED_COUNTS or md5.hexdigest() != AUTHOR_MD5:
        raise ValueError("Disagreement with the authors' table or checksum")
    return {
        "indices_file": "twobillion/indices.txt",
        "indices_bytes": total_bytes,
        "indices_md5": md5.hexdigest(),
        "indices_sha256": sha256.hexdigest(),
        "first_prime": 3,
        "last_prime": last_prime,
        "odd_prime_rows_checked_by_segmented_sieve": sum(counts),
        "irregular_primes": sum(counts[1:]),
        "irregular_pairs": sum(k * count for k, count in enumerate(counts)),
        "rows_by_index_of_irregularity_starting_at_zero": counts,
        "matches_for_r_equal_to_p_minus_3": hits,
    }


def scan_archive(source, table_scanner=scan_indices):
    reader = ArchiveReader(source)
    readme = False
    result = None
    with bz2.BZ2File(reader) as uncompressed:
        with tarfile.open(fileobj=uncompressed, mode="r|", bufsize=2**17) as archive:
            for member in archive:
                if member.name == "twobillion/readme.txt":
                    if readme or AUTHOR_MD5.encode() not in archive.extractfile(member).read():
                        raise ValueError("Unexpected source readme")
                    readme = True
                elif member.name == "twobillion/indices.txt":
                    if result is not None:
                        raise ValueError("Duplicate table")
                    result = table_scanner(archive.extractfile(member))
                    if result["indices_bytes"] != member.size:
                        raise ValueError("Member size mismatch")
        # Reach the bzip2 end marker even if tar ended before the final padding.
        while uncompressed.read(2**20):
            pass
    if not readme or result is None:
        raise ValueError("Archive lacks the source readme or table")
    return {
        "archive_url": SOURCE,
        "archive_bytes": reader.size,
        "archive_sha256": reader.sha256.hexdigest(),
        "exclusive_bound": BOUND,
        **result,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", help="twobillion.tar.bz2 or -")
    parser.add_argument("--output", type=Path, help="also write the result as UTF-8 JSON")
    args = parser.parse_args()
    stream = nullcontext(sys.stdin.buffer) if args.archive == "-" else open(args.archive, "rb")
    with stream as source:
        report = json.dumps(scan_archive(source), indent=2) + "\n"
    if args.output:
        args.output.write_text(report, encoding="utf-8")
    sys.stdout.write(report)


if __name__ == "__main__":
    main()

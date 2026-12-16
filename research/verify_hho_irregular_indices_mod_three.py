"""Count Bernoulli indices r=1 modulo 3 at p=1 modulo 3 in the HHO source table."""

import argparse
import hashlib
import json
from pathlib import Path

from fermat_hho_wolstenholme_table import AUTHOR_MD5, BOUND, PUBLISHED_COUNTS, odd_primes, scan_archive


PREVIOUS_CONTIGUOUS_BOUND = 163_635_007


def scan_rows(table):
    digest = hashlib.md5()
    sha256 = hashlib.sha256()
    data_bytes = 0
    totals = [0] * len(PUBLISHED_COUNTS)
    by_rank = [[0] * (k + 1) for k in range(len(totals))]
    extra_in_contiguous_range = [0] * len(totals)
    examples = {}
    expected = odd_primes(BOUND)
    tail = b""
    last_prime = None
    while block := table.read(2**20):
        digest.update(block)
        sha256.update(block)
        data_bytes += len(block)
        lines = (tail + block).split(b"\n")
        tail = lines.pop()
        for line in lines:
            fields = line.split()
            prime = int(fields[0])
            if prime != next(expected, None):
                raise ValueError(f"Unexpected prime {prime}")
            rank = len(fields) - 1
            totals[rank] += 1
            previous = 0
            count = 0
            for field in fields[1:]:
                index = int(field)
                if index % 2 or not previous < index <= prime - 3:
                    raise ValueError(f"Invalid Bernoulli index at {prime}")
                count += index % 3 == 1
                previous = index
            if prime % 3 == 1:
                by_rank[rank][count] += 1
                key = f"{rank},{count}"
                if rank >= 2 and key not in examples:
                    examples[key] = {"p": prime, "indices": list(map(int, fields[1:]))}
            if prime < PREVIOUS_CONTIGUOUS_BOUND and rank >= 3:
                if prime % 3 != 1 or count >= 2:
                    extra_in_contiguous_range[rank] += 1
            last_prime = prime
    if tail or next(expected, None) is not None or totals != PUBLISHED_COUNTS:
        raise ValueError("Source table is incomplete or differs from Table 2")
    if digest.hexdigest() != AUTHOR_MD5 or last_prime != BOUND - 1:
        raise ValueError("Source table failed checksum or endpoint check")
    return {
        "indices_bytes": data_bytes,
        "indices_md5": digest.hexdigest(),
        "indices_sha256": sha256.hexdigest(),
        "prime_rows_checked": sum(totals),
        "irregular_pairs": sum(k * n for k, n in enumerate(totals)),
        "all_primes_by_rank": totals,
        "p_1_mod_3_by_rank_and_number_of_r_1_mod_3": by_rank,
        "ordinary_rank_at_most_two": sum(totals[:3]),
        "cubic_subfield_rank_at_most_one_and_ordinary_rank_at_least_three":
            sum(row[0] + row[1] for row in by_rank[3:]),
        "previous_contiguous_exclusive_bound": PREVIOUS_CONTIGUOUS_BOUND,
        "additional_primes_in_previous_contiguous_range_by_rank": extra_in_contiguous_range,
        "minimum_examples_by_rank_and_number_of_r_1_mod_3": examples,
    }


def check_prefix(archive_path):
    import tarfile
    from verify_second_case_involution_descent import bernoulli_indices

    checked = 0
    rank_two = [0, 0, 0]
    with tarfile.open(archive_path, mode="r|bz2") as archive:
        for member in archive:
            if member.name != "twobillion/indices.txt":
                continue
            for row in archive.extractfile(member):
                prime, *indices = map(int, row.split())
                if prime > 10_000:
                    break
                if indices != bernoulli_indices(prime):
                    raise ValueError(f"Direct Bernoulli recomputation failed at {prime}")
                checked += 1
                if prime % 3 == 1 and len(indices) == 2:
                    rank_two[sum(r % 3 == 1 for r in indices)] += 1
            break
    if checked != 1228 or rank_two != [32, 12, 2]:
        raise ValueError("Prefix class counts failed")
    return {"odd_primes_below_10000": checked, "rank_two_prefix_counts": rank_two}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    with args.archive.open("rb") as source:
        result = scan_archive(source, scan_rows)
    if result["archive_sha256"] != "5f65daf864e58adf3a7eaceed7a0fc6443de5250b607700d93b95c4d9206f5ca":
        raise ValueError("Archive differs from the previously checked copy")
    print(check_prefix(args.archive))
    if args.output:
        args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(result["p_1_mod_3_by_rank_and_number_of_r_1_mod_3"])


if __name__ == "__main__":
    main()

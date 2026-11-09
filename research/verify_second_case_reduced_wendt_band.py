"""Independently verify the finite band containing the new Wendt examples."""

import argparse
import hashlib
import json
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from sympy import primerange

import verify_second_case_depth_half_sum_band as archive
from verify_second_case_depth_quotient_band import run_pairs


ROOT = Path(__file__).resolve().parent
LOWER, UPPER = 163_605_023, 163_625_000


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cxx", default="g++")
    parser.add_argument("--workers", type=int, default=12)
    parser.add_argument("--cached-band", type=Path)
    args = parser.parse_args()
    assert args.workers > 0
    preceding = json.loads((ROOT/"second_case_depth_involution_gap_checks.json").read_text(
        encoding="utf-8"
    ))
    if args.cached_band:
        band = json.loads(args.cached_band.read_text(encoding="utf-8"))
    else:
        archive.LOWER, archive.UPPER = LOWER, UPPER
        band = archive.published_band()
    rows = band["rows"]
    assert preceding["next_prime"] == rows[0][0] == LOWER
    assert band["previous"] < LOWER <= UPPER < band["next"]
    assert [band["previous"], *(p for p, *_ in rows), band["next"]] == list(
        primerange(band["previous"], band["next"]+1)
    )
    for p, *indices in rows:
        assert indices == sorted(set(indices))
        assert all(4 <= k <= p-3 and k % 2 == 0 and pow(2, k, p) != 1 for k in indices)
    tasks = [[(p, k) for k in indices] for p, *indices in rows if indices]
    assert len(rows) == 1059 and sum(map(len, tasks)) == 550
    print(f"{len(rows)} primes and {sum(map(len, tasks))} irregular pairs.", flush=True)
    with tempfile.TemporaryDirectory() as temp, ThreadPoolExecutor(args.workers) as pool:
        binary = Path(temp)/"depth.exe"
        subprocess.run([args.cxx, "-std=c++17", "-O3", "-Wall", "-Wextra",
                        str(ROOT/"second_case_depth_quotient_band.cpp"), "-o", str(binary)],
                       check=True)

        def check(pairs):
            values = run_pairs(binary, pairs)
            assert run_pairs(binary, pairs, carry=True) == values
            return values

        values = []
        for i, result in enumerate(pool.map(check, tasks), 1):
            values.extend(result)
            if i % 50 == 0:
                print(f"{i}/{len(tasks)} irregular prime rows checked twice.", flush=True)
    assert len(values) == 550 and all(value for _, _, value in values)
    sources = (Path(__file__).name, "second_case_depth_quotient_band.cpp", "second_case_depth_sparse.cpp",
               "verify_second_case_depth_quotient_band.py", "verify_second_case_depth_half_sum_band.py",
               "second_case_depth_involution_gap_checks.json")
    result = {"lower": LOWER, "upper": UPPER, "next_prime": band["next"], "prime_count": len(rows),
              "independent_carry_checks": len(values), "depth_digits": values, "published_band": band,
              "archive_url": archive.URL, "archive_range": archive.BYTE_RANGE,
              "sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in sources}}
    (ROOT/"second_case_reduced_wendt_band_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n"
    )
    print(f"Two-case continuous prime bound: {band['next']}", flush=True)


if __name__ == "__main__":
    main()

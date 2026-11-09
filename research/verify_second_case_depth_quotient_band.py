"""Extend the preceding finite certificate using a batched depth kernel."""

import argparse
import hashlib
import json
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from sympy import primerange

import verify_second_case_depth_half_sum_band as previous


ROOT = Path(__file__).resolve().parent
LOWER = 163_578_017
UPPER = 163_600_000


def run_pairs(binary, pairs, carry=False):
    if not pairs:
        return []
    command = [str(binary)]
    if carry:
        command.append("--carry")
    result = subprocess.run(command, input="".join(f"{p} {k}\n" for p, k in pairs),
                            text=True, capture_output=True, check=True)
    values = [list(map(int, line.split())) for line in result.stdout.splitlines()]
    assert [tuple(row[:2]) for row in values] == pairs
    assert all(0 <= value < p for p, _, value in values)
    return values


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cxx", default="g++")
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--cached-band", type=Path)
    args = parser.parse_args()
    if args.cached_band:
        band = json.loads(args.cached_band.read_text(encoding="utf-8"))
    else:
        previous.LOWER, previous.UPPER = LOWER, UPPER
        band = previous.published_band()
    rows = band["rows"]
    old_band = json.loads((ROOT/"second_case_depth_half_sum_band_checks.json").read_text(
        encoding="utf-8"
    ))
    assert old_band["published_band"]["next"] == LOWER == rows[0][0]
    assert old_band["published_band"]["rows"][-1][0] == band["previous"]
    assert [band["previous"], *(row[0] for row in rows), band["next"]] == list(
        primerange(band["previous"], band["next"]+1)
    )
    assert band["previous"] < LOWER <= UPPER < band["next"]
    for p, *indices in rows:
        assert indices == sorted(set(indices))
        assert all(4 <= k <= p-3 and k % 2 == 0 and pow(2, k, p) != 1 for k in indices)
    tasks = [[(p, k) for k in indices] for p, *indices in rows if indices]
    print(f"{len(rows)} primes, {sum(map(len, tasks))} irregular pairs", flush=True)

    small = json.loads((ROOT/"second_case_depth_sparse_checks.json").read_text(encoding="utf-8"))
    samples = [[p, k, residue//p] for p, k, residue in small["residues_mod_p_squared"] if p <= 10000]
    samples += old_band["depth_digits"]
    with tempfile.TemporaryDirectory() as temp:
        binary = Path(temp)/"depth.exe"
        subprocess.run([args.cxx, "-std=c++17", "-O3", "-Wall", "-Wextra",
                        str(ROOT/"second_case_depth_quotient_band.cpp"), "-o", str(binary)],
                       check=True)
        assert run_pairs(binary, [(p, k) for p, k, _ in samples]) == samples

        def verify(pairs):
            digits = run_pairs(binary, pairs)
            assert run_pairs(binary, pairs, carry=True) == digits
            return digits

        values = []
        with ThreadPoolExecutor(max_workers=args.workers) as executor:
            for i, digits in enumerate(executor.map(verify, tasks), 1):
                values.extend(digits)
                if i % 50 == 0:
                    print(f"{i}/{len(tasks)} irregular prime rows checked twice", flush=True)
    sources = (Path(__file__).name, "second_case_depth_quotient_band.cpp",
               "verify_second_case_depth_half_sum_band.py", "second_case_depth_sparse.cpp",
               "second_case_depth_half_sum_band_checks.json", "second_case_depth_sparse_checks.json",
               "SECOND_CASE_HALF_SUM_BOUND_EXTENSION.md")
    result = {"lower": LOWER, "upper": UPPER, "archive_url": previous.URL,
              "archive_range": previous.BYTE_RANGE, "published_band": band,
              "cross_checks": len(samples), "independent_carry_checks": len(values),
              "depth_digits": values, "deep_pairs": [[p, k] for p, k, v in values if v == 0],
              "sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                         for name in sources}}
    (ROOT/"second_case_depth_quotient_band_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n"
    )
    print(f"Checked {len(values)} new digits; deep pairs: {result['deep_pairs']}", flush=True)


if __name__ == "__main__":
    main()

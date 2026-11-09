"""Verify the finite interval adjoining the earlier two-case bound."""

import argparse
import bz2
import hashlib
import json
import subprocess
import tarfile
import tempfile
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from sympy import primerange


ROOT = Path(__file__).resolve().parent
LOWER = 163_577_356
UPPER = 163_578_000
URL = "https://web.maths.unsw.edu.au/~davidharvey/research/twobillion.tar.bz2"
BYTE_RANGE = "bytes=0-134217727"


def published_band():
    opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
    request = urllib.request.Request(URL, headers={"Range": BYTE_RANGE})
    with opener.open(request, timeout=60) as response:
        if response.status != 206 or not response.headers.get("Content-Range", "").startswith(
            "bytes 0-134217727/"
        ):
            raise RuntimeError("Unexpected range response from the authors' archive")
        with bz2.BZ2File(response) as archive, tarfile.open(fileobj=archive, mode="r|") as tar:
            member = next(m for m in tar if m.name == "twobillion/indices.txt")
            with tar.extractfile(member) as source:
                digest = hashlib.sha256()
                rows = []
                previous = None
                for line in source:
                    p = int(line.split(maxsplit=1)[0])
                    if p < LOWER:
                        previous = p
                        continue
                    if p > UPPER:
                        return {"previous": previous, "next": p, "rows": rows,
                                "sha256": digest.hexdigest()}
                    rows.append(list(map(int, line.split())))
                    digest.update(line)
    raise RuntimeError("Archive range did not reach the requested interval")


def run_rows(binary, rows):
    pairs = [(p, k) for p, *indices in rows for k in indices]
    if not pairs:
        return []
    result = subprocess.run([str(binary)], input="".join(f"{p} {k}\n" for p, k in pairs),
                            text=True, capture_output=True, check=True)
    values = [tuple(map(int, line.split())) for line in result.stdout.splitlines()]
    assert [(p, k) for p, k, _ in values] == pairs
    assert all(0 <= value < p for p, _, value in values)
    return values


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cxx", default="g++")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--cached-band", type=Path)
    args = parser.parse_args()
    band = (json.loads(args.cached_band.read_text(encoding="utf-8"))
            if args.cached_band else published_band())
    rows = band["rows"]
    assert band["previous"] < LOWER <= UPPER < band["next"]
    assert [band["previous"], *(row[0] for row in rows), band["next"]] == list(
        primerange(band["previous"], band["next"]+1)
    )
    for p, *indices in rows:
        assert indices == sorted(set(indices))
        assert all(4 <= k <= p-3 and k % 2 == 0 and pow(2, k, p) != 1 for k in indices)
    print(f"{len(rows)} primes, {sum(len(row)-1 for row in rows)} irregular pairs", flush=True)
    with tempfile.TemporaryDirectory() as temp:
        binary = Path(temp)/"depth.exe"
        independent = Path(temp)/"carry.exe"
        subprocess.run([args.cxx, "-std=c++17", "-O3", "-Wall", "-Wextra",
                        str(ROOT/"second_case_depth_half_sum_band.cpp"), "-o", str(binary)],
                       check=True)
        subprocess.run([args.cxx, "-std=c++17", "-O3", "-Wall", "-Wextra",
                        str(ROOT/"second_case_depth_band_crosscheck.cpp"), "-o", str(independent)],
                       check=True)
        old = json.loads((ROOT/"second_case_depth_sparse_checks.json").read_text(encoding="utf-8"))
        samples = [item for item in old["residues_mod_p_squared"] if item[0] <= 10_000]
        sample_values = run_rows(binary, [(p, k) for p, k, _ in samples])
        assert sample_values == [(p, k, value//p) for p, k, value in samples]
        with ThreadPoolExecutor(max_workers=args.workers) as executor:
            values = []
            for row_values in executor.map(lambda row: run_rows(binary, [row]), rows):
                values.extend(row_values)
                if row_values:
                    print(row_values, flush=True)
            carry_values = [value for batch in executor.map(
                lambda row: run_rows(independent, [row]), rows
            ) for value in batch]
        assert carry_values == values
    sources = (Path(__file__).name, "second_case_depth_half_sum_band.cpp",
               "second_case_depth_band_crosscheck.cpp", "second_case_depth_sparse.cpp",
               "SECOND_CASE_SPARSE_DEPTH.md", "SECOND_ORDER_LIFT_DIGIT.md",
               "second_case_depth_sparse_checks.json")
    result = {"lower": LOWER, "upper": UPPER, "archive_url": URL, "archive_range": BYTE_RANGE,
              "published_band": band, "cross_checks": len(samples),
              "independent_carry_checks": len(carry_values), "depth_digits": values,
              "deep_pairs": [[p, k] for p, k, value in values if value == 0],
              "sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                         for name in sources}}
    (ROOT/"second_case_depth_half_sum_band_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n"
    )
    print(f"Checked {len(values)} new digits; deep pairs: {result['deep_pairs']}", flush=True)


if __name__ == "__main__":
    main()

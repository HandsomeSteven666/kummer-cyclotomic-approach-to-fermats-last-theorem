"""Close the remaining gap within the previously extracted author-table band."""

import argparse
import hashlib
import json
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from sympy import primerange

from verify_second_case_depth_quotient_band import run_pairs


ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cxx", default="g++")
    parser.add_argument("--workers", type=int, default=12)
    args = parser.parse_args()
    assert args.workers > 0
    archive = json.loads((ROOT/"second_case_involution_descent_checks.json").read_text(encoding="utf-8"))
    preceding = json.loads((ROOT/"second_case_projected_boundary_checks.json").read_text(encoding="utf-8"))
    band = archive["published_band"]
    lower, upper = preceding["next_prime"], band["next"]
    assert preceding["p"] == archive["continuous_prime_bound"]
    assert preceding["previous_archive_rows_sha256"] == band["sha256"]
    rows = [row for row in band["rows"] if row[0] >= lower]
    assert [p for p, *_ in rows] == list(primerange(lower, upper))
    assert rows[0][0] == lower
    assert upper == next(primerange(rows[-1][0]+1, upper+1))
    for p, *indices in rows:
        assert indices == sorted(set(indices))
        assert all(4 <= k <= p-3 and k % 2 == 0 and pow(2, k, p) != 1 for k in indices)
    tasks = [[(p, k) for k in indices] for p, *indices in rows if indices]
    assert len(rows) == 260 and sum(map(len, tasks)) == 100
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
            if i % 20 == 0:
                print(f"{i}/{len(tasks)} irregular prime rows checked twice.", flush=True)
    assert len(values) == 100
    deep = [[p, k] for p, k, value in values if value == 0]
    assert not deep
    sources = (Path(__file__).name, "second_case_depth_quotient_band.cpp", "second_case_depth_sparse.cpp",
               "verify_second_case_depth_quotient_band.py", "second_case_involution_descent_checks.json",
               "second_case_projected_boundary_checks.json")
    result = {"lower": lower, "next_prime": upper, "prime_count": len(rows),
              "irregular_pair_count": len(values), "independent_carry_checks": len(values),
              "archive_sha256": band["sha256"], "depth_digits": values, "deep_pairs": deep,
              "sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in sources}}
    (ROOT/"second_case_depth_involution_gap_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n"
    )
    print(f"Two-case continuous prime bound: {upper}", flush=True)


if __name__ == "__main__":
    main()

"""Verify examples of the square-sum seed and retention criterion."""

import argparse
import hashlib
import json
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from sympy import discrete_log, isprime, primitive_root

from verify_second_case_projected_boundary import run_arithmetic, small_reference


ROOT = Path(__file__).resolve().parent
SPARSE = "second_case_depth_sparse_checks.json"
BAND = "second_case_reduced_wendt_band_checks.json"
CASES = [(484417, 171374, 696, 1, 1098), (163616861, 87147274, 12790, 181, 12)]


def common_point_bound(p, m, n, e):
    ell = p*e+1
    assert m > n > 0 and m*m+n*n == p
    assert isprime(p) and isprime(ell) and e % p
    excluded = p-5
    first_cube = 432*(m+n)*m*n*e*p
    second_numerator = 48*p*m*n*e
    assert first_cube < excluded**3 and second_numerator < ell*excluded
    return first_cube, second_numerator


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cxx", default="g++")
    parser.add_argument("--workers", type=int, default=12)
    args = parser.parse_args()
    assert args.workers > 0
    sparse = json.loads((ROOT/SPARSE).read_text(encoding="utf-8"))
    band = json.loads((ROOT/BAND).read_text(encoding="utf-8"))["published_band"]
    assert [k for p, k, _ in sparse["residues_mod_p_squared"] if p == CASES[0][0]] == [CASES[0][1]]
    assert [row for row in band["rows"] if row[0] == CASES[1][0]] == [[*CASES[1][:2]]]
    cases = []
    with tempfile.TemporaryDirectory() as tmp, ThreadPoolExecutor(args.workers) as pool:
        binary = Path(tmp)/"projected.exe"
        subprocess.run([args.cxx, "-std=c++17", "-O3", "-Wall", "-Wextra",
                        str(ROOT/"second_case_projected_boundary.cpp"), "-o", str(binary)], check=True)
        small = (149, 130, 1193, 596)
        assert run_arithmetic(binary, pool, args.workers, *small, int(primitive_root(small[0]))) == (
            small_reference(*small)
        )
        for p, k, m, n, e in CASES:
            assert p % 4 == 1 and k % 4 == 2
            first_cube, second_numerator = common_point_bound(p, m, n, e)
            ell = p*e+1
            xi = pow(int(primitive_root(ell)), e, ell)
            assert xi != 1 and pow(xi, p, ell) == 1
            g = int(primitive_root(p))
            inverse = pow(g, -1, p)
            symbol, relative = run_arithmetic(binary, pool, args.workers, p, k, ell, xi, g)
            assert run_arithmetic(binary, pool, args.workers, p, k, ell, xi, inverse) == (symbol, relative)
            assert symbol != 1 and pow(symbol, p, ell) == 1
            assert relative and relative % (p*p) == 0
            digit = int(discrete_log(ell, symbol, xi, order=p))
            assert 0 < digit < p and pow(xi, digit, ell) == symbol
            cases.append({"p": p, "k": k, "m": m, "n": n, "e": e, "ell": ell, "xi": xi,
                          "first_bound_cubed": first_cube, "second_bound_numerator": second_numerator,
                          "primitive_roots": [g, inverse], "symbol": symbol, "symbol_digit": digit,
                          "relative_sum_mod_p_cubed": relative})
            print(f"{p}: all descent conditions verified, D_{k}={digit}.", flush=True)
    names = (Path(__file__).name, SPARSE, BAND, "second_case_projected_boundary.cpp",
             "verify_second_case_projected_boundary.py")
    result = {"cases": cases,
              "sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in names}}
    (ROOT/"second_case_gaussian_seed_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n"
    )


if __name__ == "__main__":
    main()

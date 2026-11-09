"""Verify projected support moments and the auxiliary prime 3 for exponent 757."""

import argparse
import hashlib
import json
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from math import comb
from pathlib import Path
from random import Random

from flint import fmpz_mod_poly_ctx, fq_default_ctx
from sympy import discrete_log, isprime, sqrt_mod

from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_projected_boundary import P, ELL, XI, run_arithmetic
from verify_second_case_projected_prime_descent import circular_symbols, relative_class_number_checks


ROOT = Path(__file__).resolve().parent


def moments(p, row):
    return {j: sum(pow(i, j, p)*row[i] for i in range(1, p)) % p
            for j in range(2, p-2, 2)}


def direct_failures(p, a, row):
    result = set()
    for r in range(1, (p+1)//2):
        excluded = (r, p-r)
        for sign in (-1, 1):
            for i in range(1, p):
                j = a*i % p
                if i in excluded or j in excluded:
                    continue
                value = row[(j-r) % p]-row[(j+r) % p]
                value += sign*a*(row[(i-r) % p]-row[(i+r) % p])
                if value % p:
                    break
            else:
                result.add((r*r % p, sign))
    return result


def failures_from_moments(p, values):
    result = set()
    for r in range(1, (p+1)//2):
        x = r*r % p
        for sign in (-1, 1):
            m0 = 0 if sign == -1 else -3*values[2]*pow(x, -1, p) % p
            all_values = values | {0: m0}
            for j in range(1 if sign == -1 else 3, p-1, 4):
                value = sum(comb(j, 2*b+1)*pow(x, b, p)*all_values[j-1-2*b]
                            for b in range((j+1)//2))
                if value % p:
                    break
            else:
                result.add((x, sign))
    return result


def check_synthetic():
    records = []
    for p, f in ((13, 3), (29, 7), (41, 5)):
        a = int(sqrt_mod(-1, p))
        indices = [j for j in range(2, p-2, 2) if (j+1) % f == 0]
        coefficients = product(range(p), repeat=len(indices))
        if len(indices) > 2:
            coefficients = product((0, 1, p-1), repeat=len(indices))
        checked = 0
        for weights in coefficients:
            if not any(weights):
                continue
            row = [0]+[sum(c*(pow(i, -j, p)-1)
                           for j, c in zip(indices, weights)) % p for i in range(1, p)]
            values = moments(p, row)
            assert any(values.values())
            assert all(value == 0 for j, value in values.items() if (j+1) % f)
            assert direct_failures(p, a, row) == failures_from_moments(p, values) == set()
            checked += 1
        records.append({"p": p, "f": f, "rows_checked": checked})

    rng = Random(757)
    for p in (13, 17, 29):
        a = int(sqrt_mod(-1, p))
        checked = 0
        for _ in range(64):
            half = [0]+[rng.randrange(p) for _ in range((p-3)//2)]
            row = [0]+half+half[::-1]
            assert direct_failures(p, a, row) == failures_from_moments(p, moments(p, row))
            checked += 1
        constructed = 0
        for r, sign in product(range(1, (p+1)//2), (-1, 1)):
            difference = [0]*p
            i = 1
            for _ in range(4):
                difference[i] = pow(-sign*a, _, p)
                i = a*i % p
            row = [0]*p
            i = 0
            for _ in range(p-1):
                j = (i+2*r) % p
                row[j] = (row[i]-difference[(i+r) % p]) % p
                i = j
            row = [(value-row[1]) % p for value in row]
            assert all(row[i] == row[-i] for i in range(1, p))
            expected = direct_failures(p, a, row)
            assert (r*r % p, sign) in expected
            assert expected == failures_from_moments(p, moments(p, row))
            constructed += 1
        records.append({"p": p, "unrestricted_rows_checked": checked,
                        "constructed_nonhigh_rows_checked": constructed})
    return records


def check_chebotarev_count():
    for p in (13, 17, 29):
        allowed = 0
        for u, v, w in product(range(1, p), range(p), range(p)):
            first = -v*pow(2*u, -1, p) % p
            second = (1225*v*v-504*u*w) % p
            if pow(first, (p-1)//2, p) == pow(second, (p-1)//2, p) == p-1:
                assert v and w
                allowed += 1
        assert 4*allowed == (p-1)**3


def check_prime_757():
    p, ell, f, k = 757, 3, 9, 514
    assert isprime(p) and bernoulli_indices(p) == [k] and k % 4 == 2
    assert all(pow(ell, j, p) != 1 for j in range(1, f))
    assert (ell**f-1) % p == 0
    e = (ell**f-1)//p
    assert e == 26
    polynomial = [1, 1, 2, 2, 0, 0, 0, 0, 0, 1]
    root = [1, 2, 1, 0, 0, 1, 0, 0, 2]
    modulus = fmpz_mod_poly_ctx(ell)(polynomial)
    assert modulus.is_irreducible()
    field = fq_default_ctx(modulus=modulus, var="w")
    xi = field(root)
    assert xi != 1 and xi**p == 1
    roots = [xi**i for i in range(p)]
    logs = {value: i for i, value in enumerate(roots)}
    row = circular_symbols(p, roots, lambda value: logs[value**e])
    assert all(row[ell*i % p] == (ell*row[i]+row[ell]) % p for i in range(1, p))
    values = moments(p, row)
    assert next((j, v) for j, v in values.items() if v) == (8, 31)
    assert all(value == 0 for j, value in values.items() if (j+1) % f)
    detection = sum(pow(i, -k, p)*row[i] for i in range(1, (p+1)//2)) % p
    assert detection == 86 and values[p-1-k] == 2*detection
    class_number = relative_class_number_checks(p, [k])
    assert class_number["valuation"] == 1
    assert class_number["exceptional_sums"] == {243: 18910617}
    a = int(sqrt_mod(-1, p))
    assert direct_failures(p, a, row) == failures_from_moments(p, values) == set()
    return {"p": p, "ell": ell, "degree": f, "e": e, "polynomial": polynomial, "root": root,
            "lowest_nonzero_moment": [8, 31], "index": k, "detection": detection,
            "relative_class_number": class_number}


def check_large(cxx, workers):
    with tempfile.TemporaryDirectory() as temp, ThreadPoolExecutor(workers) as pool:
        binary = Path(temp)/"moments.exe"
        subprocess.run([cxx, "-std=c++17", "-O3", "-Wall", "-Wextra",
                        str(ROOT/"second_case_projected_boundary.cpp"), "-o", str(binary)],
                       check=True)
        def sweep(g):
            values = []
            for j in (2, 4, 6, 8):
                symbol, _ = run_arithmetic(binary, pool, workers, P, P-1-j, ELL, XI, g)
                digit = int(discrete_log(ELL, symbol, XI, order=P))
                assert pow(XI, digit, ELL) == symbol
                values.append(2*digit % P)
            return values

        m2, m4, m6, m8 = values = sweep(2)
        assert sweep(pow(2, -1, P)) == values
    assert values == [128394744, 114682040, 124973175, 81185345]
    discr = (1225*m4*m4-504*m2*m6) % P
    square_roots = sqrt_mod(discr, P, all_roots=True)
    fixed_roots = sorted((-35*m4+r)*pow(36*m2, -1, P) % P for r in square_roots)
    assert fixed_roots == [60135865, 64358693]
    assert all(pow(root, (P-1)//2, P) == P-1 for root in fixed_roots)
    reciprocal = -m4*pow(2*m2, -1, P) % P
    assert reciprocal == 46035759 and pow(reciprocal, (P-1)//2, P) == 1
    r = reciprocal
    last = (9*m8+84*r*m6+126*r*r*m4+36*r**3*m2) % P
    assert last == 122791760
    return {"p": P, "ell": ELL, "moments": values, "fixed_roots": fixed_roots,
            "reciprocal_candidate": reciprocal, "ninth_moment_divided_by_2r": last}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cxx", default="g++")
    parser.add_argument("--workers", type=int, default=12)
    args = parser.parse_args()
    assert args.workers > 0
    records = check_synthetic()
    check_chebotarev_count()
    small = check_prime_757()
    large = check_large(args.cxx, args.workers)
    sources = (Path(__file__).name, "SECOND_CASE_PROJECTED_MOMENTS.md",
               "SECOND_CASE_PROJECTED_PRIME_DESCENT.md", "verify_second_case_projected_prime_descent.py",
               "verify_second_case_projected_boundary.py", "second_case_projected_boundary.cpp")
    result = {"synthetic_rows": records, "moment_counts_checked_at": [13, 17, 29],
              "degree_nine_seed": small, "large_split_seed": large,
              "sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                         for name in sources}}
    (ROOT/"second_case_projected_moments_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n"
    )
    print(records)
    print("757:", small["detection"], "; boundary moments:", large["moments"])


if __name__ == "__main__":
    main()

"""Check the involution identities and certify finite applications."""

import argparse
import hashlib
import json
from collections import defaultdict
from pathlib import Path

from flint import fmpq_poly, fmpz_mod_poly_ctx
from sympy import primerange, sqrt_mod

import verify_second_case_depth_half_sum_band as archive


ROOT = Path(__file__).resolve().parent
LOWER, UPPER = 163_600_009, 163_605_000


def bernoulli_indices(p):
    # (exp(T)-1)/T has coefficient 1/(j+1)! at degree j.
    inverse_factorials = [1]*(p-1)
    inverse_factorials[-1] = 1  # (p-2)! = 1 modulo p, by Wilson.
    for j in range(p-2, 0, -1):
        inverse_factorials[j-1] = j*inverse_factorials[j] % p
    ring = fmpz_mod_poly_ctx(p)
    series = ring(inverse_factorials[1:]).inverse_series_trunc(p-2)
    return [k for k in range(2, p-2, 2) if series[k] == 0]


def check_involution(p):
    x = fmpq_poly([0, 1])
    modulus = fmpq_poly([1]*p)
    a = int(sqrt_mod(-1, p))
    assert a*a % p == p-1

    def inverse(value):
        gcd, coefficient, _ = value.xgcd(modulus)
        assert gcd == 1
        return coefficient % modulus

    def sigma(value):
        return sum((fmpq_poly([coefficient]) * x**(j*a % p)
                    for j, coefficient in enumerate(value)), fmpq_poly()) % modulus

    def t(i):
        return 2-x**i-x**(p-i)

    t1 = t(1)
    ta = t(a)
    symmetric_s = (t1*inverse(ta)) % modulus
    assert (sigma(symmetric_s)*symmetric_s) % modulus == 1
    checked = 0
    for s in (fmpq_poly([2]), symmetric_s):
        height = (s+inverse(s)+2) % modulus
        assert sigma(height) == height
        n = {i: (height*inverse(t(i))-1) % modulus for i in range(1, p)}
        for i in range(1, (p+1)//2):
            j = a*i % p
            assert j not in (i, p-i)
            assert sigma(n[i]) == n[j] and sigma(n[j]) == n[i]
            ratio = (n[i]*inverse(n[j])) % modulus
            assert (ratio*sigma(ratio)) % modulus == 1
            assert (n[i]-n[j]-height*(inverse(t(i))-inverse(t(j)))) % modulus == 0
            checked += 1
    return checked


def check_small_indices():
    previous = json.loads((ROOT/"second_case_depth_sparse_checks.json").read_text(encoding="utf-8"))
    published = defaultdict(list)
    for p, k, _ in previous["residues_mod_p_squared"]:
        if p <= 10_000:
            published[p].append(k)
    eligible = []
    checked = 0
    for p in primerange(5, 10_001):
        if p % 4 != 1:
            continue
        indices = bernoulli_indices(p)
        assert indices == published[p]
        checked += 1
        if indices and all(k % 4 == 0 for k in indices):
            eligible.append([p, *indices])
    return checked, eligible


def check_band(band):
    previous = json.loads((ROOT/"second_case_depth_quotient_band_checks.json").read_text(
        encoding="utf-8"
    ))
    previous = previous["published_band"]
    rows = band["rows"]
    assert band["previous"] == previous["rows"][-1][0]
    assert rows[0][0] == previous["next"] == LOWER
    assert rows[-1][0] <= UPPER < band["next"]
    assert [band["previous"], *(row[0] for row in rows), band["next"]] == list(
        primerange(band["previous"], band["next"]+1)
    )
    for p, *indices in rows:
        assert indices == sorted(set(indices))
        assert all(4 <= k <= p-3 and k % 2 == 0 for k in indices)
    qualifies = [row for row in rows if len(row) == 1 or (
        row[0] % 4 == 1 and all(k % 4 == 0 for k in row[1:])
    )]
    first_gap = next(row[0] for row in rows if row not in qualifies)
    return first_gap, [row for row in qualifies if len(row) > 1]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cached-band", type=Path)
    args = parser.parse_args()
    if args.cached_band:
        band = json.loads(args.cached_band.read_text(encoding="utf-8"))
    else:
        archive.LOWER, archive.UPPER = LOWER, UPPER
        band = archive.published_band()
    first_gap, new_irregular = check_band(band)
    exact = {p: check_involution(p) for p in (5, 13, 17, 29, 37)}
    small_checked, small_irregular = check_small_indices()
    sources = (Path(__file__).name, "SECOND_CASE_INVOLUTION_DESCENT.md",
               "verify_second_case_depth_half_sum_band.py",
               "second_case_depth_sparse_checks.json", "second_case_depth_quotient_band_checks.json")
    result = {"exact_cyclotomic_identity_checks": exact, "local_bernoulli_rows_checked": small_checked,
              "irregular_rows_through_10000": small_irregular,
              "archive_url": archive.URL, "archive_range": archive.BYTE_RANGE, "published_band": band,
              "continuous_prime_bound": first_gap, "new_irregular_rows": new_irregular,
              "sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                         for name in sources}}
    (ROOT/"second_case_involution_descent_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n"
    )
    print(f"Exact identities: {sum(exact.values())}; small irregular rows: {len(small_irregular)}")
    print(f"Continuous prime bound: {first_gap}; new irregular rows: {new_irregular}")


if __name__ == "__main__":
    main()

"""Verify reduced resultants and two projected second-case descents."""

import argparse
import hashlib
import json
import subprocess
import tempfile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from math import comb, prod
from pathlib import Path

from sympy import Poly, discrete_log, factorint, isprime, primitive_root, sqrt_mod, symbols

from verify_second_case_projected_boundary import run_arithmetic, small_reference


ROOT = Path(__file__).resolve().parent
BAND = ROOT/"second_case_reduced_wendt_band_checks.json"
EXAMPLES = [(163_605_373, 153_457_802, 1_963_264_477, 4096, 6),
            (163_606_141, 57_097_694, 981_636_847, 729, 10)]


def complementary(p, indices):
    return sorted((k, target-k) for k in indices for target in (p-1, p+1)
                  if k <= target-k and target-k in indices)


def resultant_checks():
    x = symbols("x")
    results = {}
    for e in (6, 12, 18, 24, 30, 36):
        full = Poly(x**e-1, x, domain="ZZ")
        divisor = Poly((x+1)*(x*x-x+1), x, domain="ZZ")
        reduced = full.exquo(divisor)
        assert full.resultant(Poly(full.as_expr().subs(x, 1-x), x)) == 0
        value = abs(int(reduced.resultant(Poly(reduced.as_expr().subs(x, 1-x), x))))
        assert 0 < value <= 3**(reduced.degree()**2)
        factors = {int(q): int(n) for q, n in factorint(value).items()}
        assert all(isprime(q) for q in factors)
        assert prod(q**n for q, n in factors.items()) == value
        exceptions = sorted((q-1)//e for q in factors if (q-1) % e == 0
                            and (q-1)//e >= 5 and isprime((q-1)//e))
        if e <= 24:
            assert not exceptions
        results[e] = {"absolute_resultant": value, "prime_factors": factors,
                      "exceptional_exponents_at_least_5": exceptions}
    return results


def retention(p, moments):
    def polynomial(j, x, fixed):
        zero = -3*moments[2]*pow(x, -1, p) % p if fixed else 0
        return sum(comb(j, 2*b+1)*pow(x, b, p)
                   * (moments[j-1-2*b] if j-1-2*b else zero)
                   for b in range((j+1)//2)) % p

    m2, m4, m6 = (moments[j] for j in (2, 4, 6))
    assert m2
    a, b, c = 18*m2, 35*m4, 7*m6
    discriminant = (b*b-4*a*c) % p
    candidates = {"fixed": sorted({int((-b+s)*pow(2*a, -1, p) % p)
                                   for s in sqrt_mod(discriminant, p, all_roots=True)}),
                  "reciprocal": [(-m4*pow(2*m2, -1, p)) % p]}
    checks = {}
    for label, roots in candidates.items():
        fixed = label == "fixed"
        checks[label] = []
        for x in roots:
            legendre = pow(x, (p-1)//2, p)
            witness = None
            if x:
                assert polynomial(7 if fixed else 5, x, fixed) == 0
            if legendre == 1:
                j = 11 if fixed else 9
                value = polynomial(j, x, fixed)
                assert value
                witness = [j, value]
            checks[label].append({"x": x, "euler_value": legendre, "nonzero_moment": witness})
    return discriminant, checks


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cxx", default="g++")
    parser.add_argument("--workers", type=int, default=12)
    parser.add_argument("--cached-band", type=Path, help="Use an extracted author table before the band finishes.")
    args = parser.parse_args()
    assert args.workers > 0
    sparse = json.loads((ROOT/"second_case_depth_sparse_checks.json").read_text(encoding="utf-8"))
    groups = defaultdict(set)
    for p, k, _ in sparse["residues_mod_p_squared"]:
        groups[p].add(k)
    assert len(groups) == sparse["irregular_primes"]
    assert not any(complementary(p, ks) for p, ks in groups.items())
    data = json.loads((args.cached_band or BAND).read_text(encoding="utf-8"))
    band = data if args.cached_band else data["published_band"]
    rows = {row[0]: row[1:] for row in band["rows"]}
    resultants = resultant_checks()
    print("Reduced resultants and small complementary-pair scan checked.", flush=True)
    examples = []
    with tempfile.TemporaryDirectory() as temp, ThreadPoolExecutor(args.workers) as pool:
        binary = Path(temp)/"projected.exe"
        subprocess.run([args.cxx, "-std=c++17", "-O3", "-Wall", "-Wextra",
                        str(ROOT/"second_case_projected_boundary.cpp"), "-o", str(binary)],
                       check=True)
        small = (149, 130, 2683, 1893)
        assert run_arithmetic(binary, pool, args.workers, *small, int(primitive_root(small[0]))) == (
            small_reference(*small)
        )
        for p, k, ell, xi, max_moment in EXAMPLES:
            assert isprime(p) and isprime(ell) and 1 < xi < ell and pow(xi, p, ell) == 1
            assert p % 4 == 1 and rows[p] == [k] and k % 4 == 2 and not complementary(p, {k})
            e = (ell-1)//p
            assert ell == e*p+1 and e % p and resultants[e]["absolute_resultant"] % ell
            h = pow(int(primitive_root(ell)), p, ell)
            subgroup = {pow(h, j, ell) for j in range(e)}
            assert len(subgroup) == e
            raw_pairs = sorted((a, (1-a) % ell) for a in subgroup if (1-a) % ell in subgroup)
            assert raw_pairs and all(a == ell-1 or b == ell-1 or a*b % ell == 1 for a, b in raw_pairs)
            g = int(primitive_root(p))
            inverse = pow(g, -1, p)
            symbol, relative = run_arithmetic(binary, pool, args.workers, p, k, ell, xi, g)
            assert run_arithmetic(binary, pool, args.workers, p, k, ell, xi, inverse) == (symbol, relative)
            assert symbol != 1 and pow(symbol, p, ell) == 1
            assert relative and relative % (p*p) == 0
            digit = int(discrete_log(ell, symbol, xi, order=p))
            assert 0 < digit < p and pow(xi, digit, ell) == symbol
            moments = {}
            for j in range(2, max_moment+1, 2):
                index = p-1-j
                value, _ = run_arithmetic(binary, pool, args.workers, p, index, ell, xi, g)
                assert pow(value, p, ell) == 1
                moments[j] = 2*int(discrete_log(ell, value, xi, order=p)) % p if value != 1 else 0
                assert pow(xi, moments[j]*pow(2, -1, p) % p, ell) == value
            discriminant, checks = retention(p, moments)
            examples.append({"p": p, "k": k, "ell": ell, "e": e, "xi": xi, "primitive_roots": [g, inverse],
                             "unreduced_pairs": raw_pairs, "symbol": symbol, "symbol_digit": digit,
                             "relative_sum_mod_p_cubed": relative, "moments": moments,
                             "fixed_discriminant": discriminant, "retention": checks})
            print(f"{p}: descent checks passed, D_{k}={digit}, moments={moments}.", flush=True)
    names = (Path(__file__).name, "second_case_projected_boundary.cpp",
             "verify_second_case_projected_boundary.py", "second_case_depth_sparse_checks.json")
    result = {"published_band_rows_sha256": band["sha256"],
              "complementary_pair_scan": {"bound": sparse["bound"], "irregular_primes": len(groups),
                                          "irregular_pairs": sum(map(len, groups.values())), "matches": []},
              "resultants": resultants, "examples": examples,
              "sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in names}}
    (ROOT/"second_case_reduced_wendt_seed_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n"
    )


if __name__ == "__main__":
    main()

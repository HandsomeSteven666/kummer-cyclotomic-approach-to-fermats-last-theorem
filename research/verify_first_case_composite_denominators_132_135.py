"""Rebuild exact integer mixed-minor certificates for denominators 132 through 135."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from math import gcd, prod
from os import getpid
from pathlib import Path
from tempfile import gettempdir

from flint import ctx, fmpz_poly, nmod_poly

from verify_common_factors_of_the_two_pollaczek_minors import exponent_blocks
from verify_first_case_prime_pollaczek_rows_above_99 import stripped
from verify_first_case_pollaczek_large_prime_denominators import certify_prime


PRIOR_BOUND = 122204863959751338448016688817314
DATA = Path(__file__).with_name("first_case_composite_denominators_132_135.json")


def verify_support(case):
    factors = [(int(p), exponent) for p, exponent in case["factors"].items()]
    assert all(isinstance(e, int) and e > 0 for _, e in factors)
    assert prod(p**e for p, e in factors) == int(case["gcd"])
    for p, _ in factors:
        certify_prime(p)
        assert p <= PRIOR_BOUND or pow(2, p-1, p*p) != 1
    print(case["n"], "all prime factors certified, maximum", max(p for p, _ in factors), flush=True)


def trace_minor(n, row, cache, crt_jobs=0):
    path = cache/f"trace-{n}-{row}.json"
    if path.exists():
        return fmpz_poly(json.loads(path.read_text()))
    head, tail = exponent_blocks(n)
    if row != "head":
        i = int(row)
        head[i] = tail[i]
    if crt_jobs:
        from pollaczek_polynomial_determinant_crt import polynomial_determinant_crt
        value = stripped(head, 125, lambda rows: polynomial_determinant_crt(rows, crt_jobs))
    else:
        value = stripped(head, 125)
    temporary = path.with_suffix(f".{getpid()}.tmp")
    temporary.write_text(json.dumps([int(c) for c in value]), encoding="ascii")
    temporary.replace(path)
    print(n, row, "degree", value.degree(), flush=True)
    return value


def reconstruct(args):
    n, cache, rows, crt_jobs = args
    from pollaczek_trace_resultant_crt import reciprocal_from_trace
    ctx.threads = 2
    head = trace_minor(n, "head", cache)
    check_prime = 2305843009213693951
    certify_prime(check_prime)
    reciprocal_head = nmod_poly(reciprocal_from_trace(head), check_prime)
    data = []
    common = 0
    for row in rows:
        mixed = trace_minor(n, row, cache)
        path = cache/f"resultant-{n}-{row}.bin"
        if path.exists():
            raw = path.read_bytes()
        else:
            if crt_jobs:
                from pollaczek_trace_resultant_crt import exact_trace_resultant
                value = abs(exact_trace_resultant(head, mixed, jobs=crt_jobs))
            else:
                value = abs(int(head.resultant(mixed)))
            assert value
            raw = value.to_bytes((value.bit_length()+7)//8, "big")
            temporary = path.with_suffix(f".{getpid()}.tmp")
            temporary.write_bytes(raw)
            temporary.replace(path)
        value = int.from_bytes(raw, "big")
        reciprocal_mixed = nmod_poly(reciprocal_from_trace(mixed), check_prime)
        assert int(reciprocal_head.resultant(reciprocal_mixed)) == pow(value, 2, check_prime)
        common = gcd(common, value)
        data.append([row, mixed.degree(), value.bit_length(), sha256(raw).hexdigest()])
        print(n, row, "resultant bits", value.bit_length(), flush=True)
    # A single requested row has a huge resultant instead of a small common divisor.
    common_text = str(common) if len(rows) >= 2 else hex(common)
    result = {"n": n, "head_degree": head.degree(), "rows": data, "gcd": common_text}
    if rows == [0, -1]:
        (cache/f"summary-{n}.json").write_text(json.dumps(result), encoding="ascii")
    if len(rows) >= 2:
        print(n, "gcd", common, flush=True)
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("n", nargs="*", type=int)
    parser.add_argument("--rows", nargs="+", type=int, default=[0, -1])
    parser.add_argument("--cache", type=Path, default=Path(gettempdir())/"kummer-minors-132-135-v1")
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--precompute", action="store_true", help="only compute the selected mixed minors by CRT")
    parser.add_argument("--include-head", action="store_true", help="also precompute the head minor")
    parser.add_argument("--support-only", action="store_true", help="only check the saved integer factorizations")
    parser.add_argument("--crt-resultants", type=int, default=0,
                        help="number of CRT workers per exact resultant")
    args = parser.parse_args()
    selected = args.n or list(range(132, 136))
    if any(n not in range(132, 136) for n in selected):
        parser.error("denominators must lie in 132..135")
    args.cache.mkdir(exist_ok=True, parents=True)
    if args.precompute:
        for n in selected:
            if args.include_head:
                trace_minor(n, "head", args.cache, args.jobs)
            for row in args.rows:
                trace_minor(n, row, args.cache, args.jobs)
        raise SystemExit(0)
    expected = json.loads(DATA.read_text(encoding="ascii"))
    assert set(expected) == {str(n) for n in range(132, 136)}
    if args.support_only:
        for n in selected:
            verify_support(expected[str(n)])
        raise SystemExit(0)
    tasks = [(n, args.cache, args.rows, args.crt_resultants) for n in selected]
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for result in pool.map(reconstruct, tasks):
            case = expected[str(result["n"])]
            if args.rows == [row[0] for row in case["rows"]]:
                assert all(value == case[k] for k, value in result.items())
                verify_support(case)

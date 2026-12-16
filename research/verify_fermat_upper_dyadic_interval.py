"""Verify the final 1024 integers of Hart, Harvey and Ong's exponent table."""

import argparse
import bz2
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from urllib.request import Request, urlopen

from sympy import primerange

from verify_kummer_point_count_descent import (
    AUTHOR_ARCHIVE, build_engine, check_record, check_window, proof_primitives,
    read_unit, spectral_relation, trial_prime,
)


LOW, HIGH = 2**31 - 1024, 2**31
FIRST_BYTE, LAST_BYTE = 583581963, 583699317
END_MARK = 8 * (583699307 - FIRST_BYTE) + 2
CERTIFICATE = Path(__file__).with_name("fermat_upper_dyadic_interval.json")
AUTHOR_ROWS_SHA256 = "be4d9d3eb31f49d61aa0adef69922be78b3f5edbb47c79380b84c4d4a0d2122a"


def published_rows():
    request = Request(AUTHOR_ARCHIVE, headers={"Range": f"bytes={FIRST_BYTE}-{LAST_BYTE}"})
    with urlopen(request, timeout=45) as response:
        assert response.status == 206
        assert response.headers["Content-Range"] == f"bytes {FIRST_BYTE}-{LAST_BYTE}/583699318"
        data = response.read()
    assert len(data) == LAST_BYTE - FIRST_BYTE + 1

    def bits(offset, count):
        end = offset + count
        segment = int.from_bytes(data[offset // 8:(end + 7) // 8], "big")
        return (segment >> (-end % 8)) & ((1 << count) - 1)

    first = 3
    assert bits(first, 48) == 0x314159265359 and bits(END_MARK, 48) == 0x177245385090
    length = END_MARK - first
    stream = (int.from_bytes(b"BZh9", "big") << length) | bits(first, length)
    stream = (stream << 80) | (0x177245385090 << 32) | bits(first + 48, 32)
    length += 112
    decoded = bz2.decompress((stream << (-length % 8)).to_bytes((length + 7) // 8, "big"))
    # The block starts in the middle of a row. The tar member ends with zero padding.
    lines = decoded.rstrip(b"\0").splitlines()[1:]
    selected = [line for line in lines if LOW <= int(line.split()[0]) < HIGH]
    records = [list(map(int, line.split())) for line in selected]
    assert [r[0] for r in records] == list(primerange(LOW, HIGH))
    return records, sha256(b"\n".join(selected) + b"\n").hexdigest()


def compute(record, engine, half_sum):
    result = check_record(engine, record)
    p, *indices = record
    if indices:
        e, xi, gen, _ = proof_primitives(p, result["ell"], len(indices))
        # Use the inverse primitive root to traverse all conjugate pairs in reverse.
        for k, value, symbol in result["unit_symbols"]:
            independent = read_unit(engine, p, result["ell"], xi, k, pow(gen, -1, p), 16)
            assert independent == value and pow(independent, e, result["ell"]) == symbol
        result["inverse_generator_check"] = True
        # A separate Bernoulli criterion works with p and the index alone.
        assert all(pow(2, k, p) != 1 for k in indices)
        run = subprocess.run([str(half_sum)], input="".join(f"{p} {k}\n" for k in indices),
                             text=True, capture_output=True, check=True)
        digits = [list(map(int, line.split())) for line in run.stdout.splitlines()]
        assert [(r, k) for r, k, _ in digits] == [(p, k) for k in indices]
        assert all(0 < digit < p for _, _, digit in digits)
        result["bernoulli_depth_digits"] = [digit for _, _, digit in digits]
    print(p, indices, flush=True)
    return result


def verify_saved(data):
    rows = data["results"]
    assert data["range"] == [LOW, HIGH]
    assert [r["p"] for r in rows] == list(primerange(LOW, HIGH))
    source_rows = [[r["p"], *(s[0] for s in r.get("unit_symbols", []))] for r in rows]
    source_bytes = "".join(" ".join(map(str, row)) + "\n" for row in source_rows).encode("ascii")
    assert sha256(source_bytes).hexdigest() == data["author_rows_sha256"] == AUTHOR_ROWS_SHA256
    for row in rows:
        p = row["p"]
        assert trial_prime(p) and row["q_p_2"] == (pow(2, p-1, p*p)-1)//p != 0
        if "ell" not in row:
            continue
        symbols = row["unit_symbols"]
        indices = [k for k, _, _ in symbols]
        assert indices == sorted(set(indices)) and all(2 <= k <= p-3 and k % 2 == 0 for k in indices)
        assert len(row["bernoulli_depth_digits"]) == len(indices)
        assert all(0 < digit < p for digit in row["bernoulli_depth_digits"])
        ell = row["ell"]
        e, xi, _, labels = proof_primitives(p, ell, len(indices))
        assert (e, xi) == (row["e"], row["xi"]) and row["inverse_generator_check"]
        for even, weights, cols, key in (
            (True, indices, labels, "even_relation"),
            (False, [p-k for k in indices], list(range(1, len(indices)+2)), "odd_relation"),
        ):
            relation = spectral_relation(p, weights, cols)
            assert [list(pair) for pair in relation] == row[key]
            check_window(p, ell, relation, even)
        for _, value, symbol in symbols:
            assert 0 < value < ell and pow(value, e, ell) == symbol != 1 and pow(symbol, p, ell) == 1
    print(len(rows), "primes;", sum("ell" in r for r in rows), "irregular primes;",
          sum(len(r.get("unit_symbols", [])) for r in rows), "irregular pairs")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", action="store_true", help="check the original compressed data block")
    parser.add_argument("--full", action="store_true", help="repeat all unit products in both directions")
    parser.add_argument("--write", action="store_true", help="save the results of a full computation")
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if args.write and not args.full:
        parser.error("--write requires --full")
    if args.full or args.source:
        records, digest = published_rows()
    if args.full:
        with TemporaryDirectory() as folder, ThreadPoolExecutor(max_workers=args.workers) as pool:
            engine = build_engine(folder, "g++")
            half_sum = Path(folder) / "half_sum.exe"
            subprocess.run(["g++", "-std=c++17", "-O3", str(Path(__file__).with_name(
                "second_case_depth_half_sum_band.cpp")), "-o", str(half_sum)], check=True)
            results = list(pool.map(lambda r: compute(r, engine, half_sum), records))
        fresh = {"range": [LOW, HIGH], "author_rows_sha256": digest, "results": results}
        normalized = json.loads(json.dumps(fresh))
        verify_saved(normalized)
        if args.write:
            CERTIFICATE.write_text(json.dumps(normalized, separators=(",", ":")) + "\n",
                                   encoding="ascii", newline="\n")
        else:
            assert normalized == json.loads(CERTIFICATE.read_text(encoding="ascii"))
        return
    data = json.loads(CERTIFICATE.read_text(encoding="ascii"))
    verify_saved(data)
    if args.source:
        assert data["author_rows_sha256"] == digest
        assert [[r["p"], *(s[0] for s in r.get("unit_symbols", []))]
                for r in data["results"]] == records


if __name__ == "__main__":
    main()

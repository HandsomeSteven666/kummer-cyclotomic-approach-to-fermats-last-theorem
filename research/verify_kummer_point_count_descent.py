"""Recompute the finite inputs to the two Kummer point-count criteria."""

from argparse import ArgumentParser
import bz2
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from math import isqrt, prod
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from urllib.request import Request, urlopen

from sympy import factorint, isprime, primerange, primitive_root

from verify_restricted_cup_16843 import (
    projected_unit, verify_higher_spectrum, verify_prime_inputs,
)


ROOT = Path(__file__).resolve().parent
AUTHOR_ARCHIVE = "https://web.maths.unsw.edu.au/~davidharvey/research/twobillion.tar.bz2"
SLICE_DIGEST = "7102d7750c46cdeeafece0afadf5250671e1e3be1980206e472fb0c1ea265d59"
PREVIOUS, START, BOUND = 163624943, 163625003, 163635007
SOURCE_RANGE = (48000000, 48524287)


def trial_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def hasse_window(p, q, parameter_count, branch_budget):
    gap = p * parameter_count - q - 1
    return gap > 0 and gap * gap > q * ((p - 1) * branch_budget) ** 2


def spectral_relation(p, weights, labels):
    """Return one nonzero row in the right kernel over F_p."""
    matrix = [[pow(label, weight, p) for label in labels] for weight in weights]
    pivots = []
    for column in range(len(labels)):
        row = len(pivots)
        pivot = next((j for j in range(row, len(matrix)) if matrix[j][column]), None)
        if pivot is None:
            continue
        matrix[row], matrix[pivot] = matrix[pivot], matrix[row]
        scale = pow(matrix[row][column], -1, p)
        matrix[row] = [scale * value % p for value in matrix[row]]
        for j, coefficients in enumerate(matrix):
            if j != row and coefficients[column]:
                matrix[j] = [(x - coefficients[column] * y) % p
                             for x, y in zip(coefficients, matrix[row])]
        pivots.append(column)
        if len(pivots) == len(matrix):
            break
    free = next(j for j in range(len(labels)) if j not in pivots)
    vector = [0] * len(labels)
    vector[free] = 1
    for row, pivot in enumerate(pivots):
        vector[pivot] = (-matrix[row][free]) % p
    result = [(label, value) for label, value in zip(labels, vector) if value]
    assert all(sum(c * pow(b, w, p) for b, c in result) % p == 0 for w in weights)
    return result


def check_window(p, ell, relation, even):
    count = len(relation)
    total = sum(b for b, _ in relation)
    if even:
        assert hasse_window(p, ell, p - 1 - 2 * count, 3 * total - 2)
    else:
        assert (ell - 1) % (p * p) and all(b % ell for b, _ in relation)
        assert hasse_window(p, ell, p - 2 * count, 2 * total)


def fixed_cases():
    verify_prime_inputs(16843)
    verify_higher_spectrum()
    for p, ell, indices, even, odd in (
        (16843, 370547, [16840], [(1, -1), (2, 4)], [(1, -8), (2, 1)]),
        (2124679, 50992297, [701898, 2124676],
         [(1, 1627523), (2, 1512579), (3, 1602271)],
         [(1, 2095969), (2, 151700), (3, 34807)]),
    ):
        assert trial_prime(p) and trial_prime(ell) and (ell - 1) % p == 0
        for entries, weights in ((even, indices), (odd, [p - k for k in indices])):
            assert all(sum(c * pow(b, k, p) for b, c in entries) % p == 0 for k in weights)
        assert sum(c for _, c in even) % p
        check_window(p, ell, even, True)
        check_window(p, ell, odd, False)
        if p == 16843:
            value = projected_unit(p, ell, 118287, 16840)
            assert (value, pow(value, 22, ell)) == (104704, 168587)
        print(f"Both point-count windows verified for p={p}, ell={ell}.", flush=True)
    first_case_local_control()


def first_case_local_control():
    p, ell, xi, e = 5, 541, 48, 108
    assert trial_prime(ell) and pow(xi, p, ell) == 1 and xi != 1
    assert e == (ell - 1) // p and e % p
    assert (pow(215, p, ell) + pow(456, p, ell)) % ell == 1
    for a0, b0, a, b, expected in (
        (2, 4, 215, 456, 2), (2, -1, 215, -1, 2), (4, -1, 456, -1, 0),
    ):
        tau = ((b0 - a0) * pow((a0 + b0) % p, -1, p)) % p
        assert tau == expected
        ratio = a * pow(b % ell, -1, ell) % ell
        assert ratio not in (0, 1, ell - 1)
        for i in range(1, p):
            unit = pow(xi, i, ell)
            assert (a + b * unit) % ell and (b + a * unit) % ell
            value = (a + b * unit) * pow((b + a * unit) % ell, -1, ell) % ell
            assert pow(value, e, ell) == pow(xi, i * tau * e, ell)
    print("The local first-case control row at 541 was reproduced.", flush=True)


def source_rows():
    text = (ROOT / "kummer_point_count_author_slice.txt").read_text(encoding="ascii")
    assert sha256(text.encode("ascii")).hexdigest() == SLICE_DIGEST
    records = [list(map(int, row.split())) for row in text.splitlines()]
    primes = [p for p, *_ in records]
    assert primes[0] == START and primes[-1] <= 163635000 < BOUND
    assert [PREVIOUS, *primes, BOUND] == list(primerange(PREVIOUS, BOUND + 1))
    assert [PREVIOUS, *primes, BOUND] == [
        p for p in range(PREVIOUS, BOUND + 1, 2) if trial_prime(p)
    ]
    assert len(records) == 562
    for p, *indices in records:
        assert indices == sorted(set(indices))
        assert all(k % 2 == 0 and 2 <= k <= p - 3 for k in indices)
    return records


def verify_archive_block():
    start, end = SOURCE_RANGE
    request = Request(AUTHOR_ARCHIVE, headers={"Range": f"bytes={start}-{end}"})
    with urlopen(request, timeout=35) as response:
        assert response.status == 206
        assert response.headers["Content-Range"].startswith(f"bytes {start}-{end}/")
        block = response.read()
    assert len(block) == end - start + 1
    marker = bytes.fromhex("314159265359")
    positions = []
    for shift in range(8):
        aligned = block if shift == 0 else bytes(
            ((a << shift) & 255) | (b >> (8 - shift)) for a, b in zip(block, block[1:])
        )
        position = aligned.find(marker)
        while position != -1:
            positions.append(8 * position + shift)
            position = aligned.find(marker, position + 1)
    first, last = sorted(positions)

    def read_bits(offset, length):
        stop = offset + length
        ceiling = (stop + 7) // 8
        value = int.from_bytes(block[offset // 8:ceiling], "big")
        return (value >> (8 * ceiling - stop)) & ((1 << length) - 1)

    # A one-block bzip2 stream uses the block's own CRC as its combined CRC.
    bits = last - first
    payload = (int.from_bytes(b"BZh9", "big") << bits) | read_bits(first, bits)
    payload = (payload << 48) | int("177245385090", 16)
    payload = (payload << 32) | read_bits(first + 48, 32)
    length = 112 + bits
    padding = -length % 8
    decoded = bz2.decompress((payload << padding).to_bytes((length + padding) // 8, "big"))
    rows = decoded.splitlines()[1:-1]
    chosen = [row for row in rows if START <= int(row.split()[0]) < BOUND]
    slice_bytes = b"\n".join(chosen) + b"\n"
    assert sha256(slice_bytes).hexdigest() == SLICE_DIGEST
    assert slice_bytes.decode("ascii") == (
        ROOT / "kummer_point_count_author_slice.txt"
    ).read_text(encoding="ascii")
    print(f"Verified {len(chosen)} source rows against the author's archive.", flush=True)


def build_engine(folder, cxx):
    binary = Path(folder) / "point_count_units.exe"
    subprocess.run([cxx, "-std=c++17", "-O3", "-Wall", "-Wextra",
                    str(ROOT / "kummer_point_count_units.cpp"), "-o", str(binary)], check=True)
    return binary


def read_unit(binary, p, ell, xi, k, generator, width):
    fields = (p, ell, xi, k, generator, 0, (p - 1) // 2, width)
    process = subprocess.run([str(binary)], input=" ".join(map(str, fields)),
                             text=True, capture_output=True, check=True)
    result = int(process.stdout)
    assert 0 < result < ell
    return result


def proof_primitives(p, ell, index_count):
    assert trial_prime(p) and trial_prime(ell) and (ell - 1) % p == 0
    e = (ell - 1) // p
    xi = next(root for a in range(2, ell) if (root := pow(a, e, ell)) != 1)
    assert pow(xi, p, ell) == 1
    generator = int(primitive_root(p))
    factors = factorint(p - 1)
    assert prod(r ** n for r, n in factors.items()) == p - 1
    assert all(trial_prime(r) and pow(generator, (p - 1) // r, p) != 1 for r in factors)
    labels = [b for b in primerange(2, 256) if (ell - 1) % b][:index_count + 1]
    assert len(labels) == index_count + 1
    return e, xi, generator, labels


def check_record(binary, record):
    p, *indices = record
    fermat_quotient = (pow(2, p - 1, p * p) - 1) // p
    assert fermat_quotient != 0
    if not indices:
        return {"p": p, "q_p_2": fermat_quotient}
    ell = next(e * p + 1 for e in range(2, 2000, 2) if isprime(e * p + 1))
    e, xi, generator, prime_labels = proof_primitives(p, ell, len(indices))
    even = spectral_relation(p, indices, prime_labels)
    odd = spectral_relation(p, [p - k for k in indices], list(range(1, len(indices) + 2)))
    labels = [b for b, _ in even]
    assert all(trial_prime(b) and b < p and b != ell and (ell - 1) % b for b in labels)
    check_window(p, ell, even, True)
    check_window(p, ell, odd, False)
    width = ((p - 1).bit_length() + 1) // 2
    symbols = []
    for k in indices:
        value = read_unit(binary, p, ell, xi, k, generator, width)
        symbol = pow(value, e, ell)
        assert symbol != 1 and pow(symbol, p, ell) == 1
        symbols.append((k, value, symbol))
    repeated = p == 163625039 or len(indices) >= 3
    if repeated:
        for k, value, _ in symbols:
            assert read_unit(binary, p, ell, xi, k, pow(generator, -1, p), width + 1) == value
    return {"p": p, "q_p_2": fermat_quotient, "ell": ell, "xi": xi, "e": e,
            "even_relation": even, "odd_relation": odd, "unit_symbols": symbols,
            "inverse_generator_check": repeated}


def band(cxx, workers):
    rows = source_rows()
    with TemporaryDirectory() as folder, ThreadPoolExecutor(max_workers=workers) as pool:
        binary = build_engine(folder, cxx)
        for p, ell, xi, k in ((37, 149, 16, 32), (16843, 370547, 118287, 16840)):
            generator = int(primitive_root(p))
            expected = projected_unit(p, ell, xi, k)
            for width in (((p - 1).bit_length() + 1) // 2, 12):
                assert read_unit(binary, p, ell, xi, k, generator, width) == expected
        results = []
        for result in pool.map(lambda row: check_record(binary, row), rows):
            results.append(result)
            if len(results) % 100 == 0:
                print(f"{len(results)}/{len(rows)} prime rows checked.", flush=True)
    pairs = sum(len(row.get("unit_symbols", [])) for row in results)
    assert pairs == 278
    sources = ("kummer_point_count_author_slice.txt", "kummer_point_count_units.cpp",
               Path(__file__).name)
    certificate = {"first_prime": START, "next_prime": BOUND, "primes": len(rows),
                   "irregular_pairs": pairs, "published_archive": AUTHOR_ARCHIVE,
                   "archive_byte_range": SOURCE_RANGE,
                   "published_slice_sha256": SLICE_DIGEST,
                   "source_sha256": {name: sha256((ROOT / name).read_bytes()).hexdigest()
                                     for name in sources},
                   "results": results}
    (ROOT / "kummer_point_count_descent_checks.json").write_text(
        json.dumps(certificate, separators=(",", ":")) + "\n", encoding="utf-8", newline="\n"
    )
    print(f"{len(rows)} prime rows, {pairs} irregular pairs, next prime {BOUND}.", flush=True)


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("mode", choices=("fixed", "band", "archive"))
    parser.add_argument("--cxx", default="g++")
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    if args.mode == "fixed":
        fixed_cases()
    elif args.mode == "band":
        band(args.cxx, args.workers)
    else:
        verify_archive_block()

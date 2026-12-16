"""Verify the five highest irregularity indices in the Hart–Harvey–Ong range."""

from argparse import ArgumentParser
import bz2
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.request import Request, urlopen

from verify_kummer_point_count_descent import (
    AUTHOR_ARCHIVE, build_engine, check_window, proof_primitives, read_unit,
    spectral_relation,
)
from verify_restricted_cup_16843 import projected_unit


ROOT = Path(__file__).resolve().parent
CERTIFICATE = ROOT / "high_irregularity_descent_checks.json"
ROWS = {
    381348997: (10, [36147232, 54647460, 191244792, 195127002, 273763766,
                     276046000, 307602018, 319559938]),
    717636389: (18, [25373458, 196740568, 345122294, 508025222, 518226000,
                     536801170, 639776958, 649348008]),
    778090129: (10, [106620562, 205284858, 280913082, 310814868, 346312512,
                     500226970, 670543058, 681984420]),
    1496216791: (10, [34993520, 258167992, 358828004, 574118096, 604701198,
                      609858172, 652962312, 1047852728]),
    1767218027: (68, [63562190, 274233542, 290632386, 619227758, 902737892,
                      1279901568, 1337429618, 1603159110, 1692877044]),
}
# Half-open bit positions of complete records' enclosing bzip2 blocks.
ARCHIVE_BLOCKS = {
    381348997: (872930287, 875585628),
    717636389: (1611461016, 1614139072),
    778090129: (1742561438, 1745219203),
    1496216791: (3284779687, 3287298432),
    1767218027: (3863208849, 3865723185),
}


def verify_source(p, first, last):
    start, stop = first // 8, (last + 7) // 8
    request = Request(AUTHOR_ARCHIVE, headers={"Range": f"bytes={start}-{stop-1}"})
    with urlopen(request, timeout=45) as response:
        assert response.status == 206
        assert response.headers["Content-Range"].startswith(f"bytes {start}-{stop-1}/")
        data = response.read()
    assert len(data) == stop - start
    length = last - first
    block = (int.from_bytes(data, "big") >> (stop * 8 - last)) % (1 << length)
    assert block >> (length - 48) == 0x314159265359
    crc = (block >> (length - 80)) & 0xffffffff
    stream = (((int.from_bytes(b"BZh9", "big") << length) | block) << 80)
    stream |= (0x177245385090 << 32) | crc
    bits = length + 112
    padding = -bits % 8
    decoded = bz2.decompress((stream << padding).to_bytes((bits + padding) // 8, "big"))
    prefix = str(p).encode("ascii") + b" "
    rows = [row for row in decoded.splitlines()[1:-1] if row.startswith(prefix)]
    assert len(rows) == 1 and list(map(int, rows[0].split())) == [p, *ROWS[p][1]]
    return p


def high_index_row(p, binary=None, workers=1, recorded=None):
    e, indices = ROWS[p]
    assert len(indices) == (9 if p == 1767218027 else 8)
    assert indices == sorted(set(indices)) and all(2 <= k <= p - 3 and k % 2 == 0 for k in indices)
    ell = e * p + 1
    _, xi, generator, labels = proof_primitives(p, ell, len(indices))
    even = spectral_relation(p, indices, labels)
    odd = spectral_relation(p, [p-k for k in indices], list(range(1, len(indices) + 2)))
    check_window(p, ell, even, True)
    check_window(p, ell, odd, False)
    quotient = (pow(2, p - 1, p*p) - 1) // p
    assert quotient % p
    width = ((p - 1).bit_length() + 1) // 2
    def compute(weight):
        value = read_unit(binary, p, ell, xi, weight, generator, width)
        opposite = read_unit(binary, p, ell, xi, weight, pow(generator, -1, p), 16)
        assert opposite == value
        return [weight, value, pow(value, e, ell)]
    if binary is None:
        units = recorded["units"]
    else:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            units = list(pool.map(compute, indices))
    assert [k for k, _, _ in units] == indices
    for _, value, symbol in units:
        assert 0 < value < ell and 1 < symbol < ell
        assert pow(value, e, ell) == symbol and pow(symbol, p, ell) == 1
    return dict(p=p, ell=ell, xi=xi, generator=generator, q_p_2=quotient,
                even_relation=[list(pair) for pair in even],
                odd_relation=[list(pair) for pair in odd], units=units)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["certificate", "recompute", "archive"])
    parser.add_argument("--cxx", default="g++")
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--write", action="store_true", help="save recomputed products")
    args = parser.parse_args()
    if args.mode == "archive":
        with ThreadPoolExecutor(max_workers=4) as pool:
            futures = [pool.submit(verify_source, p, *span) for p, span in ARCHIVE_BLOCKS.items()]
            print("CRC and exact author rows:", [task.result() for task in futures])
    elif args.mode == "certificate":
        saved = json.loads(CERTIFICATE.read_text())
        assert [row["p"] for row in saved] == list(ROWS)
        for row in saved:
            assert high_index_row(row["p"], recorded=row) == row
        print("Five primes, both exact point-count bounds and 41 stored symbol powers verified.")
    else:
        with TemporaryDirectory() as directory:
            binary = build_engine(directory, args.cxx)
            for p, ell, xi, k, gen, width in [(37, 149, 16, 32, 2, 3), (37, 149, 16, 32, 19, 16)]:
                assert read_unit(binary, p, ell, xi, k, gen, width) == projected_unit(p, ell, xi, k)
            rows = []
            for p in ROWS:
                rows.append(high_index_row(p, binary, args.workers))
                print(f"{p}: all units recomputed in both orders", flush=True)
        if args.write:
            CERTIFICATE.write_text(json.dumps(rows, separators=(",", ":")) + "\n",
                                   encoding="ascii", newline="\n")
        else:
            assert rows == json.loads(CERTIFICATE.read_text())

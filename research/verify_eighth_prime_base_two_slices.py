"""Independent base-two DFT on complete frequency slices of the eighth prime."""
import argparse
import ctypes
from hashlib import file_digest
import json
from pathlib import Path
import tempfile
import time

import numpy as np

from verify_first_prime_beyond_hho import Polynomial, library, powers
from verify_third_prime_beyond_hho import update_json


def filenames(p, order):
    suffix = str(p) if order == 8 else f"{p}-order{order}"
    return f"parity-input-{suffix}.u32", f"parity-slices-{suffix}.u32"


def compute(p, g, m, n, order, directory):
    assert m*n == (p-1)//2 and m % order == 0 and n % 2
    src_name, dest_name = filenames(p, order)
    source, dest = directory / src_name, directory / dest_name
    long_powers = powers(pow(g, m, p), n, p)
    scalars = [pow(g, n*i, p) for i in range(m)]
    short_root = pow(g, 2*n*(m//order), p)
    matrix = [[pow(short_root, i*j, p) for i in range(order)] for j in range(order)]
    folded = np.memmap(source, mode="w+", dtype="<u4", shape=(order, n))
    for start in range(0, n, 1 << 16):
        end = min(n, start+(1 << 16))
        layer = np.zeros((order, end-start), dtype=np.uint64)
        for i, scalar in enumerate(scalars):
            y = long_powers[start:end]*scalar % p
            layer[i % order] += np.where(y & 1, y, p-y)
        layer %= p
        for j, row in enumerate(matrix):
            factors = np.array(row, dtype=np.uint64)[:, None]
            folded[j, start:end] = (layer*factors % p).sum(axis=0) % p
    folded.flush()
    del long_powers
    rp = powers(pow(g, 2*m, p), n, p)
    h = np.arange(n, dtype=np.uint64)
    up = (h*(h+1)//2) % n
    down = (up + n - h) % n
    front, back, kernel = rp[up], rp[down], rp[(n-down) % n]
    del rp, h, up, down
    dll = library()
    a, b, ab = Polynomial(), Polynomial(), Polynomial()
    for poly in (a, b, ab):
        dll.nmod_poly_init(ctypes.byref(poly), p)
    for poly in (a, b):
        dll.nmod_poly_fit_length(ctypes.byref(poly), n)
    np.ctypeslib.as_array(b.coeffs, (n,))[:] = kernel
    b.length = n
    del kernel
    spec = np.memmap(dest, mode="w+", dtype="<u4", shape=(order, n))
    for j in range(order):
        inp = np.ctypeslib.as_array(a.coeffs, (n,))
        inp[:] = front*folded[j] % p
        nz = np.flatnonzero(inp)
        a.length = int(nz[-1])+1 if len(nz) else 0
        dll.nmod_poly_mul(ctypes.byref(ab), ctypes.byref(a), ctypes.byref(b))
        values = np.zeros(n, dtype=np.uint64)
        if ab.length:
            coeffs = np.ctypeslib.as_array(ab.coeffs, (ab.length,))
            size = min(ab.length, n)
            values[:size] = coeffs[:size]
            if ab.length > n:
                values[:ab.length-n] += coeffs[n:]
        spec[j] = (values % p)*back % p
        assert int(spec[j, 0]) == int(folded[j].sum(dtype=np.uint64)) % p
    spec.flush()
    del spec, folded
    for poly in (a, b, ab):
        dll.nmod_poly_clear(ctypes.byref(poly))
    source.unlink()
    return dest


def compare(p, g, m, n, order, directory):
    period = m*n
    short = [j*(m//order) for j in range(order)]
    path = directory / filenames(p, order)[1]
    spec = np.memmap(path, mode="r", dtype="<u4", shape=(order, n))
    table = np.memmap(directory/f"bernoulli-{p}-crt.u32", mode="r", dtype="<u4", shape=(n, m))
    long_crt = m*pow(m, -1, n)
    scale = powers(pow(2, 2*long_crt, p), n, p)
    offsets = [i*n*pow(n, -1, m) % period for i in short]
    zeros = []
    checked = 0
    for start in range(0, n, 1 << 15):
        end = min(n, start+(1 << 15))
        long_part = np.arange(start, end, dtype=np.uint64)*long_crt % period
        block = np.asarray(table[start:end, short], dtype=np.uint64)
        for j, offset in enumerate(offsets):
            k = 2*((offset + long_part) % period)+2
            f = np.asarray(spec[j, start:end], dtype=np.uint64)
            den = (scale[start:end]*pow(2, 2*offset+2, p) % p+p-1) % p
            assert np.all(k < p-1) and np.all(den != 0)
            assert np.array_equal(f*k % p, den*block[:, j] % p)
            zeros.extend(map(int, k[block[:, j] == 0]))
            checked += len(k)
    with path.open("rb") as stream:
        digest = file_digest(stream, "sha256").hexdigest()
    return dict(p=p, g=g, m=m, n=n, order=order, short_frequencies=short,
                checked=checked, zeros=sorted(zeros), sha256=digest)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--order", type=int, choices=(3, 8), default=8)
    parser.add_argument("--small", action="store_true")
    parser.add_argument("--compute", action="store_true")
    parser.add_argument("--compare", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if not args.compute and not args.compare and not args.small:
        parser.error("select --small, --compute or --compare")
    if args.small:
        from verify_third_prime_beyond_hho import run
        from verify_seventh_prime_beyond_hho import joined_transform
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            for p, g, a, b, n, order in ((691, 3, 3, 5, 23, 3), (2017, 5, 16, 7, 9, 8)):
                standard = run(p, g, a, b, n, directory, 32)
                joined_transform(p, g, a, b, n, directory, 16)
                compute(p, g, a*b, n, order, directory)
                result = compare(p, g, a*b, n, order, directory)
                assert result["zeros"] == [
                    k for k in standard["irregular"] if ((k-2)//2) % (a*b//order) == 0
                ]
    params = (2147483857, 5, 168, 6391321, args.order)
    started = time.monotonic()
    if args.compute:
        args.cache.mkdir(exist_ok=True, parents=True)
        compute(*params, args.cache)
        print("base-two slices calculated", round(time.monotonic()-started, 3), flush=True)
    if args.compare:
        result = compare(*params, args.cache)
        result["seconds_this_invocation"] = round(time.monotonic()-started, 3)
        if args.output:
            update_json(args.output, result)
        print(json.dumps(result), flush=True)

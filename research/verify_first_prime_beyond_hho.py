"""Exact disk-backed Bernoulli transform for the first prime after the HHO table."""
import argparse
import ctypes
from ctypes.util import find_library
import json
import tempfile
import time
from math import isqrt
from pathlib import Path

import flint
import numpy as np
from threadpoolctl import threadpool_limits


class Polynomial(ctypes.Structure):
    _fields_ = [("coeffs", ctypes.POINTER(ctypes.c_uint64)),
                ("alloc", ctypes.c_int64), ("length", ctypes.c_int64),
                ("mod", ctypes.c_uint64 * 3)]


def library():
    libdir = Path(flint.__file__).resolve().parent.parent / "python_flint.libs"
    bundled = [f for f in libdir.glob("libflint*")
               if ".so" in f.name or f.suffix in (".dll", ".dylib")]
    path = str(bundled[0]) if bundled else find_library("flint")
    if not path or ctypes.sizeof(ctypes.c_void_p) != 8:
        raise RuntimeError("A 64-bit libflint (FLINT 3) is required")
    dll = ctypes.CDLL(path)
    pointer = ctypes.POINTER(Polynomial)
    for name, types in (
        ("nmod_poly_init", [pointer, ctypes.c_uint64]),
        ("nmod_poly_fit_length", [pointer, ctypes.c_int64]),
        ("nmod_poly_mul", [pointer, pointer, pointer]),
        ("nmod_poly_clear", [pointer]),
        ("flint_set_num_threads", [ctypes.c_int]),
    ):
        getattr(dll, name).argtypes = types
        getattr(dll, name).restype = None
    dll.flint_set_num_threads(2)
    return dll


def powers(base, length, p):
    result = np.empty(length, dtype=np.uint64)
    result[0] = 1
    filled = 1
    factor = base
    while filled < length:
        size = min(filled, length-filled)
        result[filled:filled+size] = result[:size] * factor % p
        filled *= 2
        factor = factor * factor % p
    return result


def first_pass(p, a, b, n, tile, file):
    m = a*b
    period = m*n
    g = p-2
    v = pow(g, m, p)
    v_powers = powers(v, n, p)
    j = np.arange(n, dtype=np.uint64)
    half_square = ((j*j % n) * ((n+1)//2)) % n
    chirp = v_powers[half_square]
    reverse = v_powers[(n-half_square) % n]
    dll = library()
    left, right, output = Polynomial(), Polynomial(), Polynomial()
    for poly in (left, right, output):
        dll.nmod_poly_init(ctypes.byref(poly), p)
    for poly in (left, right):
        dll.nmod_poly_fit_length(ctypes.byref(poly), n)
        poly.length = n
    left_data = np.ctypeslib.as_array(left.coeffs, (n,))
    np.ctypeslib.as_array(right.coeffs, (n,))[:] = reverse
    for row in range(m):
        r, s = divmod(row, b)
        scalar = pow(g, n*(b*r+a*s), p)
        positive = (v_powers * scalar % p) <= period
        left_data[:] = np.where(positive, chirp, p-chirp)
        dll.nmod_poly_mul(ctypes.byref(output), ctypes.byref(left), ctypes.byref(right))
        assert output.length == 2*n-1
        conv = np.ctypeslib.as_array(output.coeffs, (2*n-1,))
        data = conv[:n].copy()
        data[:-1] += conv[n:]
        data = ((data % p) * chirp % p).astype(np.uint32)
        assert int(data[0]) == (2*int(np.count_nonzero(positive))-n) % p
        for start in range(0, n, tile):
            size = min(tile, n-start)
            file.seek(4*(m*start+row*size))
            file.write(data[start:start+size].tobytes())
        if (row+1) % 40 == 0 or row+1 == m:
            print("large transforms", row+1, "/", m, flush=True)
    for poly in (left, right, output):
        dll.nmod_poly_clear(ctypes.byref(poly))


def split_matrix(root, order, p):
    indices = np.arange(order, dtype=np.uint64)
    entries = powers(root, order, p)[indices[:, None]*indices[None, :] % order]
    return (entries % 65536).astype(np.float64), (entries // 65536).astype(np.float64)


def small_transform(matrix, values, p):
    """All double dots are integers bounded by 149*131072**2 < 2**42."""
    lo, hi = matrix
    low = (values % 65536).astype(np.float64)
    high = (values // 65536).astype(np.float64)
    c0 = lo @ low
    c2 = hi @ high
    c1 = ((lo+hi) @ (low+high) - c0 - c2).astype(np.uint64)
    return (c0.astype(np.uint64) % p + (c1 % p) * 65536 +
            (c2.astype(np.uint64) % p) * ((1 << 32) % p)) % p


def inverses(arr, p):
    """Invert a block with a product tree; inputs must be units."""
    current = arr.ravel()
    levels = []
    while current.size > 1:
        if current.size & 1:
            current = np.append(current, np.uint64(1))
        levels.append(current)
        current = current[::2]*current[1::2] % p
    inverse = np.array([pow(int(current[0]), -1, p)], dtype=np.uint64)
    for level in reversed(levels):
        size = level.size//2
        res = np.empty(level.size, dtype=np.uint64)
        res[::2] = inverse[:size]*level[1::2] % p
        res[1::2] = inverse[:size]*level[::2] % p
        inverse = res
    return inverse[:arr.size].reshape(arr.shape)


def second_pass(p, a, b, n, tile, file):
    m, period, g = a*b, a*b*n, p-2
    mat_a = split_matrix(pow(g, b*n, p), a, p)
    mat_b = split_matrix(pow(g, a*n, p), b, p)
    # Row indices are the residues of k-1 modulo a and b.
    crt_rows = np.array([(i//b)*b*n*pow(b*n, -1, a) +
                         (i%b)*a*n*pow(a*n, -1, b) for i in range(m)],
                        dtype=np.uint64) % period
    crt_n = m*pow(m, -1, n)
    factor_rows = np.array([pow(g, int(t), p) for t in crt_rows], dtype=np.uint64)
    factor_n = powers(pow(g, crt_n, p), n, p)
    samples = {}
    sample_weights = {2, 4, 6, 12, 84, p-3, p-5, (p+1)//2}
    checksum = -1  # B0=1; the weighted B1 contribution is -2.
    irregular = []
    tested = 0
    file.seek(0)
    for start in range(0, n, tile):
        size = min(tile, n-start)
        raw = np.fromfile(file, dtype=np.uint32, count=m*size)
        layer = np.empty((a, b, size), dtype=np.uint64)
        for r in range(a):
            layer[r] = small_transform(mat_b, raw.reshape(a, b, size)[r], p)
        sums = small_transform(mat_a, layer.reshape(a, b*size), p).reshape(m, size)
        t = np.arange(start, start+size, dtype=np.uint64)
        residues = (crt_rows[:, None] + ((t*crt_n) % period)) % period
        k = residues + (residues % 2 == 0)*np.uint64(period) + 1
        power_two = p - (2 * (factor_rows[:, None] * factor_n[start:start+size] % p)) % p
        denom = (2*(p+1-power_two)) % p
        excluded = (k == p-1)
        denom[excluded] = 1
        inv = inverses(denom, p)
        bern = ((sums*k % p) * power_two % p) * inv % p
        bern[excluded] = p
        term = (bern*(k+1) % p)*power_two % p
        checksum = (checksum + int(term.sum(dtype=np.uint64))) % p
        tested += k.size - int(np.count_nonzero(excluded))
        candidates = (bern < 12) & ~excluded
        if p < 10000:
            candidates |= ~excluded
        else:
            for w in sample_weights:
                candidates |= (k == w) & ~excluded
        for ii, jj in zip(*np.nonzero(candidates)):
            weight, value = int(k[ii,jj]), int(bern[ii,jj])
            assert weight not in samples
            samples[weight] = value
            if value == 0:
                irregular.append(weight)
                print("irregular candidate", weight, flush=True)
        if start//tile % 40 == 0:
            print("short transforms through", start+size, "/", n, flush=True)
    assert tested == (p-3)//2 and checksum == p-4
    return {"p": p, "tested": tested, "checksum": checksum,
            "irregular": sorted(irregular), "samples": dict(sorted(samples.items()))}


def run(p, a, b, n, tile):
    assert (p-1)//2 == a*b*n
    assert all(all(x % d for d in range(2, isqrt(x)+1)) for x in (p, a, b, n))
    assert all(pow(2, (p-1)//q, p) != 1 for q in (2, a, b, n))
    started = time.perf_counter()
    with tempfile.TemporaryFile(mode="w+b") as file, threadpool_limits(limits=3):
        first_pass(p, a, b, n, tile, file)
        file.flush()
        result = second_pass(p, a, b, n, tile, file)
    print("wall seconds", round(time.perf_counter()-started, 3), flush=True)
    return result


def isolated_checks(result):
    dll = library()
    direct = dll.bernoulli_mod_p_harvey
    direct.argtypes = [ctypes.c_uint64, ctypes.c_uint64]
    direct.restype = ctypes.c_uint64
    assert all(direct(int(k), result["p"]) == expected
               for k, expected in result["samples"].items())
    return len(result["samples"])


def interval_certificate():
    def prime(x):
        return all(x % d for d in range(2, isqrt(x)+1))
    p = 2147483659
    assert [x for x in range(2**31, 2147483694) if prime(x)] == [p, 2147483693]
    assert (pow(2, p-1, p*p)-1)//p == 1891075182


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--small", action="store_true")
    options = parser.parse_args()
    if not options.full and not options.small:
        parser.error("select --small or --full")
    interval_certificate()
    if options.small:
        import sympy
        result = run(211, 3, 5, 7, 4)
        for k, value in result["samples"].items():
            z = sympy.bernoulli(k)
            assert value == int(z.p) * pow(int(z.q), -1, 211) % 211
        print("small exact comparisons:", len(result["samples"]))
        other = run(4003, 3, 23, 29, 8)
        print("4003 isolated checks:", isolated_checks(other))
        assert other["irregular"] == [82, 142, 2610]
    if options.full:
        result = run(2147483659, 3, 149, 2402107, 4096)
        print("independent isolated checks:", isolated_checks(result))
        assert result["irregular"] == []
        assert {k: v for k, v in result["samples"].items() if v < 12} == {
            108779720: 5, 227774616: 6, 527329792: 1, 1050214458: 11,
            1157772280: 2, 1516495010: 7, 1539439140: 11, 1570749852: 7}
        print(json.dumps(result))

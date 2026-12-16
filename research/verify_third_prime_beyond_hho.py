"""Exact resumable Voronoi transform for p=2147483713."""

import argparse
import ctypes
import json
import os
from math import gcd, isqrt
from pathlib import Path
import tempfile
import time

import numpy as np
from sympy import factorint, isprime
from threadpoolctl import threadpool_limits
from verify_first_prime_beyond_hho import Polynomial, library, powers, small_transform, split_matrix


def checked_parameters(p, g, a, b, n):
    assert isprime(p) and (p - 1) // 2 == a*b*n and n % 2
    assert gcd(a, b) == gcd(a*b, n) == 1
    assert all(pow(g, (p-1)//q, p) != 1 for q in factorint(p-1))


def interval_check():
    low, p, high = 2147483693, 2147483713, 2147483743
    def prime(x):
        return all(x % j for j in range(2, isqrt(x)+1))
    assert [x for x in range(low, high+1, 2) if prime(x)] == [low, p, high]
    assert (pow(2, p-1, p*p)-1)//p == 37704228


def update_json(path, data):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, sort_keys=True), encoding="utf-8")
    os.replace(tmp, path)


def long_transforms(p, g, a, b, n, rows, begin, checkpoint):
    m = a*b
    v = pow(g, m, p)
    long_powers = powers(v, n, p)
    dft_powers = powers(v*v % p, n, p)
    indices = np.arange(n, dtype=np.uint64)
    half_square = (indices*indices % n) * ((n+1)//2) % n
    chirp = dft_powers[half_square]
    reverse = dft_powers[(n-half_square) % n]
    cinv = pow(g, -1, p)
    dll = library()
    left, right, output = Polynomial(), Polynomial(), Polynomial()
    for poly in (left, right, output):
        dll.nmod_poly_init(ctypes.byref(poly), p)
    for poly in (left, right):
        dll.nmod_poly_fit_length(ctypes.byref(poly), n)
    right.length = n
    left_data = np.ctypeslib.as_array(left.coeffs, (n,))
    np.ctypeslib.as_array(right.coeffs, (n,))[:] = reverse
    started = time.perf_counter()
    for row in range(begin, m):
        r, s = divmod(row, b)
        y = long_powers * pow(g, n*(b*r+a*s), p) % p
        x = (y*cinv) % p
        weight = ((2*((g*x)//p) + (p+1-g)) % p) * y % p
        left_data[:] = weight*chirp % p
        nonzero = np.flatnonzero(left_data)
        left.length = int(nonzero[-1])+1 if nonzero.size else 0
        dll.nmod_poly_mul(ctypes.byref(output), ctypes.byref(left), ctypes.byref(right))
        data = np.zeros(n, dtype=np.uint64)
        if output.length:
            conv = np.ctypeslib.as_array(output.coeffs, (output.length,))
            copied = min(n, output.length)
            data[:copied] = conv[:copied]
            if output.length > n:
                data[:output.length-n] += conv[n:]
        data = (data % p)*chirp % p
        assert int(data[0]) == int(weight.sum(dtype=np.uint64)) % p
        rows[row] = data
        if (row+1) % 16 == 0 or row+1 == m:
            rows.flush()
            checkpoint(row+1)
            print("long rows", row+1, "/", m, "seconds", round(time.perf_counter()-started, 1), flush=True)
    for poly in (left, right, output):
        dll.nmod_poly_clear(ctypes.byref(poly))


def short_transforms(p, g, a, b, n, rows, tile):
    m, period, root = a*b, a*b*n, g*g % p
    mat_a = split_matrix(pow(root, b*n, p), a, p)
    mat_b = split_matrix(pow(root, a*n, p), b, p)
    row_crt = np.array([(i//b)*b*n*pow(b*n, -1, a) + (i%b)*a*n*pow(a*n, -1, b)
                        for i in range(m)], dtype=np.uint64) % period
    col_crt = m * pow(m, -1, n)
    tests = [0, 1, 7]
    checksum = {i: 0 for i in tests}
    factors = {i: (np.array([pow(root, -i*int(t), p) for t in row_crt], dtype=np.uint64),
                   powers(pow(root, -i*col_crt, p), n, p)) for i in tests[1:]}
    samples, skipped, tested = {}, None, 0
    marked = {2, 4, 6, 12, 84, p-3, p-5, (p-1)//2}
    for start in range(0, n, tile):
        end = min(start+tile, n)
        size = end-start
        raw = np.array(rows[:, start:end], dtype=np.uint64, order="C").reshape(a,b,size)
        layer = np.empty_like(raw)
        for r in range(a):
            layer[r] = small_transform(mat_b, raw[r], p)
        sums = small_transform(mat_a, layer.reshape(a,b*size), p).reshape(m,size)
        t = np.arange(start, end, dtype=np.uint64)
        ell = (row_crt[:,None] + (t*col_crt % period)) % period
        k = 2*ell+2
        checksum[0] = (checksum[0] + int(sums.sum(dtype=np.uint64))) % p
        for i in tests[1:]:
            rr, cc = factors[i]
            weighted = ((sums*rr[:,None] % p) * cc[start:end] % p)
            checksum[i] = (checksum[i] + int(weighted.sum(dtype=np.uint64))) % p
        excluded = k == p-1
        if np.any(excluded):
            assert skipped is None and int(excluded.sum()) == 1
            skipped = int(sums[excluded][0])
        tested += k.size - int(excluded.sum())
        candidates = (sums < 12) & ~excluded
        if p < 10000:
            candidates = ~excluded
        else:
            for w in marked:
                candidates |= k == w
        for ii, jj in zip(*np.nonzero(candidates)):
            weight, value = int(k[ii,jj]), int(sums[ii,jj])
            assert weight not in samples and 2 <= weight <= p-3
            samples[weight] = (value, value*weight*pow(pow(g,weight,p)-1,-1,p) % p)
            if not value:
                print("irregular direction", weight, flush=True)
        if start//tile % 64 == 0 or end == n:
            print("short axis", end, "/", n, flush=True)
    for i in tests:
        y = pow(g,i,p)
        x = y*pow(g,-1,p) % p
        assert checksum[i] == period*(2*(g*x//p)-(g-1))*y % p
    assert skipped == (pow(g, p-1, p*p)-1)//p and tested == (p-3)//2
    return {"p":p, "g":g, "lengths":[a,b,n], "tested":tested, "omitted_value":skipped,
            "inverse_checks":checksum, "samples":samples,
            "irregular":sorted(k for k,pair in samples.items() if pair[1] == 0)}


def single_checks(result):
    direct = library().bernoulli_mod_p_harvey
    direct.argtypes = [ctypes.c_uint64, ctypes.c_uint64]
    direct.restype = ctypes.c_uint64
    for k, (_, value) in result["samples"].items():
        actual = direct(int(k), result["p"])
        assert actual == value, (k, actual, value)


def quick_certificate(path):
    result = json.loads(path.read_text(encoding="utf-8"))
    p, g = result["p"], result["g"]
    checked_parameters(p, g, *result["lengths"])
    assert result["tested"] == (p-3)//2
    assert result["omitted_value"] == (pow(g,p-1,p*p)-1)//p
    assert set(result["inverse_checks"]) == {"0","1","7"}
    for i, actual in result["inverse_checks"].items():
        y = pow(g,int(i),p)
        x = y*pow(g,-1,p) % p
        assert actual == (p-1)//2*(2*(g*x//p)-(g-1))*y % p
    for k, (value, bern) in result["samples"].items():
        k = int(k)
        assert 2 <= k <= p-3 and k % 2 == 0
        assert (value*k - (pow(g,k,p)-1)*bern) % p == 0
    assert sorted(int(k) for k, (_, b) in result["samples"].items() if b == 0) == result["irregular"]
    single_checks(result)
    print("independent stored frequency checks", len(result["samples"]), flush=True)


def small_recurrence(result):
    """Akiyama--Tanigawa recurrence, using only field additions and inverses."""
    p = result["p"]
    differences = []
    for m in range(p-2):
        differences.append(pow(m+1, -1, p))
        for j in range(m, 0, -1):
            differences[j-1] = j*(differences[j-1]-differences[j]) % p
        if m >= 2 and m % 2 == 0:
            assert differences[0] == result["samples"][m][1]


def run(p, g, a, b, n, directory, tile):
    checked_parameters(p, g, a, b, n)
    directory.mkdir(exist_ok=True, parents=True)
    head = directory / f"voronoi-{p}.json"
    scratch = directory / f"voronoi-{p}.u32"
    signature = [p,g,a,b,n,"Voronoi-v1"]
    checkpoint = {"parameters":signature,"complete_rows":0}
    if head.exists():
        checkpoint = json.loads(head.read_text(encoding="utf-8"))
        assert checkpoint["parameters"] == signature
        assert scratch.stat().st_size == 4*a*b*n
    else:
        with scratch.open("xb") as handle:
            handle.truncate(4*a*b*n)
        update_json(head, checkpoint)
    def commit(count):
        checkpoint["complete_rows"] = count
        update_json(head,checkpoint)
    rows = np.memmap(scratch, mode="r+", dtype="<u4", shape=(a*b,n))
    start = time.perf_counter()
    with threadpool_limits(limits=3):
        if checkpoint["complete_rows"] < a*b:
            long_transforms(p,g,a,b,n,rows,checkpoint["complete_rows"],commit)
        result = short_transforms(p,g,a,b,n,rows,tile)
    single_checks(result)
    result["wall_seconds_this_invocation"] = round(time.perf_counter()-start,3)
    update_json(directory / f"cert-{p}.json", result)
    print(json.dumps({k:v for k,v in result.items() if k != "samples"}), flush=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--small", action="store_true")
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--certificate", type=Path)
    parser.add_argument("--cache",type=Path,default=Path(tempfile.gettempdir()) / "fermat-voronoi-hho3")
    args = parser.parse_args()
    if not args.small and not args.full and not args.certificate:
        parser.error("use --small, --full, and/or --certificate FILE")
    interval_check()
    if args.small:
        with tempfile.TemporaryDirectory() as td:
            for prime,g,aa,bb,nn in [(37,2,2,1,9),(691,3,3,5,23),(2017,5,16,7,9)]:
                small_recurrence(run(prime,g,aa,bb,nn,Path(td),4))
    if args.full:
        run(2147483713,5,32,33,251*4051,args.cache,1024)
    if args.certificate:
        quick_certificate(args.certificate)

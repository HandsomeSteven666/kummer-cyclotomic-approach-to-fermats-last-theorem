"""The eighth post-HHO prime. Full Voronoi spectrum and independent CM periods."""
import argparse
import json
from math import gcd, isqrt
from pathlib import Path
import tempfile
import time

from flint import fmpz_mat, fmpz_poly
import numpy as np

from verify_first_prime_beyond_hho import powers
from verify_seventh_prime_beyond_hho import joined_transform, reread
from verify_third_prime_beyond_hho import (
    quick_certificate, run, single_checks, small_recurrence, update_json,
)

P = 2147483857
PARAM = (P, 5, 8, 21, 6391321)
CACHE = Path(tempfile.gettempdir()) / "fermat-voronoi-hho8"


def interval():
    def prime(n):
        return n > 1 and all(n % d for d in range(2, isqrt(n) + 1))

    assert all(prime(q) for q in (2, 3, 7, 6391321))
    assert P - 1 == 16 * 3 * 7 * 6391321 and pow(5, P - 1, P) == 1
    assert all(gcd(pow(5, (P - 1) // q, P) - 1, P) == 1 for q in (2, 3, 7, 6391321))
    half = (P - 1) // 2
    assert pow(2, half, P) == 1
    assert all(pow(2, half // q, P) != 1 for q in (2, 3, 7, 6391321))
    assert (pow(2, P - 1, P**2) - 1) // P == 1980770545
    assert [q for q in range(2147483813, 2147483868, 2) if prime(q)] == [2147483813, P, 2147483867]


def class_number(coefficients):
    """Compute the norm in Z[X]/(X^d+1) by two integer algorithms."""
    d = len(coefficients)
    factor = fmpz_poly([1] + [0] * (d - 1) + [1])
    norm = int(factor.resultant(fmpz_poly(coefficients)))
    multiplication = fmpz_mat([
        [coefficients[i - j] if i >= j else -coefficients[d + i - j]
         for j in range(d)] for i in range(d)
    ])
    assert int(multiplication.det()) == norm
    h, remainder = divmod(abs(norm), 2**(d - 1))
    assert remainder == 0 and h > 0
    return h


def periods(p, g, f):
    d = f // 2
    n, remainder = divmod(p - 1, f)
    assert f % 4 == 0 and remainder == 0 and n > 1 and n % 2 and n * (p - 1) < 2**64
    gen = pow(g, n, p)
    assert len({pow(gen, j, p) for j in range(f)}) == f
    two = next(j for j in range(f) if pow(gen, j, p) == pow(2, n, p))
    roots = powers(pow(g, f, p), n, p)
    assert int(roots[0]) == 1 and int(roots[-1]) * pow(g, f, p) % p == 1
    e = []
    parity = []
    for _ in range(d):
        total = int(roots.sum(dtype=np.uint64))
        assert total % p == 0
        e.append(2 * (total // p) - n)
        parity.append(2 * int(np.count_nonzero(roots & 1)) - n)
        roots = roots * g % p
    # Multiplication by 2 moves a coset by 'two', even when 2 is not primitive.
    twisted = [0] * d
    for j, value in enumerate(e):
        shift, index = divmod(j + two, d)
        twisted[index] = (-1)**shift * value
    assert parity == [2*t - v for t, v in zip(twisted, e)]
    subfields = {}
    for b in range(4, f + 1, 4):
        if f % b == 0 and (f // b) % 2:
            half = b // 2
            folded = [sum((-1)**j * v for j, v in enumerate(e[i::half])) for i in range(half)]
            subfields[b] = class_number(folded)
    samples = {}
    for t in range(1, f, 2):
        z = pow(gen, t, p)
        k = n*t + 1
        b = sum(v*pow(z, j, p) for j, v in enumerate(parity)) % p
        h = sum(v*pow(z, j, p) for j, v in enumerate(e)) % p
        assert pow(2, k, p) != 1 and b == (pow(2, k, p) - 1)*h % p
        samples[k] = [b, h*k % p]
    irregular = [k for k, (_, v) in samples.items() if v == 0]
    assert (subfields[f] % p == 0) == bool(irregular)
    return dict(p=p, g=g, f=f, index=n, two_shift=two, signed_periods=parity,
                period_polynomial=e, class_numbers=subfields, samples=samples,
                irregular_weights=irregular)


def check_array(results, path):
    p, _, a, b, n = PARAM
    m = a*b
    assert path.stat().st_size == 4*m*n and results["p"] == p
    with path.open("rb") as array:
        for weight, (_, residue) in results["samples"].items():
            ell = (int(weight) - 2) // 2
            array.seek(4*((ell % n)*m + ell % m))
            assert int.from_bytes(array.read(4), "little") == residue


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("small", "full", "periods", "reconstruct"):
        parser.add_argument("--" + flag, action="store_true")
    parser.add_argument("--certificate", type=Path)
    parser.add_argument("--period-certificate", type=Path)
    parser.add_argument("--reconstruction-certificate", type=Path)
    parser.add_argument("--array", type=Path)
    parser.add_argument("--cache", type=Path, default=CACHE)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    interval()
    if not any((args.small, args.full, args.periods, args.reconstruct,
                args.certificate, args.period_certificate, args.reconstruction_certificate)):
        parser.error("select a calculation or a certificate")
    if args.small:
        with tempfile.TemporaryDirectory() as tmp:
            for params in ((37, 2, 2, 1, 9), (691, 3, 3, 5, 23), (2017, 5, 16, 7, 9)):
                standard = run(*params, Path(tmp), 32)
                small_recurrence(standard)
                reread(joined_transform(*params, Path(tmp), 16), standard, Path(tmp))
        for params in ((37, 2, 4), (97, 5, 32), (337, 10, 16)):
            single_checks(periods(*params))
    if args.certificate:
        quick_certificate(args.certificate)
    if args.reconstruction_certificate:
        stored = json.loads(args.reconstruction_certificate.read_text(encoding="utf-8"))
        standard = json.loads((args.cache / f"cert-{P}.json").read_text(encoding="utf-8"))
        expected_digest = stored["sha256"]
        assert (stored["p"], stored["g"], stored["m"], stored["n"]) == (P, 5, 168, PARAM[-1])
        assert stored["P_at_2"] == P - 4
        assert stored["P_at_inverse_d"] == {
            str(d): (-2*d*sum(pow(i, -2, P) for i in range(1, d)) - 2*pow(d, -1, P)) % P
            for d in (1, 2, 3, 5)
        }
        reread(stored, standard, args.cache)
        assert stored["sha256"] == expected_digest
    if args.periods or args.period_certificate:
        started = time.monotonic()
        result = periods(P, 5, 336)
        single_checks(result)
        result["wall_seconds"] = round(time.monotonic() - started, 3)
        print("CM degrees and minus class numbers mod p",
              {f: h % P for f, h in result["class_numbers"].items()},
              "irregular", result["irregular_weights"], flush=True)
        if args.period_certificate:
            stored = json.loads(args.period_certificate.read_text(encoding="utf-8"))
            assert all(json.loads(json.dumps(v)) == stored[k] for k, v in result.items() if k != "wall_seconds")
        if args.array:
            check_array(result, args.array)
        if args.output:
            update_json(args.output, result)
    if args.full:
        result = run(*PARAM, args.cache, 16384)
        if args.output:
            update_json(args.output, result)
    if args.reconstruct:
        result = joined_transform(*PARAM, args.cache, 8192)
        standard = json.loads((args.cache / f"cert-{P}.json").read_text(encoding="utf-8"))
        reread(result, standard, args.cache)
        if args.output:
            update_json(args.output, result)

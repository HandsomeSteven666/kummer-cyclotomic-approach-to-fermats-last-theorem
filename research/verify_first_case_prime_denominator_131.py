"""Checkpointed exact multi-minor certificate for the prime denominator 131."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from math import gcd, isqrt, prod
from pathlib import Path
from tempfile import gettempdir
from time import monotonic
from hashlib import sha256
import json
import zlib

from flint import fmpz, fmpz_mod_poly_ctx, nmod_poly

from pollaczek_polynomial_determinant_crt import polynomial_determinant_crt
from verify_common_factors_of_the_two_pollaczek_minors import exponent_blocks, polynomial_determinant
from verify_first_case_prime_pollaczek_rows_above_99 import stripped, threaded_resultant
from verify_first_case_pollaczek_large_prime_denominators import certify_prime


PRIOR_BOUND = 122204863959751338448016688817314
TRACE_CHECKS = {
    "head": (2448,"673a4cef104e18d0794ce25a6963f2c78b9aad7ba035ee75e20d8c0b3818283d"),
    "row0": (2477,"8e190e5f83ebaf74587b1e8abedc9d9da2e73f6136a335fa12bd362239d60665"),
    "row-1": (2534,"847c223c1cf50d5b38f1c5d58be068e39be18ac892136b44f6f72232c55fd6fd"),
}
RESULTANT_CHECKS = {
    "row0": (1099349, "05def0c9e8c7ecd2dad49249ff9a466db5e32ec437ea031e4f17ee1b1ce73445"),
    "row-1": (1118230, "1efb750e4f2c5545f5edbf5aa9828b74b9bb75af28c003daa6c923f436a9e52d"),
}
FACTORS = {2:5, 3:79, 5:65, 11:1, 13:54, 43:1, 53:6, 79:4, 131:7, 181:2,
           1301:4, 2731:2, 19319:2, 51691:2, 1095433:2, 37649197:2, 3851641:2,
           4673706701:4, 39508337150621:2, 33460212334628809861:2,
           40994005840727286877196375702867596392577114563736687049731:2}


def common_trace_support(coefficients, modulus, order_bound):
    """Return a proper integer divisor at a nonunit pivot or decide the common root support."""
    ring = fmpz_mod_poly_ctx(modulus)
    a = ring(coefficients[0])
    for vec in coefficients[1:]:
        b = ring(vec)
        while b:
            lead = int(b.leading_coefficient())
            divisor = gcd(lead, modulus)
            if divisor > 1:
                assert divisor < modulus
                return divisor
            b *= pow(lead, -1, modulus)
            a, b = b, a % b
        if a.degree() == 0:
            return True
    # D_k(t+1/t)-2 vanishes exactly at t**k=1. Repeated roots are allowed.
    x = ring([0, 1])
    product = ring([1])
    prev, current = ring([2]), x
    for k in range(1, order_bound+1):
        product = product*(current-2) % a
        if not product:
            return True
        prev, current = current, (x*current-prev) % a
    return not product.pow_mod(a.degree(), a)


def verify_integer_support(modulus, coefficients, order_bound=65):
    pending, counts, large_primes = [modulus], {}, []
    while pending:
        m = pending.pop()
        if m <= PRIOR_BOUND:
            status = "below bound"
        elif isqrt(m)**2 == m:
            pending.append(isqrt(m))
            status = "square"
        elif fmpz(m).is_probable_prime():
            certify_prime(m)
            assert pow(2,m-1,m*m) != 1
            large_primes.append(m)
            status = "non-Wieferich prime"
        else:
            result = common_trace_support(coefficients,m,order_bound)
            if result is True:
                status = "all common roots have small order"
            elif result is False:
                # A composite leaf can contain intrinsically allowed trace roots.
                # Factoring a leaf suffices; the complete large resultant stays unfactored.
                factors = fmpz(m).factor()
                assert len(factors)>1 or factors[0][1]>1
                assert prod(int(p)**e for p,e in factors) == m
                pending.extend(int(p) for p,_ in factors)
                status = "leaf factorization"
            else:
                assert m % result == 0
                pending.extend([result, m//result])
                status = "nonunit pivot"
        counts[status] = counts.get(status,0)+1
    print(f"support proof: {counts}, large prime leaves {large_primes}",flush=True)
    return counts, large_primes


def save(path, data):
    tmp = path.with_suffix(".tmp")
    tmp.write_bytes(zlib.compress(json.dumps(data).encode("ascii")))
    tmp.replace(path)


def load(path):
    return json.loads(zlib.decompress(path.read_bytes()))


def check_results(values, coefficients):
    for (tag,(bits,digest)), value in zip(RESULTANT_CHECKS.items(), values):
        assert value.bit_length() == bits
        assert sha256(value.to_bytes((bits+7)//8, "big")).hexdigest() == digest
    g = gcd(*values)
    assert g.bit_length() == 1610 and prod(p**e for p,e in FACTORS.items()) == g
    all_orders = set()
    for p in FACTORS:
        certify_prime(p)
        ring = fmpz_mod_poly_ctx(p)
        aa, bb, cc = [ring(items) for items in coefficients]
        common = aa.gcd(bb).gcd(cc)
        x = ring([0,1])
        prev, current = ring([2]), x
        rem = common
        for order in range(1,66):
            factor = (current-2).gcd(rem)
            if factor.degree() > 0:
                all_orders.add(order)
            while factor.degree() > 0:
                rem //= factor
                factor = (current-2).gcd(rem)
            prev, current = current, (x*current-prev) % common
        assert rem.degree() == 0
        if p > PRIOR_BOUND:
            assert (pow(2,p-1,p*p)-1)//p == 37021522583881215899866045756215646697123890828882803466725
            assert aa.gcd(bb) == aa.gcd(cc) == ring([-4,0,1])
    assert all_orders == {1,2,3,4,5,6,10,13,26}
    verify_integer_support(g,coefficients)
    return g


def main(folder, jobs, balanced, fast):
    folder.mkdir(parents=True, exist_ok=True)
    start = monotonic()
    head, tail = exponent_blocks(131)
    cache = {}
    futures = {}
    with ProcessPoolExecutor(max_workers=2) as pool:
        for index in (None, 0, -1):
            tag = "head" if index is None else f"row{index}"
            filename = folder/f"trace_{tag}.json.zlib"
            if filename.exists():
                coeffs = load(filename)
            else:
                rows = head.copy()
                if index is not None:
                    rows[index] = tail[index]
                det = polynomial_determinant if balanced else lambda rows: polynomial_determinant_crt(rows, jobs)
                f = stripped(rows, 65, det)
                coeffs = list(map(int, f))
                save(filename, coeffs)
            cache[tag] = coeffs
            assert TRACE_CHECKS[tag] == (len(coeffs)-1,sha256(json.dumps(coeffs).encode("ascii")).hexdigest())
            print(f"{tag} trace degree {len(coeffs)-1}, {monotonic()-start:.1f}s", flush=True)
            if index is not None:
                stored = folder/f"resultant_{tag}.hex"
                if not fast and not stored.exists():
                    futures[tag] = pool.submit(threaded_resultant,cache["head"],coeffs)
        if fast:
            from verify_pollaczek_trace_resultants_by_crt import verify
            verify(folder,jobs)
        values = []
        for tag in ("row0", "row-1"):
            prefix = "alternate_" if fast else ""
            stored = folder/f"{prefix}resultant_{tag}.hex"
            if tag in futures:
                val = futures[tag].result()
                temp = stored.with_suffix(".tmp")
                temp.write_text(hex(val), encoding="ascii")
                temp.replace(stored)
            else:
                val = int(stored.read_text(encoding="ascii"), 16)
            assert val > 0
            aa, bb = nmod_poly(cache["head"],1009), nmod_poly(cache[tag],1009)
            residue = int(aa.resultant(bb))
            assert residue == {"row0": 609, "row-1": 524}[tag]
            assert val % 1009 in {residue, (-residue) % 1009}
            print(f"{tag} resultant {val.bit_length()} bits, {monotonic()-start:.1f}s", flush=True)
            values.append(val)
    g = check_results(values,[cache[t] for t in ("head","row0","row-1")])
    print(f"gcd {g.bit_length()} bits = {g}", flush=True)
    return g


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path(gettempdir())/"flt-pollaczek-131-v1")
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--balanced", action="store_true")
    parser.add_argument("--fast", action="store_true",help="certified paired CRT resultants with Gram bounds")
    opts = parser.parse_args()
    main(opts.cache, opts.jobs, opts.balanced, opts.fast)

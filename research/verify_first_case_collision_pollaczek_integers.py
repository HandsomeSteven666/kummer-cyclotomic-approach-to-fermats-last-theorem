"""Prove the finite, all-exponent Pollaczek certificate at t=2."""

from argparse import ArgumentParser
from functools import cache
from hashlib import sha256
from math import gcd, isqrt, prod
from time import perf_counter

from flint import fmpz, fmpz_mat, fmpz_poly


@cache
def factor_support(value):
    """Reconstruct value and prove each prime with FLINT's fmpz_is_prime."""
    factors = [(int(p), e) for p, e in fmpz(value).factor()]
    assert prod(p**e for p, e in factors) == value
    assert all(fmpz(p).is_prime() for p, _ in factors)
    return frozenset(p for p, _ in factors)


def strip_prime(value, prime):
    while value % prime == 0:
        value //= prime
    return value


def two_minors_gcd(n):
    units = [j for j in range(1, n) if gcd(j, n) == 1]
    def minor(rows):
        entries = []
        for m in rows:
            inv = pow(n, -1, m)
            entries.append([1 << ((j*inv - 1) % m) for j in units])
        return int(fmpz_mat(entries).det())
    head, tail = minor(units), minor([n+b for b in units])
    assert head and tail
    return gcd(head, tail)


def minor_check(limit):
    known = set()
    digest = sha256()
    for n in range(4, limit + 1):
        g = two_minors_gcd(n)
        digest.update(f"{n}:{g}\n".encode("ascii"))
        remaining = g
        for p in known:
            remaining = strip_prime(remaining, p)
        for k in range(1, 2*n):
            if remaining == 1:
                break
            common = gcd(remaining, (1 << k)-1)
            if common > 1:
                for p in factor_support(common):
                    known.add(p)
                    remaining = strip_prime(remaining, p)
        if remaining > 1:
            known.update(factor_support(remaining))
    return known, digest.hexdigest()


def order_check(limit):
    known = set()
    digest = sha256()
    for r in range(3, 2*limit+2, 2):
        if not fmpz(r).is_prime():
            continue
        d = r - 1
        parts = [int(fmpz_poly.cyclotomic(k)(2)) for k in range(1, d+1)
                 if d % k == 0]
        assert prod(parts) == (1 << d) - 1
        for value in parts:
            known.update(factor_support(value))
        digest.update(f"{r}:{prod(parts)}\n".encode("ascii"))
    return known, digest.hexdigest()


def summarize(label, result, allow_small):
    primes, digest = result
    exceptional = sorted(p for p in primes if pow(2, p-1, p*p) == 1)
    assert all(p in allow_small for p in exceptional)
    print(label, "prime factors", len(primes), "largest", max(primes),
          "base-2 Wieferich", exceptional, "sha256", digest, flush=True)
    return primes


def weight_tables(limit, scale, max_weight):
    # Each positive or negative prime exponent belongs to a different axis.
    # The product of 1-(XY)^w corrects for the coprimality of the two sides.
    numerator = [1] + [0]*max_weight
    counts = [1]*(max_weight+1)
    for q in range(2, 2*limit+2):
        if not fmpz(q).is_prime():
            continue
        w = (q**scale-1).bit_length()
        for k in range(max_weight, w-1, -1):
            numerator[k] -= numerator[k-w]
        for k in range(w, max_weight+1):
            counts[k] += counts[k-w]
    return numerator, counts


def fraction_interval(limit):
    scale = 16
    max_j = 2*limit
    numerator, counts = weight_tables(limit, scale, scale*max_j)
    low = (2*limit).bit_length()-1
    certificate = []
    for j in range(low, max_j+1):
        weight = scale*j
        count = sum(numerator[k]*counts[weight-k]**2 for k in range(weight+1))
        if count < 1 << (j+1):
            break
        certificate.append((j, count))
    assert certificate
    digest = sha256("".join(f"{j}:{c}\n" for j, c in certificate).encode("ascii"))
    print("consecutive dyadic exponents", low, "through", certificate[-1][0],
          "final count", certificate[-1][1], "sha256", digest.hexdigest(), flush=True)
    return certificate[-1][1]


def signed_disk_endpoint(limit, bound, bit_budget):
    scale = 64
    max_weight = scale * bit_budget
    numerator, counts = weight_tables(limit, scale, max_weight)

    @cache
    def rectangle(a, b):
        assert 0 <= a <= max_weight and 0 <= b <= max_weight
        return sum(numerator[k] * counts[a-k] * counts[b-k]
                   for k in range(min(a, b)+1))

    for step in range(1, 128):
        rectangles = []
        for i in range(1, 32):
            width = bound * i // 32
            height = bound * isqrt(32**2-i**2) // 32
            assert width**2 + height**2 <= bound**2
            a = (width**scale).bit_length()-1
            b = (height**scale).bit_length()-1
            if rectangles and rectangles[-1][1] == b:
                rectangles.pop()
            rectangles.append((a, b))
        total = sum(rectangle(a, b) for a, b in rectangles)
        overlaps = sum(rectangle(a, next_b)
                       for (a, _), (_, next_b) in zip(rectangles, rectangles[1:]))
        new_bound = 2 * (total - overlaps)
        if new_bound <= bound:
            return bound, step-1
        bound = new_bound
    raise AssertionError("disk endpoint not reached")


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--limit", type=int, default=256)
    parser.add_argument("--part", choices=("all", "minors", "orders", "fractions"),
                        default="all")
    args = parser.parse_args()
    assert 4 <= args.limit <= 1000
    # These exponents already violate a published pair of first-case conditions.
    small = {p for p in range(5, max(2*args.limit+2, 1100)) if fmpz(p).is_prime()
             and (pow(2, p-1, p*p) != 1 or pow(3, p-1, p*p) != 1)}
    assert all(p in small for p in range(5, 2*args.limit+2) if fmpz(p).is_prime())
    start = perf_counter()
    support = set()
    if args.part in ("all", "minors"):
        support |= summarize("two minors", minor_check(args.limit), small)
    if args.part in ("all", "orders"):
        support |= summarize("orders", order_check(args.limit), small)
    if args.part in ("all", "fractions"):
        endpoint = fraction_interval(args.limit)
        if args.limit == 256:
            assert endpoint >= 1 << 151
            bound, steps = signed_disk_endpoint(256, 1 << 151, 160)
            assert (bound, steps) == (108524725899779136621164888661103079185147042302, 14)
            print("signed disk endpoint", bound, "after", steps, "extensions", flush=True)
    print("N", args.limit, "distinct factors in union", len(support),
          "elapsed seconds", round(perf_counter()-start, 2))

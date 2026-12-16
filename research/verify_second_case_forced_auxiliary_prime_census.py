"""Enumerate the primes forced by the three integral side roots, using the Weil bound."""

from argparse import ArgumentParser
from math import isqrt, prod


def primes_up_to(bound):
    sieve = bytearray(b"\x01") * (bound + 1)
    sieve[:2] = b"\x00\x00"
    for k in range(2, isqrt(bound) + 1):
        if sieve[k]:
            sieve[k*k::k] = b"\x00" * ((bound - k*k) // k + 1)
    return (i for i in range(2, bound + 1) if sieve[i])


def local_point(p, q):
    """Use s=1 and run through the p-th roots of -x**p-(1-x)**p."""
    e = (q - 1) // p
    target = pow(p, e, q)
    if target == 1:
        return (0, q - 1)
    coprime_part = e
    while coprime_part % p == 0:
        coprime_part //= p
    p_part = (q - 1) // coprime_part
    base = 2
    while pow(base, e, q) == 1:
        base += 1
    generator = pow(base, coprime_part, q)
    omega = pow(base, e, q)
    mu = [pow(omega, j, q) for j in range(p)]
    lift = {pow(generator, j*p, q): pow(generator, j, q)
            for j in range(p_part // p)}
    root_power = pow(p, -1, coprime_part)
    for x in range((q + 1) // 2 + 1):
        y = 1 - x
        value = (-pow(x, p, q) - pow(y, p, q)) % q
        if value == 0:
            roots = (0,)
        elif pow(value, e, q) != 1:
            continue
        else:
            candidate = pow(value, root_power, q)
            error = value * pow(candidate, -p, q) % q
            seed = candidate * lift[error] % q
            roots = (seed * z % q for z in mu)
        for z in roots:
            if pow(x + z, e, q) in (0, target) and pow(y + z, e, q) in (0, target):
                return (x, z)
    return None


def independent_pair_search(p, q):
    power = sorted({p * pow(a, p, q) % q for a in range(q)})
    for i, a in enumerate(power):
        for b in power[i:]:
            if (pow(1+a-b, p, q) + pow(1-a+b, p, q) + pow(a+b-1, p, q)) % q == 0:
                return True
    return False


def line_counts(p, q):
    """Count bottom points passing each cyclic root on the chart a+b=1."""
    e = (q - 1) // p
    g = 2
    while pow(g, e, q) == 1:
        g += 1
    omega = pow(g, e, q)
    logs = {pow(omega, i, q): i for i in range(p)}
    inverse = pow(p, -1, q)
    roots = {}
    for z in range(q):
        roots.setdefault(pow(z, p, q), []).append(z)
    counts = [0] * (p + 1)
    full = bottom = 0
    for x in range(q):
        y = 1 - x
        for z in roots.get((-pow(x, p, q) - pow(y, p, q)) % q, ()):
            bottom += 1
            first, second = (x+z)*inverse % q, (y+z)*inverse % q
            if first == 0:
                first = -inverse**2
            if second == 0:
                second = -inverse**2
            a, b = (logs[pow(k, e, q)] for k in (first, second))
            full += (a == b == 0)
            for i in range(p):
                counts[i] += ((a + i*b) % p == 0)
            counts[p] += (b == 0)
    assert sum(counts) == bottom + p * full
    return bottom, full, counts


def census(p):
    assert p >= 5 and all(p % i for i in range(2, isqrt(p) + 1))
    genus = 1 + p**3 * (p-3) // 2
    # Floor of (G+sqrt(G^2+p^2-1))^2, computed before rounding.
    d = genus**2 + p*p - 1
    bound = genus**2 + d + isqrt(4 * genus**2 * d)
    examined = 0
    forced = []
    for q in primes_up_to(bound):
        if q % p != 1:
            continue
        examined += 1
        point = local_point(p, q)
        if point is None:
            forced.append(q)
        else:
            x, z = point
            e = (q - 1) // p
            assert (pow(x, p, q) + pow(1-x, p, q) + pow(z, p, q)) % q == 0
            for side in (x+z, 1-x+z):
                assert pow(side, e, q) in (0, pow(p, e, q))
        if q <= 2000 or point is None:
            assert independent_pair_search(p, q) == (point is not None)
    return genus, bound, examined, forced, prod(forced)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("exponents", nargs="*", type=int, default=[5, 7])
    parser.add_argument("--lines", action="store_true")
    args = parser.parse_args()
    for exponent in args.exponents:
        result = census(exponent)
        print(exponent, result, flush=True)
        if args.lines:
            for prime in result[3]:
                print(exponent, prime, line_counts(exponent, prime))

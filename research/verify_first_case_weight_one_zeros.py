"""First-case slope obstruction and independent cyclotomic-ring logarithms."""

from argparse import ArgumentParser
from math import comb, isqrt

from flint import fmpz_mod_poly_ctx, nmod_poly


def primes_up_to(limit):
    flags = bytearray(b"\x01") * (limit + 1)
    flags[:2] = b"\x00\x00"
    for k in range(2, isqrt(limit) + 1):
        if flags[k]:
            flags[k*k::k] = bytes((limit - k*k)//k + 1)
    return [n for n in range(5, limit + 1) if flags[n]]


def coefficients(p, teich):
    inv = [0, 1]
    harmonic = 0
    terms = [0]
    for k in range(1, p):
        if k > 1:
            inv.append(-((p//k) * inv[p % k]) % p)
        fermat = ((teich[k] - k)//p) * inv[k] % p
        terms.append((harmonic - fermat) % p)
        harmonic = (harmonic + inv[k]) % p
    return terms, inv


def sieve(limit):
    counts = dict(primes=0, slopes=0, finite_log=0, common=0, cyclic=0)
    exceptions = {}
    final = {}
    for p in primes_up_to(limit):
        counts["primes"] += 1
        counts["slopes"] += p - 2
        modulus = p*p
        teich = [pow(k, p, modulus) for k in range(p)]
        allowed = [y for y in range(2, p)
                   if (teich[y] + teich[(1-y) % p] - 1) % modulus == 0]
        counts["finite_log"] += len(allowed)
        if not allowed and p > 61:
            continue
        terms, inverse = coefficients(p, teich)
        finite = nmod_poly(terms, p)
        if p <= 61:
            finite_log = nmod_poly(inverse, p)
            assert allowed == [y for y in range(2, p) if not finite_log(y)]
            assert all(terms[k] == (sum(inverse[1:k]) -
                       (pow(k, p-1, modulus)-1)//p) % p for k in range(1, p))
        common = {y for y in allowed if not finite(y)}
        cyclic = sorted(y for y in common
                        if inverse[(1-y) % p] in common and (1-inverse[y]) % p in common)
        counts["common"] += len(common)
        counts["cyclic"] += len(cyclic)
        if cyclic:
            exceptions[p] = cyclic
            if pow(2, p-1, modulus) == 1:
                final[p] = cyclic
        if p == 59:
            assert len(allowed) == 12 and not common
    return counts, exceptions, final


def odd_prime_blocks(limit):
    small = [3] + primes_up_to(isqrt(limit))
    length = 1 << 17
    for first in range(5, limit+1, 2*length):
        size = min(length, (limit-first)//2 + 1)
        last = first + 2*(size-1)
        flags = bytearray(b"\x01")*size
        for q in small:
            if q*q > last:
                break
            start = max(q*q, ((first+q-1)//q)*q)
            if start % 2 == 0:
                start += q
            if start <= last:
                index = (start-first)//2
                flags[index::q] = bytes((size-index-1)//q+1)
        for i, is_prime in enumerate(flags):
            if is_prime:
                yield first + 2*i


def coordinate_two_certificate(limit):
    # Independent coefficient recurrence, followed by a polynomial gcd over F_p.
    checked = 0
    gcds, survivors = {}, {}
    for p in odd_prime_blocks(limit):
        checked += 1
        modulus = p*p
        if pow(2, p-1, modulus) != 1:
            continue
        coefficient = -1
        polynomial = [0]
        for k in range(1, p):
            numerator = (coefficient*pow(k, p, modulus)+1) % modulus
            assert numerator % p == 0
            polynomial.append(numerator//p)
            if k+1 < p:
                coefficient = -coefficient*(p-k)*pow(k+1, -1, modulus) % modulus
        logpoly = nmod_poly([0]+[pow(k, -1, p) for k in range(1, p)], p)
        common = logpoly.gcd(nmod_poly(polynomial, p))
        x = nmod_poly([0, 1], p)
        rational_roots = common.gcd(x.pow_mod(p, common)-x)
        gcds[p] = str(rational_roots)
        roots = {int(v) for v, _ in rational_roots.roots()}-{0, 1}
        cyclic = sorted(y for y in roots if pow(1-y, -1, p) in roots
                        and (1-pow(y, -1, p)) % p in roots)
        if cyclic:
            survivors[p] = cyclic
    return checked, gcds, survivors


def order_p(n, p):
    assert n
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def exact_log_moment(p, r, precision, weight=1):
    """Compute the odd weight log(V(r))/tau coordinate modulo p^precision."""
    assert 1 <= weight <= p-2 and weight % 2
    modulus = p**precision
    ring = fmpz_mod_poly_ctx(modulus)
    z = ring.gen()
    relation = z**p - 1
    denominator = pow((1-pow(r, p, modulus)) % modulus, -1, modulus)
    split = [0] + [(-1)**k * (comb(p, k)//p) * pow(r, k, modulus) * denominator % modulus
                   for k in range(1, p)]
    g = ring(split)
    weights = [0] + [pow(k, weight*p**(precision-1), modulus) for k in range(1, p)]
    total = 0
    power = ring.one()
    for n in range(1, 2*precision + 3):
        power = (power*g) % relation
        v = order_p(n, p)
        if n-1-v < precision:
            scale = (-1)**(n+1) * p**(n-1-v) * pow(n//p**v, -1, modulus)
            total += scale * sum(int(c)*weights[k] for k, c in enumerate(power.coeffs()))
    return 2*total % modulus


def ring_checks():
    count = 0
    sixth = {}
    for p in (5, 7, 11, 13, 19, 31, 37, 59, 67, 109):
        precision = 5
        modulus = p**precision
        teich2 = [pow(k, p, p*p) for k in range(p)]
        terms, _ = coefficients(p, teich2)
        obstruction = nmod_poly(terms, p)
        for y in range(2, p):
            eta = pow(y, p**(precision-1), modulus)
            value = exact_log_moment(p, eta, precision)
            assert value % p == 0
            assert (value//p * (1-y) - 2*int(obstruction(y))) % p == 0
            assert (value + exact_log_moment(p, pow(eta, -1, modulus), precision)) % modulus == 0
            move = p**(1 + y % 3)
            change = (exact_log_moment(p, eta+move, precision)-value) % modulus
            assert change % move == 0 and (change//move * (1-y)**2 + 2) % p == 0
            if y == p-1:
                assert value == 0
            if (y*y-y+1) % p == 0:
                assert value != 0
                sixth[p, y] = order_p(value, p)
            count += 1
    return count, sixth


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--limit", type=int, default=20000)
    parser.add_argument("--coordinate-limit", type=int, default=100000000)
    args = parser.parse_args()
    limit = args.limit
    checked, sixth_values = ring_checks()
    counts, exceptions, final = sieve(limit)
    print("Cyclotomic residue discs:", checked, "| sixth-root depths:", sixth_values)
    print("Sieve through", limit, counts)
    print("Surviving complete cyclic orbits:", exceptions)
    print("After coordinate prime 2:", final)
    for p, slopes in exceptions.items():
        values = []
        for y in slopes:
            negative_log = ((1-pow(-y, p, p*p)-pow(1+y, p, p*p)) % (p*p))//p
            eta = pow(y, p**3, p**4)
            moment = exact_log_moment(p, eta, 4)
            values.append((y, negative_log, order_p(moment, p) if moment else ">=4"))
        print("Exponent, (slope, Q(-slope), c_y):", p, values)
    print("Coordinate-prime-first certificate through", args.coordinate_limit,
          coordinate_two_certificate(args.coordinate_limit))

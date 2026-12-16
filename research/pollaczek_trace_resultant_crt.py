"""Exact trace resultants using a reciprocal Sylvester bound and parallel CRT."""

from concurrent.futures import ProcessPoolExecutor
from math import isqrt

from flint import fmpz, fmpz_poly, nmod_poly


def reciprocal_from_trace(a):
    linear = fmpz_poly([1, 0, 1])
    result = fmpz_poly([a.leading_coefficient()])
    for depth in range(1, a.degree()+1):
        result *= linear
        result[depth] += a[a.degree()-depth]
    return result


def resultant_bits_bound(a, b):
    # Res(A#,B#) = Res(A,B)^2 for the monic trace inputs. Hadamard in
    # the reciprocal polynomials, before the change of variable, bounds this.
    assert a.leading_coefficient() == b.leading_coefficient() == 1
    norms = [sum(c*c for c in reciprocal_from_trace(poly)) for poly in (a, b)]
    doubled_bits = b.degree()*norms[0].bit_length() + a.degree()*norms[1].bit_length()
    return (doubled_bits+1)//2


def word_primes(required_bits):
    start = 1 << 30
    width = 1 << 20
    # Every generated prime exceeds 2^30, so this many primes already suffice.
    needed = (required_bits+1)//30+1
    primes = []
    while len(primes) < needed:
        stop = start+width
        assert stop < 2**32
        flags = bytearray([1])*width
        for candidate in range(2, isqrt(stop-1)+1):
            # Composite sieve strides are harmless and save a second prime table.
            offset = (-start) % candidate
            if offset < width:
                flags[offset::candidate] = bytes((width-1-offset)//candidate+1)
        primes.extend(i+start for i, live in enumerate(flags) if live)
        start = stop
    return primes[:needed]


def combine(items):
    while len(items) > 1:
        merged = []
        for i in range(0, len(items)-1, 2):
            a, m = items[i]
            b, n = items[i+1]
            merged.append((a+m*((b-a)*pow(m, -1, n) % n), m*n))
        if len(items) % 2:
            merged.append(items[-1])
        items = merged
    return items[0]


def residue_block(task):
    coeffs_a, coeffs_b, primes = task
    a, b = fmpz_poly(coeffs_a), fmpz_poly(coeffs_b)
    residues = []
    for ell in primes:
        residue = nmod_poly(a, ell).resultant(nmod_poly(b, ell))
        residues.append((fmpz(int(residue)), fmpz(ell)))
    v, m = combine(residues)
    return int(v), int(m)


def exact_trace_resultant(a, b, jobs=4):
    bound = resultant_bits_bound(a, b)
    primes = word_primes(bound)
    coeffs_a, coeffs_b = list(map(int, a)), list(map(int, b))
    # Amortize polynomial construction and Windows process serialization.
    parts = min(2*jobs, len(primes))
    tasks = [(coeffs_a, coeffs_b, primes[j::parts]) for j in range(parts)]
    if jobs == 1:
        items = [residue_block(t) for t in tasks]
    else:
        with ProcessPoolExecutor(max_workers=jobs) as pool:
            items = list(pool.map(residue_block, tasks))
    v, m = combine([(fmpz(value), fmpz(modulus)) for value, modulus in items])
    assert m > (fmpz(1) << (bound+1))
    signed = v if 2*v <= m else v-m
    assert abs(signed) < (fmpz(1) << bound)
    return int(signed)

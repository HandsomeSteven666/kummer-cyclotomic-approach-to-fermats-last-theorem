"""Certificates for FIRST_CASE_FILTERED_SIDE_SQUARES.md."""

from argparse import ArgumentParser
from math import factorial, isqrt, prod

from flint import fmpq, fmpz, fmpz_mod_poly_ctx, fmpz_poly, nmod_mat
from sympy import factorint, primerange

from first_case_cumulant_resultant_checks import divisor_certificate
from verify_first_case_cross_side_kernel import SplitModulus, monic_gcd, remove_factors
from verify_uniform_small_irregularity_splitting import batch_common_divisors


def harmonic():
    # row[j] = j! S(n,j); its sum is the nth ordered Bell number.
    row = [fmpz(1)]
    numbers = []
    for n in range(1, 5049):
        row = [fmpz(0)] + [(row[j - 1] + row[j]) * j for j in range(1, n)] + [row[-1] * n]
        if n % 2 == 0:
            numbers.append(sum(row, fmpz(0)))
    assert len(numbers) == 2524
    x = fmpz_poly([0, 1])
    cumulant = x
    for n in range(2, 52):
        cumulant = x * (1 - x) * cumulant.derivative()
        if n % 2:
            assert cumulant(2) == 2 * numbers[(n-3)//2]
    shared = batch_common_divisors(numbers)
    all_primes = set()
    for value in set(shared):
        factors = factorint(int(value))
        assert prod(q ** e for q, e in factors.items()) == value
        assert all(fmpz(q).is_prime() for q in factors)
        all_primes.update(factors)
    largest = max(all_primes)
    print("Largest shared ordered-Bell prime:", largest, flush=True)
    print("Shared primes above 500000:", [(q, [2*i+3 for i, g in enumerate(shared) if g % q == 0])
                                           for q in sorted(all_primes) if q > 500000], flush=True)
    assert largest == 265207


def triple_coefficients(limit):
    """No simultaneous vanishing on an orbit of six elements."""
    zero = fmpz_poly(0)
    x = fmpz_poly([0, 1])
    powers = []
    next_power = [fmpz_poly(1), zero, zero]
    coeffs = [1]
    checks = 0
    for m in range(3, limit+1, 2):
        while len(powers) < len(coeffs):
            powers.append(next_power)
            a, b, c = next_power
            next_power = [c, a-3*c, b+x*c]
        if m >= 207:
            remainders = [sum((a * r[j] for a, r in zip(coeffs, powers)), zero) for j in range(3)]
            certificate = divisor_certificate(remainders)
            assert certificate and remove_factors(certificate, factorial(m+2)) == 1, m
            checks += 1
        coeffs = [(j+1)**2 * (coeffs[j] if j < len(coeffs) else 0)
                  - (j+1)*(4*j+2)*(coeffs[j-1] if j else 0) for j in range(len(coeffs)+1)]
    print("Six-point cubic remainder certificates:", checks, flush=True)


def pair_coefficients(limit):
    """On the common prime divisors of low B_s, two side zeros are excluded."""
    small = factorial(1500)
    moduli = {s: remove_factors(int(abs(fmpq.bernoulli(s).p)), small)
              for s in range(208, limit+2, 2)}
    x = fmpz_poly([0, 1])
    base = x * (1 - x)
    cumulant = x
    leaves = 0
    pairs = 0
    for m in range(2, limit+1):
        cumulant = base * cumulant.derivative()
        if m < 207 or m % 2 == 0:
            continue
        coefficients = (cumulant // base).coeffs()
        for s in range(208, m+2, 2):
            pairs += 1
            work = [moduli[s]] if moduli[s] > 1 else []
            while work:
                modulus = work.pop()
                ring = fmpz_mod_poly_ctx(modulus)
                y = ring([0, 1])
                try:
                    g = monic_gcd(ring(coefficients), ring(coefficients[::-1]), modulus)
                    while g.degree() > 0:
                        removed = monic_gcd(g, y*y-y+1, modulus)
                        if removed.degree() == 0:
                            break
                        g //= removed
                except SplitModulus as err:
                    divisor = err.args[0]
                    assert 1 < divisor < modulus
                    work.extend(set((divisor, modulus//divisor)))
                else:
                    if g.degree() > 0:
                        assert fmpz(modulus).is_prime(), (m, s, modulus, g.degree())
                        assert pow(2, modulus-1, modulus**2) != 1, (m, s, modulus, g.degree())
                        print("Discarded non-Wieferich prime", m, s, modulus, flush=True)
                    leaves += 1
    print("Checked (m,s) pairs and nontrivial modulus branches:", pairs, leaves, flush=True)


def restricted_local_ranks():
    checks = 0
    for p in primerange(7, 260):
        ring = fmpz_mod_poly_ctx(p)
        t = ring([0, 1])
        cumulant = t
        active = []
        for m in range(2, p-3):
            cumulant = t * (1-t) * cumulant.derivative()
            if m % 2 == 0:
                continue
            assert not cumulant(pow(2, -1, p))
            assert (int(cumulant(-1)) + int(cumulant(2))) % p == 0
            if cumulant(2):
                active.append(m)
            n = (isqrt(4*m+1)-1)//2
            if n:
                matrix = nmod_mat([[pow(b, k, p) for b in range(1, n+1)] for k in active], p)
                assert matrix.rank() == n, (p, m, n)
                checks += 1
    print("Truncated harmonic orbit ranks:", checks, flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("harmonic", "triple", "pair", "rank"))
    parser.add_argument("--limit", type=int, default=305)
    args = parser.parse_args()
    if args.mode == "harmonic":
        harmonic()
    elif args.mode == "triple":
        triple_coefficients(args.limit)
    elif args.mode == "pair":
        pair_coefficients(args.limit)
    else:
        restricted_local_ranks()

"""Check character moments at odd prime-power Pollaczek denominators."""

from argparse import ArgumentParser
import csv
from functools import cache
from math import gcd
from pathlib import Path

from flint import fmpz, nmod_mat, nmod_poly
from sympy import primerange, primitive_root


def prime_powers(limit):
    out = []
    for q in primerange(3, limit+1):
        n = q
        while n <= limit:
            out.append((n, q))
            n *= q
    return sorted(out)


@cache
def half_residues(n, q):
    g = int(primitive_root(n))
    h = (n-n//q)//2
    s = 1
    residues = []
    for _ in range(h):
        residues.append(s)
        s = (s*g) % n
    assert s == n-1 and len(set(residues)) == h
    return residues


@cache
def moments(n, q, ell):
    vals = half_residues(n, q)
    h = len(vals)
    x = nmod_poly([0, 1], ell)
    odd = x**h+1
    even = x**h-1
    parity = [1 if s % 2 == 0 else -1 for s in vals]
    a = nmod_poly([2*s-n for s in vals], ell)
    signed = nmod_poly(parity, ell)
    # On odd characters the fourth row is n/2 times the signed row.
    missing_odd = odd.gcd(a).gcd(signed)
    weighted = nmod_poly([(2*s-n)*sgn for s, sgn in zip(vals, parity)], ell)
    all_even = nmod_poly([1]*h, ell)
    missing_even = even.gcd(all_even).gcd(weighted)
    b = nmod_poly([s*s+(n-s)**2 for s in vals], ell)
    signed_square = nmod_poly([z*(s*s+(n-s)**2) for s, z in zip(vals, parity)], ell)
    six_odd = missing_odd.gcd(signed_square)
    six_even = missing_even.gcd(b)
    if n % ell and (2*h) % ell:
        assert missing_odd == odd.gcd(a)
        even_nontrivial = even // (x-1)
        twice = next(i for i, s in enumerate(vals) if s == 2 or s == n-2)
        assert missing_even == even_nontrivial.gcd(b*(1-4*x**twice))
        u = x**twice if vals[twice] == 2 else -(x**twice)
        cube = nmod_poly([s**3-(n-s)**3 for s in vals], ell)
        assert six_even == even_nontrivial.gcd(b)
        assert six_odd == odd.gcd(a).gcd((1-8*u)*cube)
    return (missing_odd.degree() == 0 and missing_even.degree() == 0,
            six_odd.degree() == 0 and six_even.degree() == 0)


def check_small_rows():
    tested = 0
    for n, q in prime_powers(64):
        if n < 4:
            continue
        units = [s for s in range(1, n) if gcd(s, n) == 1]
        for ell in (5, 7, 11, 19, 23, 31):
            rows = []
            extra = []
            for b in units:
                sb = [(s*b) % n for s in units]
                rows.extend(([1]*len(units), sb, [(-1)**s for s in sb],
                             [s*(-1)**s for s in sb]))
                extra.extend(([s*s for s in sb], [s*s*(-1)**s for s in sb]))
            assert moments(n, q, ell) == tuple(nmod_mat(matrix, ell).rank() == len(units)
                                                for matrix in (rows, rows+extra))
            tested += 1
    print("Direct four- and six-weight orbit comparisons:", tested)


def check_teichmueller_twist():
    tested = 0
    for ell in (5, 7, 11, 19, 23, 31):
        for n in range(3, 36, 2):
            if n % ell == 0:
                continue
            modulus = ell**2
            def block(s, k):
                value = sum(a*pow(a, k*ell, modulus) for a in range(s, s+n*ell, n))
                assert value % ell == 0
                return (value//ell)*pow(n, -1, ell) % ell
            for s in range(2*ell):
                for k, numerator, denominator in ((1, s*(s-n), 2*n),
                                                  (2, s*(s-n)*(2*s-n), 6*n)):
                    assert (block(s,k)-block(0,k)-numerator*pow(denominator,-1,ell)) % ell == 0
                    tested += 1
    print("Local twist identities:", tested)


def count_branches(limit):
    source = Path(__file__).with_name("first_case_small_totally_real_invariants.csv")
    groups = []
    with source.open(encoding="utf-8") as table:
        for row in list(csv.reader(table))[1:]:
            coeff = row[1]
            if coeff in ("1 0", "1 -1 -1"):  # equiharmonic and the CM fiber
                continue
            primes = sorted((int(p) for p, _ in fmpz(row[2]).factor() if p >= 5), reverse=True)
            assert primes
            groups.append((coeff, primes))
    denoms = [(n, q) for n, q in prime_powers(limit) if n > 128]
    for coeff, primes in groups:
        left4 = [n for n, q in denoms if not any(moments(n, q, p)[0] for p in primes)]
        left = [n for n, q in denoms if not any(moments(n, q, p)[1] for p in primes)]
        print(coeff, "|", len(denoms)-len(left4), "->", len(denoms)-len(left), "/", len(denoms),
              "| remaining", ",".join(map(str, left)) if len(left) <= 15 else str(left[:7])+" ...", flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=4096)
    args = parser.parse_args()
    check_small_rows()
    check_teichmueller_twist()
    count_branches(args.limit)

"""Verify the fixed mixed-minor certificates at composite denominators 80..99."""

import json
from argparse import ArgumentParser
from functools import cache
from math import gcd, isqrt, prod
from pathlib import Path

from flint import fmpz_poly, nmod_mat, nmod_poly

from verify_common_factors_of_the_two_pollaczek_minors import exponent_blocks, polynomial_determinant, reduction
from verify_first_case_pollaczek_large_prime_denominators import reciprocal_trace


DATA = Path(__file__).with_name("first_case_pollaczek_composite_denominators_80_to_99.json")
CYCLOTOMICS = [fmpz_poly.cyclotomic(q) for q in range(1, 56)]


def saturated_trace(rows):
    polynomial = polynomial_determinant(rows)
    assert polynomial and polynomial.leading_coefficient() == 1 and abs(polynomial[0]) == 1
    for cyclotomic in CYCLOTOMICS:
        while True:
            quotient, remainder = divmod(polynomial, cyclotomic)
            if remainder:
                break
            polynomial = quotient
    return reciprocal_trace(polynomial)


def prime_certifier(proofs):
    @cache
    def is_prime(p):
        if p <= 10**7:
            return p >= 2 and all(p % d for d in range(2, isqrt(p)+1))
        proof = proofs[str(p)]
        a = proof["witness"]
        factors = [(int(q), e) for q, e in proof["factors"].items()]
        return (all(isinstance(e, int) and e > 0 for _, e in factors)
                and prod(q**e for q, e in factors) == p-1 and pow(a, p-1, p) == 1
                and all(q < p and is_prime(q) and gcd(pow(a, (p-1)//q, p)-1, p) == 1
                        for q, _ in factors))
    return is_prime


def verify_residual_prime(n, p, head, tail):
    assert (n, p) == (87, 1093)
    x = nmod_poly([0, 1], p)
    large_orders = x**(p-1) - 1
    for q in range(1, 56):
        if (p-1) % q == 0:
            large_orders, remainder = divmod(large_orders, reduction(CYCLOTOMICS[q-1], p))
            assert not remainder
    h = reduction(polynomial_determinant(head), p)
    assert large_orders.degree() == 960 and h.gcd(large_orders) == x**2 + 410*x + 1
    assert (x - 746)*(x - 1030) == x**2 + 410*x + 1
    for t, residue in ((746, 813), (1030, 203)):
        tail_matrix = nmod_mat([[pow(t, e, p) for e in row] for row in tail], p)
        assert tail_matrix.det() == residue
    failures = []
    for t in range(1, p):
        if any(pow(t, k, p) == 1 for k in range(1, 56)):
            continue
        powers = [pow(t, k, p) for k in range(2*n)]
        def rank(rows):
            return nmod_mat([[powers[e] for e in row] for row in rows], p).rank()
        head_rank = rank(head)
        if head_rank < len(head):
            tail_rank = rank(tail)
            assert tail_rank == len(head)
            failures.append((t, head_rank, tail_rank))
    assert failures == [(746, 55, 56), (1030, 55, 56)]


def verify(case, is_prime):
    n = case["n"]
    units = [j for j in range(1, n) if gcd(j, n) == 1]
    head, tail = exponent_blocks(n)
    a = saturated_trace(head)
    resultants, degrees = [], [a.degree()]
    for indices in case["rows"]:
        rows = head.copy()
        for b in indices:
            position = units.index(b)
            rows[position] = tail[position]
        c = saturated_trace(rows)
        value = abs(int(a.resultant(c)))
        assert value > 0
        resultants.append(value)
        degrees.append(c.degree())
    assert degrees == case["degrees"]
    assert [r.bit_length() for r in resultants] == case["bits"]
    common = gcd(*resultants)
    assert common.bit_length() == case["gcd_bits"]
    factors = {int(p): e for p, e in case["factors"].items()}
    assert all(e > 0 and is_prime(p) for p, e in factors.items())
    assert prod(p**e for p, e in factors.items()) == common
    exceptional = [p for p in factors if p > 2 and pow(2, p-1, p*p) == 1]
    assert exceptional == ([1093] if n == 87 else [])
    for p in exceptional:
        verify_residual_prime(n, p, head, tail)
    print(f"n={n}, rows={case['rows']}, degrees={degrees}, gcd bits={common.bit_length()},"
          f" {len(factors)} prime divisors, maximum={max(factors, default=1)}", flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int, nargs="*", help="default: every listed composite")
    selected = set(parser.parse_args().n)
    data = json.loads(DATA.read_text(encoding="utf8"))
    cases = data["cases"]
    expected = [n for n in range(80, 100) if any(n % i == 0 for i in range(2, isqrt(n)+1))]
    assert [case["n"] for case in cases] == expected
    if selected.difference(expected):
        parser.error("unlisted denominator")
    is_prime = prime_certifier(data["lucas_certificates"])
    for case in cases:
        if not selected or case["n"] in selected:
            verify(case, is_prime)

"""Exact trace-resultant certificates for composite Pollaczek denominators 64--78."""

from argparse import ArgumentParser
from math import gcd, prod

from flint import fmpz, fmpz_poly

from verify_common_factors_of_the_two_pollaczek_minors import (
    exponent_blocks, polynomial_determinant,
)
from verify_first_case_pollaczek_large_prime_denominators import reciprocal_trace


DENOMINATORS = (64, 65, 66, 68, 69, 70, 72, 74, 75, 76, 77, 78)
CERTIFICATES = {
    64: ((381,403,424), (28935,30427), 1435640999258177),
    65: ((437,446,483), (44935,47915), 107),
    66: ((276,307,315), (11469,11765), 19231),
    68: ((398,420,413), (30105,29994), 564632017),
    69: ((474,485,526), (45825,48871), 21796416731),
    70: ((324,357,369), (16235,16841), 243613),
    72: ((371,405,394), (20299,20010), 1358821),
    74: ((493,512,519), (45018,45834), 1398246620401),
    75: ((500,517,555), (44341,46893), 5797259381),
    76: ((511,539,564), (47216,49115), 221203),
    77: ((656,667,702), (94113,97857), 19916791),
    78: ((389,427,417), (20811,20583), 769),
}


def stripped(rows, order_limit):
    poly = polynomial_determinant(rows)
    assert poly
    for order in range(1, order_limit+1):
        cyclotomic = fmpz_poly.cyclotomic(order)
        while True:
            q, r = divmod(poly, cyclotomic)
            if r:
                break
            poly = q
    return reciprocal_trace(poly)


def verify(n, order_limit):
    head_rows, tail_rows = exponent_blocks(n)
    head = stripped(head_rows, order_limit)
    resultants, degrees = [], [head.degree()]
    for index in (0, -1):
        rows = head_rows.copy()
        rows[index] = tail_rows[index]
        other = stripped(rows, order_limit)
        resultants.append(int(head.resultant(other)))
        degrees.append(other.degree())
    g = gcd(*resultants)
    assert g
    print(n, "degrees", degrees, "bits", [v.bit_length() for v in resultants],
          "gcd", g, flush=True)
    factors = [(int(p), e) for p,e in fmpz(g).factor()]
    assert prod(p**e for p,e in factors)==g
    assert all(fmpz(p).is_prime() for p,_ in factors)
    assert all(p == 2 or pow(2,p-1,p*p)!=1 for p,_ in factors)
    if order_limit == (37 if n<=72 else 39):
        assert (tuple(degrees), tuple(v.bit_length() for v in resultants),
                max(p for p,_ in factors)) == CERTIFICATES[n]
    print(n, "proved factors", factors, flush=True)


if __name__ == "__main__":
    cli = ArgumentParser()
    cli.add_argument("denominators", type=int, nargs="*")
    cli.add_argument("--order-limit", type=int)
    args = cli.parse_args()
    for n in args.denominators or DENOMINATORS:
        assert n in DENOMINATORS
        verify(n, args.order_limit or (37 if n<=72 else 39))

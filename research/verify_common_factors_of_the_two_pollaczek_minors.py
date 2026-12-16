"""Certify the two fixed Pollaczek minors over Z[T]. Requires python-flint."""

from argparse import ArgumentParser
from math import gcd, isqrt, prod

from flint import fmpz_mat, fmpz_poly, nmod_mat, nmod_poly


ONE = fmpz_poly([1])


def exponent_blocks(n):
    units = [j for j in range(1, n) if gcd(j, n) == 1]
    blocks = []
    for offset, normalization in ((0, 1), (n, 2)):
        rows = []
        for b in units:
            modulus = offset + b
            inverse = pow(n, -1, modulus)
            exponents = [1 + (j * inverse - 1) % modulus for j in units]
            assert min(exponents) == normalization
            rows.append([a - normalization for a in exponents])
        blocks.append(rows)
    return blocks


def polynomial_determinant(rows):
    # Cauchy's inequality and Hadamard give |coefficient| <= h^(h/2).
    h = len(rows)
    shift = (h**h).bit_length() // 2 + 2
    base = 1 << shift
    half = base // 2
    determinant = int(fmpz_mat([[1 << (shift * e) for e in row]
                                for row in rows]).det())
    digits = []
    while determinant:
        digit = ((determinant + half) & (base - 1)) - half
        digits.append(digit)
        determinant = (determinant - digit) >> shift
    poly = fmpz_poly(digits)
    direct = fmpz_mat([[(-2)**e for e in row] for row in rows]).det()
    assert poly(-2) == direct
    return poly


def reduction(poly, p):
    return nmod_poly([int(c) % p for c in poly.coeffs()], p)


def modular_certificate(left, right):
    # One prime of coprime reduction suffices because both inputs are monic.
    for p in (1009, 10007, 65537, 1000003, 1000000007):
        if reduction(left, p).gcd(reduction(right, p)).degree() == 0:
            return p
    raise ArithmeticError("add another prime to certify coprimality")


def verify(n, verbose):
    head_rows, tail_rows = exponent_blocks(n)
    head, tail = map(polynomial_determinant, (head_rows, tail_rows))
    h = len(head_rows)
    degree = (n - 2) * h // 2
    for poly, deg in ((head, degree), (tail, 3 * degree)):
        assert poly.degree() == deg and poly[deg] == 1 and abs(poly[0]) == 1
    common = head.gcd(tail)
    orders = sorted((poly.is_cyclotomic(), exp) for poly, exp in common.factor()[1])
    if any(order == 0 for order, _ in orders):
        raise ValueError(f"n={n} has a noncyclotomic common factor: {common.factor()}")
    reconstructed = prod((fmpz_poly.cyclotomic(k)**e for k, e in orders), start=ONE)
    assert reconstructed == common
    if n >= 5 and all(n % j for j in range(2, isqrt(n) + 1)):
        s = (n - 1) // 2
        lower = [(1, 3*s-2), (2, 2*s-2)]
        lower += [(q, (n-1)//q-1) for q in range(3, s+1)]
        if n <= 64:
            assert lower == orders
        else:
            assert all(dict(orders).get(q, 0) >= e for q, e in lower)
    left, r1 = divmod(head, reconstructed)
    right, r2 = divmod(tail, reconstructed)
    assert not r1 and not r2
    prime = modular_certificate(left, right)
    if n == 8:
        assert abs(left.resultant(right)) == (5 * 7 * 199)**2
    if n in (13, 14, 16, 19):
        p, t, order, value = {
            13: (569, 76, 8, 244),
            14: (5477, 2791, 1369, 1624),
            16: (73, 51, 8, 71),
            19: (71, 2, 35, 53),
        }[n]
        assert common(t) % p == value and head(t) % p == tail(t) % p == 0
        assert next(e for e in range(1, p) if pow(t, e, p) == 1) == order
        def rank(rows):
            return nmod_mat([[pow(t, e, p) for e in row] for row in rows], p).rank()
        assert (rank(head_rows), rank(tail_rows), rank(head_rows + tail_rows)) == (h-1, h-1, h)
    print(f"{n:3}  d(head,tail,gcd)=({degree},{3*degree},{common.degree()})"
          f"  coprime mod {prime}" + (f"  {orders}" if verbose else ""), flush=True)
    return {order for order, _ in orders}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--start", type=int, default=2)
    parser.add_argument("--stop", type=int, default=64)
    parser.add_argument("--orders", action="store_true", help="show (order, multiplicity) pairs")
    args = parser.parse_args()
    if not 2 <= args.start <= args.stop:
        parser.error("require 2 <= start <= stop")
    orders = set()
    for n in range(args.start, args.stop+1):
        orders.update(verify(n, args.orders))
    print("Union of cyclotomic orders:", sorted(orders))

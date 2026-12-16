"""Orbit zeros at irregular even weights without factoring Bernoulli numerators."""
from argparse import ArgumentParser
from math import factorial, gcd

from flint import fmpq, fmpz, fmpz_mod_poly_ctx, fmpz_poly
from sympy import bernoulli


class SplitModulus(Exception):
    pass


def monic_gcd(left, right, modulus):
    while right:
        pivot = gcd(int(right.leading_coefficient()), modulus)
        if pivot > 1:
            raise SplitModulus(pivot)
        left, right = right, left % right
    if not left:
        raise ArithmeticError("both polynomials vanish")
    pivot = gcd(int(left.leading_coefficient()), modulus)
    if pivot > 1:
        raise SplitModulus(pivot)
    return left * pow(int(left.leading_coefficient()), -1, modulus)


def orbit_residual(poly, modulus):
    ring = fmpz_mod_poly_ctx(modulus)
    x = ring([0, 1])
    f = ring(poly.coeffs())
    reciprocal = ring(poly.coeffs()[::-1])
    both = monic_gcd(f, reciprocal, modulus)
    if both.degree() > 0:
        both = monic_gcd(both, reciprocal(1-x), modulus)
    sixth = x*x-x+1
    while both.degree() > 0:
        overlap = monic_gcd(both, sixth, modulus)
        if overlap.degree() == 0:
            break
        both //= overlap
    return both.degree()


def remove_factors(value, known):
    while (common := gcd(value, known)) > 1:
        value //= common
    return value


def branches(poly, modulus):
    work = [modulus] if modulus > 1 else []
    leaves, exceptions = 0, []
    while work:
        current = work.pop()
        try:
            degree = orbit_residual(poly, current)
        except SplitModulus as exc:
            divisor = exc.args[0]
            assert 1 < divisor < current
            work.extend(set((divisor, current//divisor)))
        else:
            leaves += 1
            if degree > 0:
                assert fmpz(current).is_prime(), ("factor remaining modulus", current)
                exceptions.append((current, degree))
    return leaves, exceptions


def main(limit, double_limit):
    x = fmpz_poly([0, 1])
    sample = (x+1)*(x-2)*(2*x-1)+7
    assert branches(sample, 77)[1] == [(7, 3)]
    base, cumulant = x*(1-x), x
    leaf_count, residuals = 0, []
    double_rows = 0
    for n in range(2, max(limit, double_limit)+1):
        cumulant = base*cumulant.derivative()
        if n % 2:
            if n < double_limit:
                odd = cumulant//base
            continue
        if 208 <= n <= double_limit:
            even = cumulant//base
            even_rev = fmpz_poly(even.coeffs()[::-1])
            odd_rev = fmpz_poly(odd.coeffs()[::-1])
            shared = gcd(int(odd.discriminant()), int(odd.resultant(odd_rev)))
            shared = gcd(shared, int(even.resultant(even_rev)))
            assert remove_factors(shared, factorial(n+2)) == 1, n
            double_rows += 1
        if n > limit:
            continue
        num = abs(int(bernoulli(n).p))
        assert num == abs(int(fmpq.bernoulli(n).p))
        modulus = remove_factors(num, factorial(n+2))
        leaves, exc = branches(cumulant//base, modulus)
        leaf_count += leaves
        residuals.extend((n, p, degree) for p, degree in exc)
        if n % 100 == 0:
            print(n, "leaves", leaf_count, "residuals", residuals, flush=True)
    print("final",limit,leaf_count,residuals,"double-root certificates:",double_rows,flush=True)
    for n,p,_ in residuals:
        assert pow(2,p-1,p*p)!=1, (n,p)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=600)
    parser.add_argument("--double-limit", type=int, default=236)
    args = parser.parse_args()
    main(args.limit, args.double_limit)

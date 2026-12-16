"""Exact cyclotomic and rational checks for the two limiting tail symbols."""

from fractions import Fraction
from math import gcd

from flint import acb, arb, ctx, fmpz_poly

from verify_common_factors_of_the_two_pollaczek_minors import exponent_blocks, polynomial_determinant


def verify_symbols():
    x = fmpz_poly([0, 1])
    phi = fmpz_poly.cyclotomic(10)
    r = (x + x**9 - 1) % phi
    lo = Fraction(61803398874, 10**11)
    hi = Fraction(61803398876, 10**11)
    assert lo*lo + lo < 1 < hi*hi + hi
    bound = Fraction(5, 8)
    assert hi < bound and bound**15 / (1 - bound) < Fraction(1, 400)
    cases = [
        (1, 5, 3, ((4181, -6765), (171667, -277763))),
        (-2, 7, 8, ((6943, -11234), (206157, -333569))),
    ]
    for a, i, j, norms in cases:
        point = r*x**(a % 10) % phi
        coefficients = [fmpz_poly([]), fmpz_poly([])]
        for n in range(1, 16):
            remaining = n
            exponents = []
            for p in (2, 3, 5):
                exponent = 0
                while remaining % p == 0:
                    remaining //= p
                    exponent += 1
                exponents.append(exponent)
            if remaining != 1:
                continue
            u, v, w = exponents
            coefficients[w] += (point**(n-1)*x**((i*u+j*v) % 10)) % phi
        for coeff, (A, B) in zip(coefficients, norms):
            assert coeff*coeff(x**9) % phi == A + B*r
        A, B = norms[0]
        assert max(A+B*lo, A+B*hi) < Fraction(1, 100)
        A, B = norms[1]
        assert min(A+B*lo, A+B*hi) > Fraction(1, 64)
        print(f"angle exponent {a}, verified norm pairs {norms}")

    # At the second angle the character can be supported on just 2 and 3.
    point = r*x**8 % phi
    at_two = x**6 % phi
    for multiples, A, B, sign, target in (
        ((1, 2, 4, 8), 201, -325, -1, Fraction(3, 8)),
        ((3, 6, 12), 11254, -18209, 1, Fraction(9, 20)),
    ):
        coefficient = sum(point**(m-1)*at_two**i for i, m in enumerate(multiples)) % phi
        assert coefficient*coefficient(x**9) % phi == A+B*r
        assert min(sign*(A+B*q-target**2) for q in (lo, hi)) > 0
    assert Fraction(3, 8)+bound**8+Fraction(1,400) < Fraction(9,20)
    print('angle exponent -2: limiting zero supported on powers of 2 and 3 certified')


def verify_row_exponents():
    for n in range(4, 41):
        units = [b for b in range(1, n) if gcd(b, n) == 1]
        for b in units:
            for m in (b, b+n):
                for s in units:
                    j = b*s % n
                    alpha = 1 + (j*pow(n, -1, m) - 1) % m
                    assert n*(m-alpha) + j == m*s
                    assert (n-b)*s % n == b*(n-s) % n
                    if m == b:
                        assert (b*s-j)//n == (-j*pow(n,-1,b)) % b


def verify_damped_operators():
    ctx.prec = 128
    r = (arb(5).sqrt()-1)/2
    horizon = 64
    for a, maximum in ((1, 57), (-2, 6)):
        R = r*acb(0, a*arb.pi()/5).exp()
        symbol = [acb(0)] + [R**k for k in range(horizon)]
        inverse = [acb(0)]*(maximum+1)
        inverse[1] = acb(1)
        for d in range(1, maximum+1):
            for k in range(2, maximum//d+1):
                inverse[d*k] -= inverse[d]*symbol[k]
        assert sum(map(abs, inverse)) < 7
        coefficients = [acb(0)]*(maximum*horizon+1)
        for cutoff in range(1, maximum+1):
            for k in range(1, horizon+1):
                coefficients[cutoff*k] += inverse[cutoff]*symbol[k]
            damping = r.root(cutoff+1)
            error = arb(0)
            for m in range(cutoff*horizon, 1, -1):
                error = (error + abs(coefficients[m]))*damping
            assert error < arb(993)/1000
        if a == 1:
            assert all(abs(1-R**(k+1)) > arb(9)/10 * abs(1-R**k) for k in range(1, 6))
            assert (1-r**7)/(1+r**6) > arb(9)/10 and (arb(9)/10)**3 > r
        print(f"angle exponent {a}: all {maximum} damped inverse truncations certified")
    assert 7*Fraction(5,8)**20 / (1-Fraction(5,8)) < Fraction(1,500)
    x = fmpz_poly([0,1])
    minimal = fmpz_poly.cyclotomic(10)(1-x)
    reverse = fmpz_poly(list(reversed(minimal.coeffs())))
    for n in range(2, 21):
        tail = polynomial_determinant(exponent_blocks(n)[1])
        assert tail.gcd(minimal*reverse).degree() == 0


def verify_multiple_of_385():
    """Uniform dyadic windows and one undamped window on the 2,3-smooth semigroup."""
    ctx.prec = 768
    r = (arb(5).sqrt()-1)/2
    R = r*acb(0, arb.pi()/5).exp()
    final_cutoff = 300
    maximum = 1 << final_cutoff
    smooth = []
    power_three = 1
    while power_three <= maximum:
        value = power_three
        while value <= maximum:
            smooth.append(value)
            value *= 2
        power_three *= 3
    smooth.sort()
    short = {k: R**(k-1) for k in smooth if 1 < k <= 48}
    missing = sum(r**(k-1) for k in range(2,49) if gcd(k,385) == 1 and k not in short)
    missing += r**48/(1-r)
    assert missing < arb(3766)/10**6

    residual = {}
    cursor = 0
    mass = arb(0)
    worst = arb(0)
    for exponent in range(final_cutoff+1):
        cutoff = 1 << exponent
        while cursor < len(smooth) and smooth[cursor] <= cutoff:
            d = smooth[cursor]
            cursor += 1
            # The coefficient at d is determined by already visited proper divisors.
            coefficient = acb(1) if d == 1 else -residual.pop(d, acb(0))
            mass += abs(coefficient)
            for k, symbol in short.items():
                index = d*k
                residual[index] = residual.get(index, acb(0)) + coefficient*symbol
        if exponent >= 5:
            boundary = sum(map(abs, residual.values()))
            discount = arb(1) if exponent == final_cutoff else r.sqrt()
            error = discount*boundary + missing*mass
            assert error < arb(97)/100, (exponent, error)
            worst = worst.max(error)
    assert cursor == len(smooth)
    assert arb(457)/1000 < boundary < arb(459)/1000 and 136 < mass < 137
    assert worst < arb(97)/100
    print('385 divides n: certified 295 damped windows and one undamped window, all errors strictly below 0.970')


def verify_missing_prime_symbols():
    ctx.prec = 128
    r = (arb(5).sqrt()-1)/2
    R = r*acb(0, arb.pi()/5).exp()
    at_two = acb(-1599, -80)/1601
    at_three = acb(-312, 1334)/1370
    assert 1599**2+80**2 == 1601**2 and 312**2+1334**2 == 1370**2
    for missing_prime in (5, 7, 11):
        coeff = [acb(0)]*3
        for m in range(1,49):
            remaining = m
            exponents = []
            for prime in (2, 3, missing_prime):
                exponent = 0
                while remaining % prime == 0:
                    exponent += 1
                    remaining //= prime
                exponents.append(exponent)
            if remaining == 1:
                i,j,k = exponents
                coeff[k] += R**(m-1)*at_two**i*at_three**j
        assert abs(coeff[0])+abs(coeff[2])+r**48/(1-r) < arb(45)/10000
        assert abs(coeff[1]) > arb(8)/1000
    print('385 does not divide n and gcd(n,6)=1: all three missing-prime limiting zeros certified')


if __name__ == "__main__":
    verify_symbols()
    verify_row_exponents()
    verify_damped_operators()
    verify_multiple_of_385()
    verify_missing_prime_symbols()

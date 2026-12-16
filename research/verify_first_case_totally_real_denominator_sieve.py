"""Certify the 3- and 5-divisible denominator tests on the totally real branch."""

from fractions import Fraction as F
from math import isqrt

from flint import acb, arb, ctx, fmpz_poly

from verify_first_case_real_invariant_tail_intervals import certificate


def test_j_one():
    lo, hi = F(4244522, 10**7), F(4244523, 10**7)
    a, b = F(1, 4) + lo**2, F(1, 4) + hi**2
    assert (1-a)**3 > a*a and (1-b)**3 < b*b and b < F(657, 1000)**2
    w = F(54, 100)
    assert F(657, 1000)**3 < w*w and w + (1+w)*w**3/(1-w**3) < 1
    ctx.prec = 128
    z = acb(arb(1)/2, (arb(4244522) + arb("0.5 +/- 0.5")) / 10**7)
    r = abs(z)
    for limit, target in ((2, 852), (4, 957)):
        coefs = {1: acb(1), 2: -z}
        if limit == 4:
            coefs[4] = z**2-z**3
        sums = {}
        for d, coeff in coefs.items():
            for k in range(1, 29):
                if k % 3:
                    sums[d*k] = sums.get(d*k, acb(0)) + coeff*z**(k-1)
        residual = sum(abs(v) for m, v in sums.items() if m > limit)
        bound = ((r.sqrt() if limit == 2 else 1)*residual
                 + sum(abs(c) for c in coefs.values())*r**28/(1-r))
        assert bound < arb(target)/1000
        print("j=1, D", limit, "bound", bound.str(9))


def test_five():
    lo, hi = F(2879, 10000), F(1667, 5000)
    v, w = F(1, 4)+lo*lo, F(1, 4)+hi*hi
    assert (1-v)**3 > F(1339, 500)*v*v and (1-w)**3 < 2*w*w
    assert w < F(601, 1000)**2
    bounds = []
    for i in range(64):
        a, b = lo+i*(hi-lo)/64, lo+(i+1)*(hi-lo)/64
        proof = certificate(a, b, True, 5, F(601, 1000), F(78, 100))
        assert proof is not None
        bounds.append(proof)
    assert max(d for d, _ in bounds) <= 1024
    assert max(x for _, x in bounds) < F(99925, 100000)
    f = lambda x: x**3-x*x-2*x+1
    assert f(F(-1248, 1000))*f(F(-1246, 1000)) < 0
    a, b = F(2885, 10000), F(2888, 10000)
    assert (1-a)**3 > F(1248, 1000)*a and (1-b)**3 < F(1246, 1000)*b
    assert b < F(538, 1000)**2 and a-a*a/4 > F(1, 4)
    d, value = certificate(a, b, False, 5, F(538, 1000))
    assert d == 2 and value < F(950, 1000)
    print("5-divisible denominators: 64 intervals and order 14 checked")


def test_low_degrees():
    left, right = F(-651, 500), F(1339, 500)
    quadratics = []
    for u in range(-2, 6):
        for v in range(-7, 8):
            disc = u*u-4*v
            if disc <= 0 or isqrt(disc)**2 == disc:
                continue
            if (left < F(u, 2) < right and
                    min(left*left-u*left+v, right*right-u*right+v) > 0):
                quadratics.append((u, v))
    assert quadratics == [(1, -1), (2, -1), (3, 1)]
    # Identify the exact real cyclotomic traces through order 15.
    # Sturm via fmpq_poly, evaluated by integer sign arithmetic at endpoints.
    from flint import fmpq_poly, fmpq
    def at(x):
        return fmpq(x.numerator, x.denominator)
    result = []
    for m in range(1, 16):
        if m <= 2:
            f = fmpq_poly([-2 if m == 1 else 2, 1])
        else:
            from verify_first_case_pollaczek_large_prime_denominators import reciprocal_trace
            f = fmpq_poly(reciprocal_trace(fmpz_poly.cyclotomic(m)))
        chain = [f, f.derivative()]
        while chain[-1].degree() > 0:
            chain.append(-(chain[-2] % chain[-1]))
        def signs(x):
            values = [g(at(x)) for g in chain]
            vals = [v > 0 for v in values if v]
            return sum(v != w for v, w in zip(vals, vals[1:]))
        if f(at(left)) and f(at(F(2))) and signs(left)-signs(F(2)) == f.degree():
            result.append(m)
    assert result == [3, 4, 6, 10, 14]
    print("quadratic trace/norm pairs", quadratics, "real cyclotomic orders", result)


if __name__ == "__main__":
    test_j_one()
    test_five()
    test_low_degrees()

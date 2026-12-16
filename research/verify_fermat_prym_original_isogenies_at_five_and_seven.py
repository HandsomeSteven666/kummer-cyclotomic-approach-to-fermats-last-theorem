"""Local residue, genus, and cyclic splitting-field certificates for p=5 and p=7."""

from fractions import Fraction
from math import comb
from flint import fmpz_poly, nmod_poly
from sympy import Poly, cyclotomic_poly, primerange, resultant, symbols


def cusp_valuation_check():
    e_values = {d for n in (1, 2, 3, 6) for d in range(1, n+1) if n % d == 0}
    assert e_values == {1, 2, 3, 6}
    small = {(e, d) for e in e_values for d in range(1, e+1) if Fraction(d, e) < Fraction(1, 3)}
    assert small == {(6, 1)}
    # In that exceptional possibility the required valuation of (1+s)^5-1 is 7.
    assert all(min(5*j, 6+j) != 7 and 5*j != 6+j for j in range(1, 8))
    assert 5*Fraction(1, 3)-1-Fraction(1, 4) > Fraction(1, 4)


def local_trace_check():
    t = nmod_poly([0, 1], 5)
    finite_log = nmod_poly([0]+[pow(j, -1, 5) for j in range(1, 5)], 5)
    quadratic = t*t-t+1
    assert finite_log == 4*t*(t-1)*quadratic
    assert all(quadratic(a) for a in range(5))
    alt = ((t+1)*(2*t-1)*(t-2)*(t*(1-t)).pow_mod(23, quadratic)) % quadratic
    assert (alt+alt.pow_mod(5, quadratic)) % quadratic == 0
    assert t.pow_mod(5, quadratic) == 1-t
    assert [(t, (t+1)*(2*t-1)*(t-2)*pow(t*(1-t), -1, 7) % 7)
            for t in range(2, 7) if not (t*t-t+1) % 7] == [(3, 6), (5, 1)]


def splitting_field():
    t, y = symbols("t y")
    exponents = [h for h in range(1, 49) if pow(h, 6, 49) == 1]
    assert exponents == [1, 18, 19, 30, 31, 48]
    assert len({pow(8, i, 49) for i in range(7)}) == 7 and pow(8, 7, 49) == 1
    polynomial = y**7-21*y**5-21*y**4+91*y**3+112*y**2-84*y-97
    res = resultant(cyclotomic_poly(49, t), y-sum(t**j for j in exponents), t)
    assert Poly(res, y) == Poly(polynomial, y)**6 and Poly(polynomial, y).is_irreducible


def translated_line_check():
    expected = {59: (12, 54), 79: (6, 72), 83: (6, 78), 179: (6, 174),
                193: (6, 186), 227: (6, 222), 337: (6, 330), 419: (6, 414),
                421: (6, 414), 443: (6, 438), 457: (6, 450)}
    rows = {}
    for p in primerange(5, 500):
        roots = [t for t in range(2, p) if (t*t-t+1) % p and
                 (pow(t, p, p*p)+pow(1-t, p, p*p)-1) % (p*p) == 0]
        if not roots:
            continue
        polynomial = fmpz_poly([0]+[(-1)**j*(comb(p, j)//p) for j in range(1, p)])
        x = fmpz_poly([0, 1])
        denominator = x*(x-1)*(x*x-x+1)**(2 if p % 3 == 1 else 1)
        remaining, remainder = divmod(polynomial, denominator)
        assert remainder == 0 and remaining.factor()[1] == [(remaining, 1)]
        assert remaining.degree() > 2*len(roots)
        rows[p] = len(roots), remaining.degree()
    assert rows == expected


if __name__ == "__main__":
    assert [((p-1)*(p-2)//6, (p-1)*(p-5)//12, (p*p-1)//12) for p in (5, 7)] == [
        (2, 0, 2), (5, 1, 4)]
    cusp_valuation_check()
    local_trace_check()
    splitting_field()
    translated_line_check()
    print("p=5: residue trace 0, tame cusp range verified")
    print("p=7: alternating values 6, 1; exact cyclic degree-seven field verified")
    print("all 93 primes below 500: translated symmetric-line traces vanish")

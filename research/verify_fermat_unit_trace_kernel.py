"""Exact polynomial checks accompanying the arithmetic moving argument."""

from flint import fmpz_poly, nmod_poly
from sympy import expand, primerange, symbols


def power_sum(n, trace, norm):
    previous, current = 2, trace
    for _ in range(2, n+1):
        previous, current = current, trace*current-norm*previous
    return current


def check_unit_fibre(p, parameter, prime):
    # On c=1 the equation for b is b^2-a(t-a)b+a=0.
    a = fmpz_poly([0, 1])
    eliminated = (1+a**p)**2+(1+a**p)*power_sum(p, a*(parameter-a), a)+a**p
    assert eliminated.degree() == 3*p
    assert eliminated.leading_coefficient() == -1 and eliminated[0] == 1
    mod = nmod_poly([int(c) for c in eliminated], prime)
    factors = mod.factor()[1]
    assert len(factors) == 1 and factors[0][0].degree() == 3*p and factors[0][1] == 1


def check_conics(p):
    x = fmpz_poly([0, 1])
    h = power_sum(p, fmpz_poly([1]), x)
    assert h.degree() == (p-1)//2 and h.gcd(h.derivative()).degree() == 0
    for x0 in (-5, -2, 1, 3):
        # x0^p H((x/x0)(1-x/x0)) is the power sum of x and x0-x.
        polynomial = fmpz_poly([])
        for j, coefficient in enumerate(h):
            polynomial += coefficient*x0**(p-2*j)*(x*(x0-x))**j
        assert (x-x0)**p-x**p == -polynomial


def check_boundary_and_evaluation():
    a, b, c = symbols("a b c")
    numerator = a*a*b+b*b*c+c*c*a
    assert numerator.subs(a, 0) == b*b*c
    assert numerator.subs(b, 0) == c*c*a
    assert numerator.subs(c, 0) == a*a*b
    # Determinant with rows (a,b,c),(b,c,a),(c,a,b).
    det = a*(c*b-a*a)-b*(b*b-a*c)+c*(b*a-c*c)
    assert expand(det+(a+b+c)*(a*a+b*b+c*c-a*b-b*c-c*a)) == 0
    assert expand(a*(a+b)-c*(b+c)-(a-c)*(a+b+c)) == 0


if __name__ == "__main__":
    check_boundary_and_evaluation()
    examples = [(5, 0, 7), (7, 0, 11), (11, 0, 79), (13, 1, 67)]
    for p, t, q in examples:
        check_unit_fibre(p, t, q)
        print(f"p={p}: z={t}, irreducible degree-{3*p} unit point certified modulo {q}")
    primes = list(primerange(5, 102))
    for p in primes:
        check_conics(p)
    print(f"Conic elimination and squarefreeness checked at {len(primes)} primes.")

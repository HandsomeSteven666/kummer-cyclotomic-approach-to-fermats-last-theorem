"""Check the order-nine form symbolically and on split and inert local inputs."""

from fractions import Fraction
from itertools import product
from math import comb, factorial, prod

import sympy as sp

from verify_anticyclotomic_endpoint import multiply


def check_series():
    m = sp.symbols("m")
    a = -(m-1)/2

    def weight_part(d, y):
        return sum(sp.prod(m-r for r in range(d-j)) * y**j /
                   (factorial(d-2*j)*factorial(j)) for j in range(d//2+1))

    y = sp.symbols("y")
    w5 = weight_part(5,y)
    b = sp.factor(-w5.subs(y,a)/m)
    c = sp.factor(-(weight_part(8,a)+sp.diff(w5,y).subs(y,a)*b)/m)
    lead = sp.factor(c-3*b**2/a)
    assert sp.simplify(c-b*(30*m**3-51*m**2-54*m+35)/112) == 0
    assert sp.simplify(b/a**3-(m-2)*(m+1)*(2*m-1)/(5*(m-1)**2)) == 0
    assert lead.subs(m,0) == Fraction(1,1600)
    print("leading coefficient",lead)


def valuation(a, ell):
    if a == 0:
        return float("inf")
    v = 0
    while a % ell == 0:
        a //= ell
        v += 1
    return v


def root_series(m, ell, depth, precision, unit):
    """Return the principal (1+unit*ell^depth)^(1/m) in the Eisenstein ring."""
    modulus = ell**precision
    rate = depth-int(valuation(m,ell))
    assert rate >= 1
    total = (1,0)
    monomial = (1,0)
    coeff = Fraction(1)
    for j in range(1,3*precision+1):
        coeff *= Fraction((1-(j-1)*m)*ell**depth,m*j)
        monomial = multiply(monomial,unit,modulus)
        assert coeff.denominator % ell
        scalar = coeff.numerator*pow(coeff.denominator,-1,modulus) % modulus
        total = tuple((a+scalar*b) % modulus for a,b in zip(total,monomial))
    # v_ell(binomial(1/m,j)*ell^(j*depth)) >= j*rate-v_ell(j!).
    # When ell does not divide m, integrality of binomial(1/m,j) is stronger.
    assert (m % ell or rate-1/(ell-1) > 0.4)
    return total


def evaluate_cubic(abc,m,modulus):
    a,b,c = abc
    rho = (0,1)
    rhobar = (-1,-1)

    def linear_sum(*terms):
        return tuple(sum(x) % modulus for x in zip(*terms))

    def prod(*terms):
        result = (1,0)
        for term in terms:
            result = multiply(result,term,modulus)
        return result

    w = linear_sum(a,b,c)
    u = linear_sum(a,prod(rho,b),prod(rhobar,c))
    t = linear_sum(a,prod(rhobar,b),prod(rho,c))
    return linear_sum(prod((10*(m-1)**2,0),u,t,w),prod((5*(m-1)**3,0),u,u,u),
                      prod((-2*(m-2)*(m+1)*(2*m-1),0),t,t,t))


def check_local():
    wild_count = tame_count = 0
    for p,e,shift in product((11,13,17,19),(1,2),(0,1)):
        m = p**e
        depth = 3*e+1+shift
        r = depth-e
        precision = 9*r+2
        for unit in ((1,0),(1,2)):
            modulus = p**precision
            b = root_series(m,p,depth,precision,tuple(-x for x in unit))
            c = root_series(m,p,depth,precision,multiply((0,1),unit,modulus))
            result = evaluate_cubic(((1,0),b,c),m,modulus)
            # Both completions have exact depth: the coefficient of p^(9r)
            # has nonzero quadratic norm, including at split p.
            assert all(a % p**(9*r) == 0 for a in result)
            x,y = (a//p**(9*r) for a in result)
            assert (x*x-x*y+y*y) % p
            wild_count += 1
    for m,ell,d in product((11,13,121),(2,3,5,7,17,19),(1,2)):
        precision = 9*d+2
        b = root_series(m,ell,d,precision,(-1,0))
        c = root_series(m,ell,d,precision,(0,1))
        result = evaluate_cubic(((1,0),b,c),m,ell**precision)
        assert all(x % ell**(9*d) == 0 for x in result)
        tame_count += 1
    print("exact wild local tests", wild_count, "tame divisibility tests",tame_count)


def check_common_prime_multiplicity():
    count = 0
    for p, ell in product((11, 13, 19, 43, 127), (7, 31, 37)):
        precision = 10
        modulus = ell**precision
        generator = int(sp.primitive_root(modulus))
        rho = pow(generator, (ell-1)*ell**(precision-1)//3, modulus)
        for multiplicity in (1, 2, 3):
            b = rho*(1+ell**multiplicity) % modulus
            a = rho*rho % ell
            for j in range(1, precision):
                mod = ell**(j+1)
                error = (pow(a, p, mod) + pow(b, p, mod) + 1) % mod
                derivative = p*pow(a, p-1, ell) % ell
                a -= error*pow(derivative, -1, ell)
                a %= mod
            assert (pow(a,p,modulus) + pow(b,p,modulus) + 1) % modulus == 0
            expected = multiplicity if p % 3 == 2 else 2*multiplicity + valuation(p-1,ell)
            assert valuation((1+a+b) % modulus,ell) == expected < precision
            count += 1
    print("zero-phase valuations of the coordinate sum", count)


def check_direction_bound():
    count = 0
    for p, e in ((5,1),(5,2),(7,1),(7,2),(11,2),(257,1)):
        n = p**e
        h = 0
        while 3*h*(h+1)+1 <= n:
            h += 1
        ball = [(u,v) for u in range(-h,h+1) for v in range(-h,h+1)
                if max(abs(v),abs(u+v)) <= h]
        assert len(ball) == 3*h*(h+1)+1
        for i,j in [(1,z) for z in range(n)] + [(z,1) for z in range(0,n,p)]:
            seen = {}
            for u,v in ball:
                value = (i*u+j*v) % n
                if value in seen:
                    a,b = seen[value]
                    relation = (u-a,v-b)
                    assert relation != (0,0)
                    assert max(abs(relation[0]),abs(relation[1]),abs(sum(relation))) <= 2*h
                    break
                seen[value] = (u,v)
            else:
                raise AssertionError("a direction had no short relation")
            count += 1
    print("primitive projective directions checked", count)


def check_evaluation_rows():
    d, t = 4, 10
    points = [(i,j) for i in range(d+1) for j in range(d+1-i)]
    checked = 0
    for p in (61, 67, 73, 97):
        for rho in sp.sqrt_mod(-3,p,all_roots=True):
            rho = (rho-1)*pow(2,-1,p) % p
            twist = pow(rho,-p,p)
            slopes = [(j-twist*i) % p for i,j in points]
            assert len(set(slopes)) == len(points)
            for (i,j), slope in zip(points,slopes):
                for k in range(t):
                    entry = sum(comb(k,h)*(-twist)**h
                                *prod(i-p*s for s in range(h))
                                *prod(j-p*s for s in range(k-h)) for h in range(k+1))
                    assert (entry-slope**k) % p == 0
            def interpolation_weights(z):
                return [prod((z-y)*pow(x-y,-1,p) for y in slopes[:t] if y != x) % p
                        for x in slopes[:t]]
            weights = [interpolation_weights(z) for z in slopes[t:]]
            for a in range(p):
                b = (-1-a) % p
                x,y = a*pow(rho,-2,p) % p,b*pow(rho,-1,p) % p
                values = [pow(x,i,p)*pow(y,j,p) % p for i,j in points]
                on_rows = all(sum(u*v for u,v in zip(row,values)) % p == want
                              for row,want in zip(weights,values[t:]))
                assert on_rows == (x == y == 1)
                checked += 1
    print("evaluations tested against the wild moment matrix", checked)


def check_cyclotomic_product():
    for p in (5, 7, 11, 13, 17, 19, 23):
        # Multiply the linear factors in Z[rho][X]/(X^p-1).
        coeff = [(1,0)] + [(0,0)]*(p-1)
        for i,j in product(range(p),repeat=2):
            if i == j == 0:
                continue
            next_coeff = []
            for k,(a,b) in enumerate(coeff):
                u,v = coeff[(k-i) % p]
                x,y = coeff[(k-j) % p]
                next_coeff.append((a-v+y-x, b+u-v-x))
            coeff = next_coeff
        # Reduction by 1+X+...+X^(p-1) leaves a rational integer.
        assert all(term == coeff[-1] for term in coeff[1:])
        assert coeff[0][1] == coeff[-1][1]
        c = coeff[0][0]-coeff[-1][0]
        assert c and sp.integer_nthroot(abs(c),3)[1]
        assert valuation(c,p) == p + (1 if p % 3 == 2 else 2)
    print("integer cubes and exact wild valuations of C_p", 7)


if __name__ == "__main__":
    check_series()
    check_local()
    check_common_prime_multiplicity()
    check_direction_bound()
    check_evaluation_rows()
    check_cyclotomic_product()

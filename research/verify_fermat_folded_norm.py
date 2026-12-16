"""Check both full norms in the base cyclotomic ring and the integer trace coefficients."""

from fractions import Fraction
from math import comb, factorial

from flint import fmpz_mod_poly_ctx
from sympy import bernoulli
from sympy.functions.combinatorial.numbers import stirling
from verify_fermat_phase_orbits import check_coordinate_intersection


def mod_fraction(value, modulus):
    return value.numerator * pow(value.denominator, -1, modulus) % modulus


def check_coefficients(p):
    m = (p-1)//2
    ring = fmpz_mod_poly_ctx(p*p)
    a = [0] + [comb(p-j,j)//(p-j) for j in range(1,m+1)]
    assert all(a[j]*(p-j)==comb(p-j,j) for j in range(1,m+1))
    A = ring(a)
    for n in range(1,m+1):
        l = 2*n+1
        exact = sum((-1)**(n-r)*comb(l,n-r)*Fraction(2*r+1,r+1)*comb((r+1)*p,p)
                    for r in range(n+1)) / p**l
        assert exact.denominator == 1
        assert int((A**l)[n*p]) == exact.numerator % (p*p)
        if n == m:
            assert exact == 1
        else:
            expected = -factorial(2*n)*Fraction(bernoulli(p-l))
            assert exact.numerator % p == mod_fraction(expected,p)
    print("all trace coefficients", p, m)


def wolstenholme(p):
    modulus = p**5
    num = denom = 1
    for j in range(1,p):
        num = (num*(j+p)) % modulus
        denom = (denom*j) % modulus
    reduced = (num*pow(denom,-1,modulus)-1) % modulus
    assert reduced % p**3 == 0
    return reduced//p**3


def ring_data(p, digits):
    modulus = p**digits
    ring = fmpz_mod_poly_ctx(modulus)
    xi = ring.gen()
    phi = ring([1]*p)
    roots = [pow(xi,i,phi) for i in range(p)]
    weights = [0]+[pow(i,p**(digits-1),modulus) for i in range(1,p)]

    def reading(unit):
        delta = (unit-1) % phi
        assert all(int(a)%p==0 for a in delta.coeffs())
        acc = 0
        power = delta
        for n in range(1,2*digits+1):
            if not power:
                break
            free = n
            while free%p==0:
                free //= p
            divisor = n//free
            numerator = sum(int(a)*w for a,w in zip(power.coeffs(),weights))
            assert numerator%divisor==0
            acc += (-1)**(n+1)*(numerator//divisor)*pow(free,-1,modulus)
            power = power*delta % phi
        assert not power and acc%p==0
        return (acc//p) % (modulus//p)

    return ring, phi, roots, reading


def check_second(p,h,unit):
    depth = 2*p*h-1
    ring, phi, roots, reading = ring_data(p,depth+8)
    s = p**h*unit
    eta = roots[-1]-1
    denom = 1+s**p
    product = ring.one()
    p_over_lambda = -sum(j*roots[j] for j in range(1,p))
    for i in range(p):
        z = roots[i]*eta % phi
        term = ring.one()
        for j in range(1,p-1):
            term += (comb(p,j+1)//p)*s**j*pow(z,j,phi)
        term += (s**(p-1)//p)*pow(z,p-1,phi)
        term -= (s**(p-1)//(p*p))*roots[(1-i)%p]*p_over_lambda
        product = product*term % phi
    norm_unit = product*pow(denom,-((p-1)//2),p**(depth+8)) % phi
    value = reading(norm_unit)
    predicted = (s**(2*p)//p)*pow(12*denom,-1,p**(depth+1))
    assert (value-predicted) % p**(depth+1)==0 and value % p**(depth+1)!=0
    print("second case", p, h, unit, "valuation",depth)


def check_first(p,t):
    digits = 13
    ring,phi,roots,reading = ring_data(p,digits)
    eta = roots[-1]-1
    y = pow(eta,p,phi)
    inverse = -sum(pow(y,j,phi) for j in range(digits+1)) % phi
    assert (inverse*(y-1)) % phi == 1
    product = ring.one()
    for w in roots:
        numerator = pow(t*w+eta,p,phi)-t**p-1
        product = product*numerator*inverse % phi
    value = reading(product)
    X = t**p*(1+t**p)
    W = wolstenholme(p)
    assert X%p and W%p and (value+p**4*W*X)%p**5==0
    print("first case",p,t,"weight one digit",value//p**4%p)


def check_row_moments(p,t):
    ring,phi,roots,reading = ring_data(p,7)
    def row_digits(scale):
        values = []
        for i in range(p):
            step = scale*(roots[i-1]-roots[i])
            value = reading(ring.one()+t**p-pow(t+step,p,phi))
            assert value%p==0
            values.append((value//p)%p)
        return values

    base = row_digits(1)
    for l in range(1,p-1):
        moment = -sum(pow(i,l-1,p)*v for i,v in enumerate(base))
        predicted = sum(Fraction((-1)**(j-1)*factorial(j)*int(stirling(l,j,kind=2)),
                                 l*j**l*t**(j-1)) for j in range(1,l+1))
        assert moment%p == mod_fraction(predicted,p)
    missing = next(x for x in range(p) if x not in base)
    kappa = -missing%p
    S = 1+p*(kappa*pow(p-1,-1,p)%p)
    shifted = row_digits(pow(S,p-1,p*p))
    assert shifted == [(v+kappa)%p for v in base] and all(shifted)
    print("all row moments and shifted rows",p,t,kappa)


def check_distinct_roots(p,a,b):
    ring = fmpz_mod_poly_ctx(1000000007)
    phi = ring([1]*p)
    xi = ring.gen()
    roots = [pow(xi,i,phi) for i in range(p)]
    points = set()
    for k in range(1,p):
        # p/(xi^(-k)-1), in the cyclotomic ring.
        inverse_times_p = sum(j*roots[(-j*k)%p] for j in range(1,p))
        assert ((roots[-k]-1)*inverse_times_p) % phi == p
        for i in range(p):
            for j in range(p):
                element = (a*roots[(-k*j)%p]+b*roots[(-k*i)%p])*inverse_times_p % phi
                points.add(tuple(int(c) for c in element.coeffs()))
    assert len(points)==(p-1)*p*p
    print("distinct conjugate parameter roots",p,len(points))


def check_first_case_coordinate_screen(p):
    candidates, _ = check_coordinate_intersection(p)
    for ell,degree in candidates:
        assert degree == 1
        base = 2
        while pow(base,(ell-1)//p,ell)==1:
            base += 1
        xi = pow(base,(ell-1)//p,ell)
        logs = {pow(xi,j,ell):j for j in range(p)}
        ordinary = [logs[pow((1-pow(xi,j,ell))%ell,(ell-1)//p,ell)] for j in range(1,p)]
        weight_two = -sum(pow(j,-2,p)*v for j,v in enumerate(ordinary,1))%p
        assert weight_two
        print("coordinate obstruction",p,ell,xi,weight_two)


if __name__ == "__main__":
    for prime in (5,7,11,17,37,59,67,101):
        check_coefficients(prime)
    for sample in ((5,3,1),(7,3,-2),(11,4,1),(17,3,2),(37,3,1)):
        check_second(*sample)
    for prime in (5,7,11,17,37):
        for t in (1,2):
            check_first(prime,t)
            check_row_moments(prime,t)
    for prime in (5,7,11,17):
        check_distinct_roots(prime,31,-19)
    for prime, digit in ((16843,3323),(2124679,1624374)):
        assert wolstenholme(prime) == prime*digit
        print("Wolstenholme quotient divided by p",prime,digit)
    for prime in (29,37,59,67,101,103,131,149,157,233,257,263):
        check_first_case_coordinate_screen(prime)

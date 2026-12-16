"""Check ramification, local intersection orders, and full-zero direction bounds."""

from fractions import Fraction
from math import comb

from flint import fmpz_poly
from sympy import primerange


def order(a, q):
    assert a != 0
    v = 0
    while a % q == 0:
        v += 1
        a //= q
    return v


def hensel(f, derivative, root, q, precision):
    assert f(root) % q == 0
    inverse = pow(derivative(root), -1, q)
    power = q
    for _ in range(1, precision):
        root += power*((-f(root)//power*inverse) % q)
        power *= q
    assert f(root) % power == 0
    return root


def root_of_unit(a, p, q, precision):
    r = pow(a, pow(p, -1, q-1), q)
    return hensel(lambda x: x**p-a, lambda x: p*x**(p-1), r, q, precision)


def check_geometry():
    x = fmpz_poly([0,1])
    for p in primerange(5,110):
        f = (1+x)**p-x**p-1
        square_factor = x*x+x+1 if p%6==1 else fmpz_poly([1])
        assert f.gcd(f.derivative()) == p*square_factor
        base_genus = (p-1)*(p-2)//2
        genus = 1+p*p*(base_genus-1)
        delta_sum = 3*p*p*(p-1)//2
        assert genus+delta_sum == (p*p-1)*(p*p-2)//2
        for degree in (p*p,2*p*p,10*p*p):
            dim = comb(degree+2,2)-comb(degree-p*p+2,2)
            assert dim == p*p*degree+1-(p*p-1)*(p*p-2)//2


def check_local_orders():
    q = 19
    count = 0
    for p in (5,7,11,13):
        for j in (1,2,3):
            precision = p*j+5
            modulus = q**precision
            c = q**j
            a = 1
            b = root_of_unit(-1-c**p,p,q,precision)
            assert (1+b**p+c**p)%modulus == 0
            assert order(1+b+c,q) == j and order(1+b,q) == p*j
            for twist in (1,p):
                m = root_of_unit(a+c,p,q,precision)
                v = root_of_unit(b+c,p,q,precision)
                unit = twist*((a+b)//q**(p*j))
                n = q**j*root_of_unit(unit,p,q,precision-p*j)
                assert (n**p-twist*(a+b))%modulus == 0
                assert (m*v)%q and order(n,q) == j
                count += 1
            precision = 2*j+4
            modulus = q**precision
            omega = hensel(lambda x:x*x+x+1, lambda x:2*x+1,7,q,precision)
            a,b = omega+q**j,1
            c = root_of_unit(-a**p-b**p,p,q,precision)
            assert (a**p+b**p+c**p)%modulus == 0
            assert order(a+b+c,q) == j*(2 if p%6==1 else 1)
            for twist in (1,p):
                m = root_of_unit(a+c,p,q,precision)
                v = root_of_unit(b+c,p,q,precision)
                n = root_of_unit(twist*(a+b),p,q,precision)
                assert (m*v*n*a*b*c)%q
                count += 1
    print('lifted triples with three local roots',count)


def check_directions():
    from verify_hasse_reflection_centres import costs

    for p,r,target in ((12613,3,12328),(78233,4,77440)):
        cost = costs(p,r)
        lower = Fraction(p-1,p*p)-Fraction(2,p**3)
        bound = Fraction(cost,p)/lower
        directions = p+1-(bound.numerator-1)//bound.denominator
        assert directions == target
        print('full-zero directions',p,cost,bound,directions)


if __name__ == '__main__':
    check_geometry()
    check_local_orders()
    check_directions()

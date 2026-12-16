"""Exact checks of the geometric bounds and the row cancellations."""

from fractions import Fraction
from math import gcd

from flint import fmpz_poly

from verify_common_factors_of_the_two_pollaczek_minors import exponent_blocks, polynomial_determinant


def shape(r):
    return 2*r*r/(1-r)-r**3


def check_bounds():
    r = Fraction(13,25)
    assert (2-r*r)**2<3 and 4*r**3<1 and shape(r)<1
    assert shape(Fraction(522,1000))<1<shape(Fraction(523,1000))
    x = fmpz_poly([0,1])
    golden_polynomial = x**2+x-1
    numerator = 2*(1+x)**2*x**3+(2*x**2-2*x**3-5*(1-x))*(1-x**3)
    assert numerator % golden_polynomial == 0
    lo, hi = Fraction(3,5), Fraction(13,21)
    assert lo**2+lo<1<hi**2+hi and 4*hi**3<1
    majorant = hi**3*(1+hi)/(1-hi**3)
    assert (1+hi)*majorant-hi**3+hi**2<1
    # 1+sqrt(13)>2 sqrt(5) is equivalent, after squaring, to sqrt(13)>3.
    assert 13>3**2
    for u in range(1,20):
        for v in range(u,25):
            assert 1+u*u+v*v-u-v-u*v==(v-1)**2+(u-1)*(u-v)


def check_rows():
    prime, z = 1009,37
    rows = pairs = 0
    for n in range(4,100):
        R = pow(z,n,prime)
        units = [b for b in range(1,n) if gcd(b,n)==1]
        _,tail = exponent_blocks(n)
        for row,b in zip(tail,units):
            top = max(row)
            ub = pow(z,n+b,prime)
            source = dict(zip(units,row))
            for s in units:
                j = b*s%n
                deficit = top-source[j]
                assert deficit==s-1+b*s//n
                assert pow(R,deficit,prime)*pow(z,j-b,prime)%prime==pow(ub,s-1,prime)
            if n%2 and 2*b<n:
                v = pow(z,n+2*b,prime)
                assert (ub**3-ub*v-ub*v*(R-1))%prime==0
                assert (4*b)%n in units
                pairs += 1
            rows += 1
    return rows,pairs


def check_fixed_polynomial():
    x = fmpz_poly([0,1])
    f = fmpz_poly.cyclotomic(12)(1-x)
    assert f==fmpz_poly([1,-2,5,-4,1])
    tenth = fmpz_poly.cyclotomic(10)(1-x)
    quartic = x**4-3*x**3+5*x**2-3*x+1
    assert quartic == (x*x+1)**2-3*x*(x*x+1)+3*x*x
    count = 0
    for n in range(4,29):
        _,tail = exponent_blocks(n)
        determinant = polynomial_determinant(tail)
        assert f.resultant(determinant)!=0
        count += 1
        if gcd(n,6)>1:
            assert tenth.resultant(determinant)!=0
            assert quartic.resultant(determinant)!=0
            count += 2
    return count


if __name__=="__main__":
    check_bounds()
    rows,pairs = check_rows()
    resultants = check_fixed_polynomial()
    print(f"Checked {rows} tail rows, {pairs} two-row cancellations and {resultants} exact resultants.")

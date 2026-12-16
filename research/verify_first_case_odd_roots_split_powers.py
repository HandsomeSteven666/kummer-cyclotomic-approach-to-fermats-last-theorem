"""Finite checks for the two-cusp norm argument, using local Fermat points only."""

from functools import lru_cache
from itertools import product
from math import comb, factorial, prod

from flint import fmpz_mat
from sympy import primitive_root


def check_ordered_columns():
    count = 0
    for dimension, maximum in ((1,3),(2,2),(3,1)):
        points = list(product(range(maximum+1),repeat=dimension))
        upper = [[sum(1 << j for j,y in enumerate(points) if y[b] > x[b])
                  for b in range(dimension)] for x in points]

        @lru_cache(None)
        def longest(family):
            if not family:
                return 0
            return 1+max(longest(family & mask) for i,row in enumerate(upper)
                         if family & (1 << i) for mask in row)

        for family in range(1,1 << len(points)):
            h = longest(family)
            assert family.bit_count() <= comb(dimension+h-1,dimension)
            count += 1
    return count


def derivatives(indices, degree, z, p, modulus):
    """Integer derivatives at zero for products of normalized odd ratios."""
    result = [1]+[0]*degree
    for i in indices:
        for unit,sign in ((pow(z,-i,modulus),1),(pow(z,i,modulus),-1)):
            jet = [pow(unit,j,modulus)*prod(sign-p*h for h in range(j))
                   for j in range(degree+1)]
            result = [sum(comb(n,j)*result[n-j]*jet[j] for j in range(n+1)) % modulus
                      for n in range(degree+1)]
    return result


def odd_ratio_at_coordinate(a, b, unit, modulus):
    q = -(a+b*unit)*pow(b+a*unit,-1,modulus)
    return q*pow(-unit,-1,modulus) % modulus


def check_local(p, ell):
    degree = 3
    precision = 2*p+4
    modulus = ell**precision
    principal_root = pow(p,-1,ell**(precision-1))
    z = pow(int(primitive_root(ell)), (ell-1)//p*ell**(precision-1),modulus)
    assert z % ell != 1 and pow(z,p,modulus) == 1
    a = ell**2
    base = pow(1+pow(a,p,modulus),principal_root,modulus)
    assert pow(base,p,modulus) == (1+pow(a,p,modulus)) % modulus
    groups = (((),()),((1,),()),((2,),()),((),(1,)),((),(2,)),
              ((1,),(1,)),((1,2),(2,3)))
    rows = [(i,n-i) for n in range(degree) for i in range(n+1)]
    contacts = sharp = 0
    for automorphism in range(1,p):
        root = pow(z,automorphism,modulus)
        jets = [(derivatives(left,degree,root,p,modulus),
                 derivatives(right,degree,root,p,modulus)) for left,right in groups]
        matrix = [[first[i]*second[j] % modulus for first,second in jets] for i,j in rows]
        coefficients = [(-1)**v*int(fmpz_mat([row[:v]+row[v+1:] for row in matrix]).det()) % modulus
                        for v in range(len(groups))]
        for row in matrix:
            assert sum(c*b for c,b in zip(coefficients,row)) % modulus == 0
        for phase in range(p):
            b, c = 1, -base*pow(z,phase,modulus) % modulus
            assert (pow(a,p,modulus)+pow(b,p,modulus)+pow(c,p,modulus)) % modulus == 0
            values = []
            for left,right in groups:
                value = prod(odd_ratio_at_coordinate(a,b,pow(root,i,modulus),modulus) for i in left)
                value *= prod(odd_ratio_at_coordinate(a,c,pow(root,i,modulus),modulus) for i in right)
                y = pow(value % modulus,principal_root,modulus)
                assert pow(y,p,modulus) == value % modulus
                values.append(y)
            total = sum(c0*y for c0,y in zip(coefficients,values)) % modulus
            first, second = pow(p*b,-1,ell), pow(p*c,-1,ell)
            leading = sum(c0*l[i]*r[degree-i]*first**i*second**(degree-i)
                          *pow(factorial(i)*factorial(degree-i),-1,ell)
                          for c0,(l,r) in zip(coefficients,jets) for i in range(degree+1)) % ell
            assert total % ell**(2*degree+1) == leading*ell**(2*degree)
            contacts += 1
            sharp += bool(leading)
        # The normalized ratio at a+b=0 uses a different rational function.
        for i in range(1,(p+1)//2):
            unit = pow(root,i,modulus)
            high_a, high_b = a-1, 1
            raw = -(high_a+high_b*unit)*pow(high_b+high_a*unit,-1,modulus)
            y = a*pow(p*(1-root),-1,modulus) % modulus
            eta = (1-root)*pow(1-unit,-1,modulus) % modulus
            normalized = (1-p*eta*y)*pow(1+p*unit*eta*y,-1,modulus)
            assert (raw-normalized) % modulus == 0
    assert sharp > 0
    return contacts,sharp


if __name__ == "__main__":
    print("Finite families checked:", check_ordered_columns())
    for p,ell in ((7,29),(11,23),(13,53)):
        print(f"p={p}, ell={ell}, local contacts and nonzero leading digits:", check_local(p,ell))
    for b in (256,384,512,1024):
        # The explicit bound increases for p>=2^96; log(2)<7/10.
        lower = 1+10*2**(b//12)//(8192*7*b)
        print(f"For p >= 2^{b}, explicit lower bound per nonlinear factor: {lower}")

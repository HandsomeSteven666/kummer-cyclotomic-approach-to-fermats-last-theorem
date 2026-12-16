"""Verify the determinant-three moment and its first nonconstant even third-point jet."""

from math import comb
from itertools import permutations

from flint import nmod_poly
from verify_one_deep_high_cup_determinants import reconstructed_row
from verify_restricted_cup_16843 import irregular_indices


def verify(p, r):
    row = reconstructed_row(p,r)
    degree = r-2
    coefficients = [0]*(degree+1)
    for i in range(3,r-2,2):
        coefficients[i-1] = comb(degree,i-1)*row[(i-1)//2]%p
    poly = nmod_poly(coefficients,p)
    axis = next(i for i,c in enumerate(coefficients) if c)
    unit = coefficients[axis]
    third = pow(3,-1,p)
    boundary = 2*pow(3,degree,p)*int(poly(third))%p

    def homogeneous(x,y):
        if y%p==0:
            return 0
        return pow(y%p,degree,p)*int(poly(x*pow(y%p,-1,p)%p))%p

    for x in range(p):
        eigen = (1 + pow(3,degree+1,p))*int(poly(x))
        reduced = sum(homogeneous(x+n,3)+homogeneous(3*x,1+n*x) for n in (-1,0,1))
        merel = sum(homogeneous(x-n,3)+homogeneous(3*x,1-n*x) for n in (0,1,2))
        merel += homogeneous(2*x-1,2-x)
        assert (merel-reduced)%p == 0
        assert (eigen-reduced-boundary*(pow(x,degree,p)-1))%p == 0
    def jet(n):
        return sum(c*comb(i,n)*pow(third,i-n,p)
                   for i,c in enumerate(coefficients) if i>=n and c)%p
    assert all(jet(n)==0 for n in range(2,axis,2))
    expected = (pow(3,axis+1,p)-1)*(1-pow(3,axis-degree,p))*unit*pow(2,-1,p)
    assert (jet(axis)-expected)%p==0
    return (r,axis,jet(axis))


def verify_six_column_anchor():
    """Check the two cofactors and exact endpoint cancellation in a finite field."""
    p = 127
    exponents = [0,14,28,42,56,70]
    assert all(pow(2,k,p)==1 for k in exponents)
    y = nmod_poly([0,1],p)
    zero = nmod_poly([],p)
    def determinant(lines):
        table = [[(u+v*y)**k for k in exponents] for u,v in lines]
        value = zero
        for perm in permutations(range(6)):
            sign = (-1)**sum(perm[i]>perm[j] for i in range(6) for j in range(i+1,6))
            term = nmod_poly([sign],p)
            for i,j in enumerate(perm):
                term *= table[i][j]
            value += term
        return value
    base = [(1,0),(1,1),(1,-1),(1,2),(1,-2)]
    plus,minus = [determinant(base+[(2,t)]) for t in (1,-1)]
    common_minor = determinant([(0,1)]+base)
    assert all(plus[i]==minus[i]==0 for i in range(15))
    assert plus[15]!=0 and (int(plus[15])+int(minus[15]))%p==0
    assert all(common_minor[i]==0 for i in range(10)) and common_minor[10]!=0
    for endpoints in ((1,2,3,4,5,6),(1,0,4,0,0,0)):
        cutoff = max(k for k,c in zip(exponents,endpoints) if c)
        def endpoint(sign):
            return sum((c*y**(cutoff-k)*(2+sign*y)**k
                        for c,k in zip(endpoints,exponents) if c),zero)
        eplus,eminus = endpoint(1),endpoint(-1)
        assert eplus[0]==eminus[0]!=0
        anchor = eminus*plus-eplus*minus
        assert all(anchor[i]==0 for i in range(15)) and anchor[15]!=0


if __name__=="__main__":
    verify_six_column_anchor()
    for prime in (37,157,491,617,691):
        print(prime,[verify(prime,r) for r in irregular_indices(prime)])

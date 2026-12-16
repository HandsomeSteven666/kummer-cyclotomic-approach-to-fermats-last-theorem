"""Exact norms at the unique p-adic place and Smith factors of the cross ratios."""

from fractions import Fraction
from itertools import product
from math import comb, prod

from flint import fmpz_mat, fmpz_mod_poly_ctx, fmpz_mpoly_ctx, fmpz_poly, nmod_poly


def prime_order(value, p):
    value = abs(int(value))
    assert value != 0
    n = 0
    while value % p == 0:
        value //= p
        n += 1
    return n


def cross_ratio_valuations(p, j, depth, unit, indices):
    ring = fmpz_mpoly_ctx.get(["x", "w"])
    x, w = ring.gens()
    cyclotomic = fmpz_poly.cyclotomic(p**j)
    relative = w**p-x**p+1
    phase = x**(p**(j-1))
    ramification = p*cyclotomic.degree()
    c = p**depth*unit
    # Truncate b = -(1+c^p)^(1/p) after its linear binomial term.
    b = -1-c**p//p
    assert prime_order(1+b**p+c**p,p) >= 2*p*depth-1

    def valuation(polynomial):
        norm = relative.resultant(polynomial,1).to_dict()
        univariate = fmpz_poly()
        for (power, w_power), coefficient in norm.items():
            assert w_power == 0
            univariate[power] = coefficient
        return prime_order(cyclotomic.resultant(univariate % cyclotomic),p)

    for i,k in indices:
        row, column = phase**i, phase**k
        delta = c*w*(1-phase)*(row*x+b*column)
        denominator = (phase*row*w-c)*(b*column*w+c*x)
        base = valuation(denominator)
        order = valuation(delta)
        assert order-base == ramification*depth+ramification//(p-1)
        assert valuation(delta-c*(phase-1)*denominator) > order
    return len(indices)


def residual_frobenius(p):
    # Work in F_p[X]/(X^p-X+u) without assuming irreducibility.
    x = nmod_poly([0,1],p)
    for u in range(1,p):
        modulus = x**p-x+u
        value = x
        for i in range(1,p+1):
            value = pow(value,p,modulus)
            assert value == x-i*u
        assert modulus.factor()[1] == [(modulus,1)]
    return p-1


def integral_grid(p):
    cells = list(product(range(p),repeat=2))
    entries = [[int(r==i)-int(r==(i+1)%p)+int(l==(k+1)%p)-int(l==k)
                for i,k in cells] for r,l in cells]
    smith = fmpz_mat(entries).snf()
    nonzero = [int(smith[i,i]) for i in range(p*p) if smith[i,i]]
    assert nonzero == [1]*(2*p-4)+[p,p]
    return len(nonzero)


def local_depths(p, j):
    e = (p-1)*p**(j-1)
    # Direct binomial coefficients for the two independent base changes.
    delta_break_depth = min(prime_order(comb(p,m),p)*e+m for m in range(1,p))
    central_depth = min(prime_order(comb(p,m),p)*e+m-p for m in range(1,p))
    assert delta_break_depth == e+1 and central_depth == e-(p-1)
    assert p*e//(p-1)-delta_break_depth == p**(j-1)-1
    assert p*e//(p-1)-central_depth == p**(j-1)+p-1
    assert 1 < p**(j-1)-1 < p**j-1
    d1, dj = Fraction(1,p-1), Fraction(1,e)
    assert 1+2*d1-dj > 1+d1


def reciprocity_residues():
    from sympy.ntheory.residue_ntheory import nthroot_mod

    grids = 0
    for p,q in ((5,401),(7,1373),(11,2663)):
        phases = [x for x in range(1,q) if pow(x,p,q) == 1]
        zeta = next(x for x in phases if x != 1)
        for r in range(2,q):
            if pow(r,p*p,q) != 1 or pow(r,p,q) == 1:
                continue
            c = nthroot_mod((pow(r,p,q)-1)%q,p,q)
            if c is None:
                continue
            a,b = 1,-r
            table = [[-(a*i+b*k+c)*pow(a*i+b*k,-1,q)%q for k in phases] for i in phases]
            if not all(all(row) for row in table):
                continue
            index = phases.index(zeta)
            grid = prod(table[0])*prod(row[index] for row in table)
            grid *= pow(prod(table[index])*prod(row[0] for row in table),-1,q)
            row_scale = (pow(a+c,p,q)+pow(b,p,q))*(pow(b*zeta+c,p,q)+pow(a,p,q))
            col_scale = (pow(a*zeta+c,p,q)+pow(b,p,q))*(pow(b+c,p,q)+pow(a,p,q))
            assert grid%q == row_scale*pow(col_scale,-1,q)%q
            grids += 1
    branches = 0
    for p,q in ((11,20627839),(13,222067)):
        generator = next(pow(g,(q-1)//(p*p),q) for g in range(2,q)
                         if pow(g,(q-1)//p,q) != 1)
        auxiliary = [x for k in range(1,p*p) if k%p
                     for x in [pow(generator,k,q)]
                     if (pow(x,p,q)-1-pow(x-1,p,q))%q == 0]
        assert auxiliary
        for x in auxiliary:
            zeta, w = pow(x,p,q),x-1
            for b in range(1,80):
                c = nthroot_mod((-1-pow(b,p,q))%q,p,q)
                if not c:
                    continue
                aa = [w-c,zeta*w-c]
                bb = [(b*y*w*pow(x,-1,q)+c)%q for y in (1,zeta)]
                if any(v%q == 0 for v in aa+bb):
                    continue
                ratio = aa[0]*bb[1]*pow(aa[1]*bb[0],-1,q)%q
                numerator = (x-1-c)*(b*zeta*(x-1)+c*x)
                denominator = (zeta*(x-1)-c)*(b*(x-1)+c*x)
                assert ratio == numerator*pow(denominator,-1,q)%q
                branches += 1
    assert grids and branches
    return grids,branches


def sixth_root_support():
    from math import gcd
    from flint import fmpz
    diagonal = primitive = 0
    for p in (5,7,11,13,17):
        q = next(6*p*k+1 for k in range(1,100) if fmpz(6*p*k+1).is_prime())
        generator = next(pow(g,(q-1)//(6*p),q) for g in range(2,q)
                         if all(pow(g,(q-1)//d,q)!=1 for d in (2,3,p)))
        zeta = pow(generator,6,q)
        for n in (1,5):
            theta = pow(generator,n*p,q)
            w = theta-1
            assert pow(w,p,q) == (pow(theta,p,q)-1)%q
            for r,l in product(range(p),repeat=2):
                c = w*pow(zeta,r,q)%q
                b = -theta*pow(zeta,r-l,q)%q
                assert (1+pow(b,p,q)+pow(c,p,q))%q == 0
                a_zeros = [i for i in range(p) if (pow(zeta,i,q)*w-c)%q == 0]
                b_zeros = [i for i in range(p) if (b*pow(zeta,i,q)*w+c*theta)%q == 0]
                assert (a_zeros,b_zeros) == ([r],[l])
                support = int(r==0)-int(r==1)+int(l==1)-int(l==0)
                order = 3 if r==l else 3*p
                assert pow(b,order,q)==1
                assert all(pow(b,order//k,q)!=1 for k in {3,p} if order%k==0)
                if r==l:
                    assert support==0
                    diagonal += 1
                elif support:
                    assert gcd(p,support)==1
                    primitive += 1
    return diagonal,primitive


def global_artin_product(p, depth, t):
    # The fixed cross ratio has the predicted wild value already for b=-a.
    # Away from p use every prime of its divisor, without assuming a Fermat point.
    from sympy import factorint
    c = p**depth
    m = p**t
    cyclotomic = list(fmpz_poly.cyclotomic(m))
    prime_indices = {}
    for a, constant_sign in ((1,1),(-1,-1)):
        for conductor,sign in ((3,constant_sign),(3*p,-constant_sign)):
            absolute_norm = int(fmpz_poly.cyclotomic(conductor)(a*c))
            for q,order in factorint(absolute_norm).items():
                assert order == 1 and q not in prime_indices
                prime_indices[int(q)] = (a,sign,conductor)
    total = 0
    places = 0
    for q,(a,sign,conductor) in prime_indices.items():
        ring = fmpz_mod_poly_ctx(q)
        x = ring.gen()
        for factor,power in ring(cyclotomic).factor()[1]:
            assert power == 1
            zeta = pow(x,p**(t-1),factor)
            if conductor != 3 and (zeta**2+a*c*zeta+c*c)%factor != 0:
                continue
            value = pow(1-x,(q**factor.degree()-1)//m,factor)
            index = next(i for i in range(m) if pow(x,i,factor)==value)
            total += sign*index
            places += 1
    assert total % (p**depth) == -2*p**(depth-1) % (p**depth)
    return p,depth,t,places,total%m


if __name__ == "__main__":
    for p,j,depth,unit in [(5,2,3,1),(7,2,3,2),(5,3,4,3),(11,2,3,2)]:
        pairs = [(0,0),(1,2)]
        print("Exact global norms checking cross-ratio leading coefficients:",
              p,j,depth,cross_ratio_valuations(p,j,depth,unit,pairs))
    for p in [3,5,7,11,13]:
        print("Frobenius classes and nonzero integer invariants:",
              p,residual_frobenius(p),integral_grid(p))
    for p,j in product([5,7,11,13,17],range(2,9)):
        local_depths(p,j)
    print("Independent binomial depth comparisons:", 35)
    print("Weighted grid products and degree-one auxiliary residues:", reciprocity_residues())
    print("Cancelled diagonal and surviving primitive marks at sixth roots:", sixth_root_support())
    for parameters in ((5,2,2),(5,2,3),(5,3,3),(7,2,2)):
        print("Full tame Artin product in the cyclotomic field:",global_artin_product(*parameters))

"""Compute the two ray characters from cyclotomic coefficients at local Fermat points."""

from math import prod

from flint import fmpz_mat, fmpz_mod_mat, fmpz_mod_ctx, fmpz_mod_poly_ctx

from verify_fermat_phase_orbits import check_coordinate_intersection


def ordp(n, p):
    assert n
    result = 0
    while n % p == 0:
        result += 1
        n //= p
    return result


def first_matrix(p):
    half = pow(2,-1,p)
    return [[(1-i-j)*half*pow(j-i,-1,p) % p if i!=j else 0
             for j in range(p)] for i in range(p)]


def check_first_layer(p):
    mat = first_matrix(p)
    ctx = fmpz_mod_ctx(p)
    assert fmpz_mod_mat(mat,ctx).rank() == p-1
    half = pow(2,-1,p)
    null = [pow(i-half,(p-1)//2,p) for i in range(p)]
    for i,row in enumerate(mat):
        assert sum(v*w for v,w in zip(row,null)) % p==0
        assert sum(row) % p==half
    assert sum(v!=0 for row in mat for v in row)==(p-1)**2


def check_ray_matrix(p, h, unit):
    A, e = p*h-1, p-1
    diagonal_depth = A-h-1
    digits = max(diagonal_depth+7, A+3)
    bound = p**digits
    R = fmpz_mod_poly_ctx(bound)
    X = R.gen()
    phi = R([1]*p)
    roots = [pow(X,i,phi) for i in range(p)]
    omega = [0]+[pow(i,p**(digits-1),bound) for i in range(1,p)]
    inverse_omega = [0]+[pow(z,-1,bound) for z in omega[1:]]
    denom_minus = sum(i*inverse_omega[i] for i in range(1,p))
    minus_scale = -pow(denom_minus,-1,bound)
    c = unit*p**h
    # Newton lift a=-root(1+c^p), with b=1.
    # Newton division by p costs one digit, so keep a margin.
    big = p**(digits+4)
    root = 1
    for _ in range(1+digits.bit_length()):
        residual = (pow(root,p,big)-1-c**p) % big
        assert residual%p==0
        root = (root-(residual//p)*pow(root,1-p,big)) % big
    assert (pow(root,p,big)-1-c**p)%p**(digits+3)==0
    x = 1-root
    assert ordp(x,p)==A
    # Only the p-primary part of c is inverted before reducing the p-adic unit.
    w = (x//p**h)*pow(unit,-1,bound) % bound
    cutoff = digits+2
    divisors = []
    for n in range(1,cutoff+1):
        pp = p**ordp(n,p)
        divisors.append((pp,(-1)**(n+1)*pow(n//pp,-1,bound)))

    def projections(t):
        power = t
        pos, neg = 0,0
        for pp,scalar in divisors:
            if not power:
                break
            coeffs = [int(v) for v in power.coeffs()]
            if pp>1:
                assert all(v%pp==0 for v in coeffs)
            coeffs = [v//pp for v in coeffs]
            pos += scalar*sum(v*z for v,z in zip(coeffs,omega))
            neg += scalar*sum(v*z for v,z in zip(coeffs,inverse_omega))
            power = power*t % phi
        assert not power
        pos %= bound
        assert pos%p==0
        return pos//p, neg*minus_scale % bound

    prec = p**(diagonal_depth+2)
    mat = [[0]*p for _ in range(p)]
    H = first_matrix(p)
    for r in range(p):
        if r:
            xover = -(x//p)*sum(j*roots[(r*j)%p] for j in range(1,p))
            lamratio = sum(roots[(r*j)%p] for j in range(pow(r,-1,p)))
            base = projections(-xover)
            assert all(n%p==0 for n in base)
        for i in range(p):
            j = (i+r)%p
            if r:
                t = (-xover-c*roots[(j-1)%p]*lamratio) % phi
                readings = projections(t)
                pos,neg = ((n-v//p)%prec for n,v in zip(readings,base))
            else:
                t = -(w//p)*sum(k*roots[(1-i+k)%p] for k in range(1,p))
                pos,neg = (v%prec for v in projections(t % phi))
            assert pos%p**(h-1)==0
            assert pos//p**(h-1)%p==unit*H[i][j]%p
            if i==j:
                assert (neg-w//p) % p**(diagonal_depth+1)==0
                coeff = (-pow(12,-1,p)-i*(i-1)*pow(2,-1,p))%p
                assert (pos-(w//p)*coeff)%p**(diagonal_depth+1)==0
            elif (i+j)%p==1:
                # neg may require more precision than the determinant; check in a second pass below.
                assert neg%p**min(A-2,diagonal_depth+2)==0
            mat[i][j]=pos//p**(h-1)
        if r:
            i = (1-r)*pow(2,-1,p)%p
            j = (i+r)%p
            neg = projections((-xover-c*roots[(j-1)%p]*lamratio)%phi)[1] - base[1]//p
            assert (neg-(x//(p*p))*pow(r,-1,p))%p**(A-1)==0
    determinant = int(fmpz_mat(mat).det())
    gap = A-2*h
    assert ordp(determinant,p)==gap
    predicted = -pow(24,-1,p)*pow(unit,p-1,p)*(w//p**(A-h))
    assert determinant//p**gap%p == predicted%p
    print("two characters and determinant",p,h,unit,"valuation",(p-1)*(h-1)+diagonal_depth)


def check_first_case(p):
    ring = fmpz_mod_poly_ctx(p)
    t = ring.gen()
    mod = t**4
    xi = 1+t+pow(2,-1,p)*t**2+pow(6,-1,p)*t**3
    phase = [pow(xi,j,mod) for j in range(p)]
    eta = phase[-1]-1
    for v in range(2,p):
        if 2*v % p == 1:
            continue
        delta = v*(xi-1)
        logarithm = (delta-pow(2,-1,p)*delta**2+pow(3,-1,p)*delta**3) % mod
        assert int(logarithm[3]) == v*(1-v)*(1-2*v)*pow(6,-1,p) % p
        for r in range(p):
            factors = [(1-v+v*phase[r]-z*eta) % mod for z in phase]
            for j in range(p):
                assert (factors[j-1]*factors[(j+1)%p]-(1+t**3)*factors[j]**2) % mod == 0
    print("first case cubic class and second differences",p)


def check_joint_weights(p):
    ring = fmpz_mod_poly_ctx(p)
    t = ring.gen()
    factorial = [1,1,2,6,24,120]
    exponential = sum(t**i*pow(f,-1,p) for i,f in enumerate(factorial))
    for v in range(2,p):
        delta = v*(exponential-1)
        series = sum((-1)**(i+1)*pow(i,-1,p)*delta**i for i in range(1,6)) % t**6
        expected = v*(1-v)*(1-2*v)*(1-12*v+12*v*v)*pow(120,-1,p)
        assert int(series[5]) == expected%p
        if 2*v%p!=1:
            assert any((1-2*u)*(1-12*u+12*u*u)%p for u in (v,pow(v,-1,p)))
    values = [[pow(r,3,p),pow(r,5,p)] for r in range(p)]
    assert fmpz_mod_mat(values,fmpz_mod_ctx(p)).rank()==2


def check_grid_prime(p, ell, residue_xi, residue_d):
    # Work with a simple local branch of the model, including a=0 or b=0 mod ell.
    precision = 25
    modulus = ell**precision
    xi = pow(residue_xi,ell**(precision-1),modulus)
    phase = [pow(xi,i,modulus) for i in range(p)]
    eta = phase[-1]-1

    def lift(x, polynomial, derivative):
        assert polynomial(x) % ell == 0
        for _ in range(precision.bit_length()):
            x = (x-polynomial(x)*pow(derivative(x),-1,modulus)) % modulus
        assert polynomial(x) % modulus == 0
        return x

    d = lift(residue_d, lambda z: (z+eta)**p-z**p-1,
             lambda z: p*((z+eta)**(p-1)-z**(p-1)))
    e = (d+eta) % modulus

    def valuation(z):
        z %= modulus
        return ordp(z,ell) if z else precision

    def symbol(z):
        z %= modulus
        exponent = valuation(z)
        assert exponent < precision and exponent % p == 0
        return pow(z//ell**exponent,(ell-1)//p,ell)

    def quotient(num, denom):
        return symbol(num)*pow(symbol(denom),-1,ell) % ell

    for depth in (1,2,3):
        i,j = depth % p,(2*depth)%p
        if e % ell:
            b = (phase[i]*d+ell**depth) % modulus
            a = lift((-phase[j]*e)%ell,lambda z:z**p+b**p+1,lambda z:p*z**(p-1))
        else:
            a = (-phase[j]*e+ell**depth) % modulus
            b = lift(phase[i]*d%ell,lambda z:z**p+a**p+1,lambda z:p*z**(p-1))
        rows = [b-z*d for z in phase]
        cols = [-a-z*e for z in phase]
        assert prod(rows)%modulus == prod(cols)%modulus == (b**p-d**p)%modulus
        grid = [[min(valuation(row),valuation(col)) for col in cols] for row in rows]
        assert list(map(sum,grid)) == list(map(valuation,rows))
        assert list(map(sum,zip(*grid))) == list(map(valuation,cols))
        forms = [[phase[-k]*a+phase[-m]*b+eta for k in range(p)] for m in range(p)]
        for m in range(p):
            assert (prod(forms[m])-(b+phase[m]*eta)**p-a**p)%modulus==0
            assert (prod(row[m] for row in forms)-(a+phase[m]*eta)**p-b**p)%modulus==0
            for k,multiplicity in enumerate(grid[m]):
                if not multiplicity:
                    continue
                assert valuation(forms[m][k])==multiplicity
                assert quotient(d+1,d-1)==quotient(b+phase[m],b-phase[m])
                assert pow(symbol(d-1),1-p,ell)*pow(symbol(p*eta),-1,ell)%ell == quotient(b-phase[m],phase[m]*p*eta)
                conjugate = quotient(e-1,e+1)
                negative = quotient(d+1,d-1)*pow(conjugate,-1,ell)%ell
                assert negative == quotient(b+phase[m],b-phase[m])*quotient(a-phase[k],a+phase[k])%ell
                assert negative*pow(quotient(e+1,d-1),p-1,ell)%ell == symbol(phase[(k-m)%p])*quotient(b+phase[m],a+phase[k])%ell
    print("local grid, multiplicities and residue symbols",p,ell,residue_d)


if __name__ == "__main__":
    for p in (5,7,11,13,17,19,23,29,31):
        candidates, survivors = check_coordinate_intersection(p)
        assert not survivors and [q for q,f in candidates] == ([18503] if p==29 else [])
    for p in (5,7,11,37):
        check_first_case(p)
    for p in (7,11,13,17,37,101,263):
        check_joint_weights(p)
    for args in ((5,11,3,0),(5,31,16,30),(5,131,53,63),(7,211,148,14),(37,673549,339583,195928)):
        check_grid_prime(*args)
    for p in (5,7,11,17,37,101,257,263):
        check_first_layer(p)
    for p,h,u in ((5,3,1),(5,4,2),(7,3,2),(11,3,1),(17,3,-1),(37,3,2)):
        check_ray_matrix(p,h,u)

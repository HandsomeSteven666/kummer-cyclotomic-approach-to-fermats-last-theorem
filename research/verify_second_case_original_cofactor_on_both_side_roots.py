"""Evaluate the side-root identities on actual local solutions and Taylor jets."""

from itertools import product
from fractions import Fraction
from functools import lru_cache
from math import comb, gcd

from sympy import primerange
from sympy.ntheory.residue_ntheory import nthroot_mod


def hensel(value, derivative, initial, ell, precision):
    root, modulus = initial, ell
    assert value(root, ell) % ell == 0
    inverse = pow(derivative(initial) % ell, -1, ell)
    for _ in range(1, precision):
        new_modulus = modulus*ell
        error = value(root, new_modulus) % new_modulus
        assert error % modulus == 0
        root -= modulus*((error//modulus)*inverse % ell)
        root %= new_modulus
        modulus = new_modulus
    assert value(root, modulus) % modulus == 0
    return root


def branch_equation(p, z, k, modulus):
    total = sum((-1)**(i+1)*comb(p,i)*pow(1+k*z,p-i,modulus)
                *pow(z,p*(i-1),modulus) for i in range(1,p+1))
    return (pow(k,p,modulus)-total) % modulus


def check_local(p, ell, w):
    roots = [i for i in range(1,ell) if pow(i,p,ell) == p % ell]
    f = p**(p-1)-2**p
    precision = max(3,(p-1)//3)*w+4
    modulus, z = ell**precision, 2*ell**w
    Y, B = -2, 1
    for eps,rho in product(roots, repeat=2):
        k = hensel(lambda u, mod: branch_equation(p,z,u,mod),
                   lambda u: p*u**(p-1), rho,ell,precision)
        m,v = z,1
        a,b,c = z**p-1-k*z, -k*z, 1+k*z
        n = hensel(lambda u,mod: pow(u,p,mod)-p*(a+b),
                   lambda u: p*u**(p-1), -eps,ell,precision)
        assert (pow(a,p,modulus)+pow(b,p,modulus)+pow(c,p,modulus)) % modulus == 0
        assert (pow(m,p,modulus)-a-c) % modulus == (pow(v,p,modulus)-b-c) % modulus == 0
        check_detector(p,ell,w,z,k,n,modulus,eps==rho)
        X = p*(m+v)*pow(n,-1,modulus) % modulus
        P = sum(pow(X,i,modulus)*pow(Y,p-1-i,modulus) for i in range(p))*pow(p,-1,modulus) % modulus
        W = P*pow(B,-2,modulus) % modulus
        assert (2**p*p*B*B*W*(X-Y)-f*pow(Y,p,modulus)) % ell**w == 0
        x = X*pow(Y,-1,modulus) % modulus
        if f % ell:
            assert (X-Y) % ell and W % ell
            if (ell-1) % p == 0:
                symbol = lambda u: pow(u % ell,(ell-1)//p,ell)
                rhs1 = f*pow(p*B*B*(X-Y),-1,ell)
                rhs2 = 2*f*pow(p*Y*B*B*(pow(eps,p-1,ell)-2),-1,ell)
                assert symbol(W) == symbol(rhs1) == symbol(rhs2)
                assert symbol(pow(X,p,ell)-pow(Y,p,ell)) == symbol(f)
        else:
            assert (W % ell == 0) == ((2*eps-p) % ell != 0)
            if (p-2*rho) % ell:
                assert (2**p*pow(x,p,modulus)-p**(p-1)) % ell**(w+1) != 0
    return len(roots)**2


def mult(a,b,N,modulus):
    coeff = [sum(a[k]*b[i-k] for k in range(i+1)) for i in range(N)]
    return coeff if modulus is None else [c % modulus for c in coeff]


def poly_pow(a, exponent, N, modulus):
    result = [1]+[0]*(N-1)
    for _ in range(exponent):
        result = mult(result,a,N,modulus)
    return result


@lru_cache
def common_coefficients(p):
    N = (p-1)//3
    H = [Fraction(1)]+[Fraction(0)]*(N-1)
    for j in range(1,N):
        shifted = [1]+H[:-1]
        H[j] = (poly_pow(shifted,p-1,N,None)[j]-poly_pow(H,p,N,None)[j]
                -2*poly_pow(H,p+1,N,None)[j-1])/p
        assert (p**j*H[j]).denominator == 1
    return H


def check_detector(p,ell,w,z,k,n,modulus,aligned):
    K0 = (pow(z,p-1,modulus)-k)*pow(n,-1,modulus) % modulus
    subtotal = 0
    for j, coeff in enumerate(common_coefficients(p)):
        coeff_mod = coeff.numerator*pow(coeff.denominator,-1,modulus)
        subtotal += coeff_mod*pow(-n,j,modulus)*(pow(z,j,modulus)+pow(z,p-3-2*j,modulus))
        diff = (K0-subtotal) % modulus
        if aligned:
            assert diff % ell**((j+1)*w) == 0
        else:
            assert diff % ell != 0


def check_jets(p,ell):
    f = p**(p-1)-2**p
    assert f % ell == 0
    N = 5
    # The exact term of order z^p in the branch equation begins above degree 4.
    rho = p*pow(2,-1,ell) % ell
    k = [rho,0,0,0,0]
    derivative = p*pow(rho,p-1,ell)
    for i in range(1,N):
        u = [1]+k[:-1]
        residual = poly_pow(k,p,N,ell)[i]-p*poly_pow(u,p-1,N,ell)[i]
        k[i] = -residual*pow(derivative,-1,ell) % ell
    jet = [(comb(p,i)-(0 if i == 0 else 2*k[i-1])-(1 if i == 0 else 0))%ell
           for i in range(N)]
    assert jet[:3] == [0,0,0]
    assert jet[3] == -p*(p-1)*(2*p-1)*pow(24,-1,ell) % ell
    return jet[3]


def read_all(p,q,Y,B):
    f = p**(p-1)-2**p
    if (q-1) % (p*p) or f*Y*B % q == 0 or pow(p,(q-1)//p,q) != 1:
        return None
    # Compute one root and its p translates in the cyclic residue field.
    roots = nthroot_mod(p,p,q,all_roots=True)
    assert len(roots) == p
    readings = [pow(2*f*pow(p*Y*B*B*(pow(u,p-1,q)-2),-1,q),(q-1)//p,q)
                for u in roots]
    assert pow(f,(q-1)//p,q)*prod_mod(readings,q) % q == 1
    return readings.count(1), roots, readings


def prod_mod(values,modulus):
    out = 1
    for v in values:
        out = out*v % modulus
    return out


def check_integral_norms():
    count = 0
    for p, D, u in product((5,7,11),range(1,15),range(1,7)):
        N = -2*D + p**4*u
        if gcd(N,D) != 1:
            continue
        gamma = gcd(N,2)
        X,Y = N//gamma,-2*D//gamma
        phi = (X**p-Y**p)//(X-Y)
        L = N**p+p**(p-1)*D**p
        f = p**(p-1)-2**p
        assert phi % p == 0
        P = phi//p
        assert gcd(L,P) == gcd(f,P)
        assert Y**p*L == D**p*(f*Y**p-2**p*(X**p-Y**p))
        count += 1
    return count


def main():
    tests = [(5,31),(5,401),(5,601),(5,593),(7,43),(7,281),(7,223),
             (11,1013),(11,1453),(11,7)]
    local = sum(check_local(p,q,w) for p,q in tests for w in (1,2,4))
    jets = {(p,q):check_jets(p,q) for p,q in ((5,593),(7,17),(7,31),(7,223),(11,7))}
    found = {}
    for q in primerange(2,30000):
        outcome = read_all(5,int(q),-62,11)
        if outcome is not None:
            found.setdefault(outcome[0], (int(q),outcome[1],outcome[2]))
    assert 0 in found and 1 in found
    joint = {q:read_all(5,q,-101,1) for q in (251,2851)}
    assert all(pow(593,(q-1)//5,q) == 1 for q in joint)
    assert joint[251][0] == 1 and joint[251][1][joint[251][2].index(1)] == 192
    assert joint[2851][0] == 0
    for p in (11,17,31):
        for w in (1,2):
            ell,z,precision = 2,3*2**w,((p-1)//3+2)*w
            modulus = ell**precision
            k = hensel(lambda u,M: branch_equation(p,z,u,M),lambda u:p*u**(p-1),1,ell,precision)
            n = hensel(lambda u,M:pow(u,p,M)-p*(z**p-1-2*k*z),
                       lambda u:p*u**(p-1),1,ell,precision)
            check_detector(p,ell,w,z,k,n,modulus,True)
    joint_count = sum(sum(t)%5 == 0 and 0 in t for t in product(range(5),repeat=5))
    assert 5*joint_count == 5**5-4**5+4
    print(f"{local} local side-root tuples checked, including both types of contact.")
    print(f"Special third Taylor coefficients modulo the specified prime: {jets}")
    print(f"p=5,Y=-62,B=11, no allowed phase: {found[0]}")
    print(f"p=5,Y=-62,B=11, one allowed phase: {found[1]}")
    print(f"p=5,Y=-101,B=1: f splits at both 251 and 2851; allowed counts 1 and 0.")
    print(f"Combined p=5 count {joint_count}/3125; simultaneous side divisibility checked through order 10.")
    print(f"{check_integral_norms()} exact integral norm and gcd identities checked.")


if __name__ == "__main__":
    main()

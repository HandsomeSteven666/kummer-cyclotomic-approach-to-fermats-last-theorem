"""Exact checks of the paired numerator reciprocity formulas."""

from functools import lru_cache
from math import gcd, isqrt

from flint import nmod_poly
from sympy import factorint, isprime, n_order, primerange, sqrt_mod

from verify_first_case_complement_branches import lift, valuation


def exponent(base, value, p, modulus):
    return next(i for i in range(p) if pow(base, i, modulus) == value)


def quotient(z, p):
    return (pow(z, p-1, p*p)-1)//p


@lru_cache(None)
def rational_tame(p, ell, k):
    """Sum the exponents over all primes above ell in the cyclotomic field."""
    f = int(n_order(ell, p))
    x = nmod_poly([0, 1], ell)
    phi = nmod_poly([1]*p, ell)
    unit = nmod_poly([1], ell)
    for j in range(1, p):
        unit = (unit*(k+x**j).pow_mod(pow(j, -1, p), phi)) % phi
    value = unit.pow_mod((ell**f-1)//p, phi)
    # Each prime occurs f times in this enumeration of all embeddings.
    return next(i for i in range(p) if x.pow_mod(f*i, phi) == value)


@lru_cache(None)
def norm_primes(p, u, w):
    assert gcd(u,w) == 1 and (u+w) % p and u+w
    norm = (u**p+w**p)//(u+w)
    return [(int(ell), multiplicity, -w*pow(u,-1,int(ell)) % ell)
            for ell, multiplicity in factorint(norm).items()]


def direct_symbol(p, u, w, n):
    total = 0
    for ell, weight, zeta in norm_primes(p,u,w):
        if n % ell == 0:
            raise ValueError("arguments share a prime")
        total += weight*exponent(zeta, pow(n,(ell-1)//p,ell),p,ell)
    return total % p


def check_global():
    checks = 0
    for p in (5,7,11):
        for u in range(1,19):
            for w in range(1,19):
                if gcd(u,w) != 1 or (u*w*(u+w)) % p == 0:
                    continue
                h = u*pow(u+w,-1,p*p) % (p*p)
                m = h % p
                if pow(m,p,p*p) != h:
                    continue
                constant = direct_symbol(p,m,1-m,p) + (m**p-m)//p
                for n in (2,3,13,p,p*p*6, -p*7):
                    if any(n % ell == 0 for ell, _, _ in norm_primes(p,u,w)):
                        continue
                    v = valuation(n,p)
                    expected = constant*v - m*quotient(n//p**v,p)
                    for ell, weight in factorint(abs(n//p**v)).items():
                        if u % ell:
                            expected += weight*rational_tame(p,ell,w*pow(u,-1,ell) % ell)
                    assert direct_symbol(p,u,w,n) == expected % p
                    checks += 1
    return checks


def eisenstein_power(a, b, e, mod):
    def mul(x,y):
        r,s = x
        t,u = y
        return ((r*t-s*u)%mod, (r*u+s*t-s*u)%mod)
    result, base = (1,0), (a,b)
    while e:
        if e % 2:
            result = mul(result,base)
        base = mul(base,base)
        e //= 2
    return result


def check_common():
    checks = 0
    for p in (5,7,11,13):
        f = 1 if p % 3 == 1 else 2
        for a in range(1,18):
            for b in range(1,10):
                ell = a*a-a*b+b*b
                if ell in (3,p) or not isprime(ell):
                    continue
                omega = -a*pow(b,-1,ell) % ell
                r,s = eisenstein_power(a,b,p**f-1,p*p)
                assert r%p == 1 and s%p == 0
                assert rational_tame(p,ell,omega) == ((r-1+s)//p) % p
                checks += 1
    return checks


def check_sixth():
    for p in (7,13,19,31,37):
        mod = p**12
        sixth = next(x for x in range(2,p) if (x*x-x+1)%p == 0)
        theta = lift(lambda x, mod: x*x-x+1,sixth,p,12)
        tc = pow(1+theta,p**12,mod)  # Teichmuller representative of 1+theta
        T = (1+theta-tc) % mod
        assert valuation(T,p) == valuation(3**(p-1)-1,p)
        # Independently vary the two local displacements in the elimination for (7).
        for d,sigma in ((1,3), (2,p), (p,1)):
            eps, sig = p**3*d,p**3*sigma
            r = theta*(1+eps) % mod
            a,b,c = sig-r-1,r,1
            j = b*(a+c)**2 + c*(a+b)**2
            power_ratio = pow(r,p-1,mod)*(1-sig)*pow(1-sig*pow(r,-1,mod),-1,mod)
            # log of the p-th power agrees with its principal part minus one mod p^6.
            assert ((p-1)*j + 3*(power_ratio-1)+(2*p+1)*theta*sig) % p**6 == 0


def check_numerator(p,ell,u0,nu,value):
    assert isprime(ell) and ell % (p*p)==1 and pow(nu,p,ell)==1 and nu!=1
    assert pow(nu,rational_tame(p,ell,u0),ell)==value!=1
    for weight in (1,2,4):
        j = ell**weight
        def fermat(u,mod):
            return sum(pow(t,p,mod) for t in (u*u+u-j,1-u+j,u**3-u*u+j))
        u = lift(fermat,u0,ell,2*weight+2)
        mod = ell**(2*weight+2)
        inv = pow(1+u*u,-1,mod)
        a,b,c = [v*inv % mod for v in (u*u+u-j,1-u+j,u**3-u*u+j)]
        assert (a+b-1)%mod==0 and (a+c-u)%mod==0
        assert (b*(a+c)**2 + c*(a+b)**2) % mod == j
        for z in (a+b,b+c,c+a):
            assert pow(z,(ell-1)//p,ell)==1  # Hensel applies to all three units
        h = (u**p*(1+u)**p-(u**(2*p)-1)*(1-u)**p)//(u+1)
        d = (u**(2*p-1)+1)//(u+1)
        assert h % j == 0 and gcd(j,h//j)==gcd(j,d)


def check_excess():
    for p,ell,u0 in ((5,19,15),(7,521,100)):
        assert gcd(p,ell-1) == 1
        for weight in (1,2,3):
            j = ell**weight
            def fermat(u,mod):
                return sum(pow(t,p,mod) for t in (u*u+u-j,1-u+j,u**3-u*u+j))
            u = lift(fermat,u0,ell,2*weight+3)
            assert (1+u)*(1+u*u)*(1-u)*u % ell
            h = (u**p*(1+u)**p-(u**(2*p)-1)*(1-u)**p)//(u+1)
            d = (u**(2*p-1)+1)//(u+1)
            assert valuation(h,ell) == weight+1 and valuation(d,ell)==1


def check_sixth_root_lift():
    p = 1006003
    assert isprime(p) and pow(3,p-1,p*p)==1 and pow(3,p-1,p**3)!=1
    seed = (1+int(sqrt_mod(-3,p)))*pow(2,-1,p) % p
    theta = lift(lambda x,mod: x*x-x+1,seed,p,10)
    def normalized(z,mod):
        u = theta+p*z
        val = sum(pow(a,p,mod*p*p) for a in (u*u+u,1-u,u**3-u*u))
        assert val % (p*p)==0
        return val//(p*p) % mod
    first_digit = -normalized(0,p)*pow(3*theta*theta,-1,p) % p
    z = lift(normalized,first_digit,p,6)
    u = theta+p*z
    assert valuation(u-theta,p)==1 and pow(u,p-1,p*p)!=1


def check_quadratic_primes():
    limit = 10**6
    primes = list(primerange(5,limit+1))
    for order, expected in ((3,[13,181,2521,76543,489061]), (4,[29789])):
        target = {p for p in primes if p%order == 1}
        seen, survivors = set(), []
        for a in range(2,isqrt(4*limit//3)+1):
            for b in range(1, (a+1)//2 if order==3 else min(a,isqrt(limit)+1)):
                p = a*a + b*b - (a*b if order==3 else 0)
                if p not in target:
                    continue
                assert p not in seen
                seen.add(p)
                trace = 2*a - (b if order==3 else 0)
                if (pow(trace,p+1,p*p)-trace*trace+p) % (p*p) == 0:
                    survivors.append(p)
                    assert pow(2,p-1,p*p) != 1
                if p <= 19:
                    # Compare the quadratic trace test with a directly factored wild symbol.
                    for n in ([3,6] if order==3 else [4]):
                        k = next(k for k in range(2,p) if int(n_order(k,p))==n)
                        h = pow(1+pow(k,p,p*p),-1,p*p)
                        m = h % p
                        beta = (direct_symbol(p,m,1-m,p)+(h-m)//p) % p
                        assert (beta == 0) == (p in survivors)
        assert seen == target and sorted(survivors)==expected
        print(f"Checked {len(seen)} split primes for order {order} through {limit}.")


if __name__ == "__main__":
    print(f"Verified {check_global()} whole-symbol identities and {check_common()} Eisenstein transfers.")
    check_sixth()
    for data in ((5,3001,2180,1998,1998), (7,146021,63902,117972,86363),
                 (11,694783,456751,388314,681822), (5,158551,117329,38912,46571)):
        check_numerator(*data)
    p,ell,u=5,158551,117329
    a,b,c=u*(1+u),1-u,u**3-u*u
    assert all(rational_tame(p,ell,v*pow(w,-1,ell)%ell)==0
               for v,w in ((a,b),(b,c),(c,a)))
    check_excess()
    check_sixth_root_lift()
    check_quadratic_primes()
    print("Verified sixth-root expansions, twelve nontrivial numerator lifts, six excess valuations,"
          " and the sixth-root obstruction at p=1006003.")

"""Cup cochains on upper triangular groups and the central Frobenius test."""

from itertools import product
from math import factorial
from random import Random

from flint import nmod_poly


def multiply_u4(g, h, p):
    z, s, b, zs, sb, zsb = g
    v, t, a, vt, ta, vta = h
    return tuple(value % p for value in (
        z+v, s+t, b+a, zs+vt+z*t, sb+ta+s*a, zsb+vta+zs*a+z*ta
    ))


def swap_cochain(g, p):
    return (g[0]*g[1]-g[3]) % p


def paired_cochain(g, h, p):
    return (g[3]*h[2]+g[0]*h[4]) % p


def verify_cochains():
    rng = Random(6157)
    for p in (5, 7, 11, 59):
        for _ in range(1500):
            g, h, k = [tuple(rng.randrange(p) for _ in range(6)) for _ in range(3)]
            gh = multiply_u4(g, h, p)
            hk = multiply_u4(h, k, p)
            assert (swap_cochain(g, p)+swap_cochain(h, p)-swap_cochain(gh, p)
                    +g[1]*h[0]) % p == 0
            assert (paired_cochain(h, k, p)-paired_cochain(gh, k, p)
                    +paired_cochain(g, hk, p)-paired_cochain(g, h, p)) % p == 0
            assert multiply_u4(gh, k, p) == multiply_u4(g, hk, p)


def semidirect_product(g, h, p):
    x, y, z, t = g
    a, b, c, u = h
    second = pow(t, -1, p)*b % p
    return ((x+t*a) % p, (y+second) % p, (z+c+x*second) % p, t*u % p)


def power(g, n, p):
    result = (0, 0, 0, 1)
    for _ in range(n):
        result = semidirect_product(result, g, p)
    return result


def verify_frobenius():
    for p, generator in ((5, 2), (7, 3), (11, 2)):
        assert len({pow(generator, i, p) for i in range(p-1)}) == p-1
        for x, y in product(range(p), repeat=2):
            values = [power((x,y,z,generator), p-1, p) for z in range(p)]
            assert all((a,b,t)==(0,0,1) for a,b,c,t in values)
            assert {c for a,b,c,t in values} == set(range(p))


def check_linear_prime():
    # Only the pure-field splitting pattern is used in this example.
    p, q = 11, 7
    assert pow(3, p-1, p*p) == 1
    assert len({pow(q, i, p) for i in range(p-1)}) == p-1
    root = pow(3, pow(p, -1, q-1), q)
    assert [x for x in range(q) if pow(x, p, q) == 3] == [root]


def verify_ray_derivative():
    for p in (11, 13, 17, 19, 59, 61):
        rho = nmod_poly([0, 1], p)
        modulus = rho*rho+rho+1
        for cubic_root in (rho, rho*rho % modulus):
            z = cubic_root*3
            f0, n = 1+z, p-2
            # The norm of f0 is 7; all sample characteristics differ from 7.
            inv_f0 = f0.xgcd(modulus)[1] % modulus
            coefficients = [f0] + [z*pow(factorial(i),-1,p) for i in range(1,n+1)]
            logarithm = [nmod_poly([],p)]
            # f L'=f' for L=log(f(T)/f(0)).
            for i in range(1,n+1):
                derivative = i*coefficients[i]
                for k in range(1,i):
                    derivative -= k*logarithm[k]*coefficients[i-k]
                logarithm.append(derivative*inv_f0*pow(i,-1,p) % modulus)
            y = -z
            finite = sum(y.pow_mod(k,modulus)*pow(k,-2,p) for k in range(1,p))
            denominator = (1-y.pow_mod(p,modulus))*factorial(n)
            assert (denominator*logarithm[n]+finite) % modulus == 0


if __name__ == "__main__":
    verify_cochains()
    verify_frobenius()
    check_linear_prime()
    verify_ray_derivative()
    print("6000 cochain identities, 195 Frobenius fibres, 12 local derivatives "
          "and the pure-field prime checked.")

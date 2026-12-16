"""Reproduce the integer certificates for the extra three quadratic ratios."""

from argparse import ArgumentParser
from math import prod

from flint import fmpz
import sympy as sp


def collision_certificates():
    t, h, w = sp.symbols("t h w")
    first = (t*t-t+1)**3 - h*t*t*(t-1)**2
    second = (t-1)**3 + h*t*t
    dual = (t-1)**3 - h*t
    j = h**3-7*h**2-h-1
    assert sp.factor(sp.resultant(second, first, t)+(2*h-1)**2*j) == 0
    assert sp.factor(sp.resultant(second, dual, t)-h**3*(h-8)) == 0
    assert sp.factor(sp.discriminant(second, t)-h**2*(4*h-27)) == 0
    assert sp.resultant(t**3+w*t+w, t**2-2*t-2, t).expand() == w*w+4*w-8
    assert sp.discriminant(j,h) == -1472
    assert sp.factor((2*(t*t-t+1)**3-t*t*(t-1)**2)
                     -(t*t+1)*(t*t-2*t+2)*(2*t*t-2*t+1)) == 0
    hn = (t*t-t+1)**3/(t*t*(t-1)**2)
    orbit = [t,1/t,1-t,1/(1-t),1-1/t,t/(t-1)]
    assert sp.factor(prod(x*x+x-1 for x in orbit)-(hn-8)**2) == 0
    assert sp.factor(prod(x**3-x+1 for x in orbit)+j.subs(h,hn)) == 0
    for p in sp.primerange(59, 350):
        for v in range(2, p):
            inv = lambda x: pow(x % p, -1, p)
            a, b, c = 1, -v % p, (v-1) % p
            sides = {(-y*inv(x)) % p for x,y in
                     ((a,b),(a,c),(b,a),(b,c),(c,a),(c,b))}
            if len(sides) != 6 or any(pow(x, 4, p) == 1 for x in sides):
                continue
            cubic = {y*z*inv(x*x) % p for x,y,z in ((a,b,c),(b,c,a),(c,a,b))}
            extended = sides | cubic | {inv(x) for x in cubic}
            hh = (v*v-v+1)**3*inv(v*v*(v-1)**2) % p
            if hh == 0:
                continue
            size = 11 if hh == 8 else 10 if (hh**3-7*hh*hh-hh-1) % p == 0 else 12
            assert len(extended) == size, (p, v, hh, size, extended)
    print("integer collision resultants and direct orbit-size checks passed", flush=True)


def arithmetic_branch_checks():
    # Exact (small-prime) determinants versus the valuations of the Hensel roots.
    companion = sp.Matrix([[0,0,-1],[1,0,1],[0,1,0]])
    for p in sp.primerange(59,350):
        roots = [x for x in range(p) if (x**3-x+1) % p == 0]
        determinant = int((companion**(p-1)-sp.eye(3)).det())
        value = 0
        while determinant % p == 0:
            determinant //= p
            value += 1
        assert value < 7
        local = 0
        for x in roots:
            for depth in range(1,7):
                x -= ((x**3-x+1)//(p**depth)*pow(3*x*x-1,-1,p) % p)*p**depth
                assert (x**3-x+1) % p**(depth+1) == 0
            for depth in range(1,8):
                if pow(x,p-1,p**depth) != 1:
                    break
                local += 1
        assert local == value and len(roots) in (0,1,3)
        if pow(5,(p-1)//2,p) == 1:
            first,second = 0,1
            for _ in range(p-1):
                first,second = second,first+second
            assert first % p == 0
            for x in range(p):
                if (x*x-x-1) % p:
                    continue
                for depth in range(1,4):
                    x -= ((x*x-x-1)//p**depth*pow(2*x-1,-1,p) % p)*p**depth
                assert (first % p**4 == 0) == (pow(x,p-1,p**4) == 1)
    print("Fibonacci and cubic determinant versus local root checks passed", flush=True)


def evaluate(coefficients, base):
    result = fmpz(0)
    for coefficient in reversed(coefficients):
        result = result*base + coefficient
    return result


def diagonal_certificates(limit):
    # pos[k] is the coefficient of T^k in the Eulerian polynomial E_n.
    pos = [fmpz(1)]
    exceptions = []
    for n in range(1,limit):
        if n > 1:
            pos = ([fmpz(1)] +
                   [(k+1)*pos[k] + (n-k)*pos[k-1] for k in range(1,n-1)] +
                   [fmpz(1)])
        m = n+1
        at_two = evaluate(pos, 2)
        at_four = evaluate(pos, 4)
        if n <= 22:
            for u, value in [(2,at_two),(4,at_four)]:
                assert value == sum((-1)**k*sp.binomial(n+1,k)*(j-k+1)**n*u**j
                                    for j in range(n) for k in range(j+1))
            for p in sp.primerange(m+2, m+36):
                for u,value in [(2,at_two),(4,at_four)]:
                    finite = sum(pow(j,n,p)*pow(u,j,p) for j in range(1,p)) % p
                    assert finite == u*int(value)*pow(1-u,p-m,p) % p
        common = at_two.gcd(at_four)
        factors = common.factor()
        assert prod(q**e for q,e in factors) == common
        assert all(q.is_prime() for q,e in factors)
        exceptions.extend((m,int(q)) for q,e in factors if q > m+1)
    print(f"all weights 2..{limit}, eligible simultaneous-zero primes: {exceptions}", flush=True)
    assert not [(m,q) for m,q in exceptions if m <= 8192]


def distribution_checks():
    for p in sp.primerange(17,200):
        if p % 3 != 1:
            continue
        rho = pow(int(sp.primitive_root(p)), (p-1)//3, p)
        for m in (1,2,3,7,12,p-3):
            def normalized(y):
                return sum(pow(a,-m,p)*pow(y,a,p) for a in range(1,p))*pow(1-y,-1,p) % p
            for t in {p-2, pow(-2,-1,p), 5}:
                if pow(t,3,p) == 1:
                    continue
                left = sum(normalized(t*pow(rho,j,p) % p) for j in range(3))
                assert (left-pow(3,1-m,p)*normalized(pow(t,3,p))) % p == 0
    print("finite-sum distribution checks passed", flush=True)


if __name__ == "__main__":
    cli = ArgumentParser()
    cli.add_argument("--limit", type=int, default=8192)
    parameters = cli.parse_args()
    collision_certificates()
    arithmetic_branch_checks()
    distribution_checks()
    diagonal_certificates(parameters.limit)

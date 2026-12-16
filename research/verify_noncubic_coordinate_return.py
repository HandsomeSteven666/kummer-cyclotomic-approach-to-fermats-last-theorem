"""Exact elimination and local lifting for simultaneous noncubic factors."""
from argparse import ArgumentParser
from math import gcd

from flint import fmpz, fmpz_poly, fmpz_mod_poly_ctx


def marked_binomials():
    """Test exact orders of local Fermat factors, including cyclotomic lifts."""
    from sympy import primitive_root
    from verify_fermat_coordinate_sum_and_exterior_factors import forms, evaluate, q as quadratic
    results = []
    for p in (11,17,37,67):
        form = forms(p)[1]
        m = form.degree()
        nu = 1 if p % 6 == 5 else 2
        for k in range(2,2000,2):
            r = 1+k*p*p
            if k % p == 0 or not fmpz(r).is_prime():
                continue
            g = int(primitive_root(r))
            for a in range(1,p):
                xi0 = pow(g,k*p*a,r)
                if pow(1-xi0,(r-1)//p,r) != 1:
                    continue
                D = (xi0*xi0-xi0+1) % r
                real_unit = -pow(1-xi0,p-1,r)*pow(p*xi0**(1+m//2)*D**nu,-1,r) % r
                if pow(real_unit,(r-1)//p,r) != 1:
                    break
            else:
                continue
            break
        else:
            raise AssertionError('no test prime found')
        for depth in (1,2,4):
            cut = r**depth
            modulus = cut*r
            xi = pow(xi0,r**depth,modulus)
            coords = (cut,-xi,1)
            assert sum(pow(x,p,modulus) for x in coords) % modulus == 0
            D = (xi*xi-xi+1) % modulus
            A = -pow(1-xi,p-1,modulus)*pow(p*xi*D**nu,-1,modulus) % modulus
            for f,central in ((form,A),(quadratic,D)):
                vals = [evaluate(f,coords[(h+1)%3],coords[(h+2)%3],modulus)
                        for h in range(3)]
                phase = pow(xi,f.degree(),modulus)
                difference = (vals[2]-phase*vals[1]) % modulus
                assert difference and difference % cut == 0
                assert (vals[0]-central*vals[1]) % cut == 0
                real = central*pow(xi,-(f.degree()//2),modulus) % modulus
                for h,v in enumerate(vals):
                    radicand = real*v**3*pow(vals[0]*vals[1]*vals[2],-1,r) % r
                    symbolic = pow(real,3*((r-1)//p),r) if h == 0 else 1
                    assert pow(radicand,(r-1)//p,r) == symbolic
            small_root = pow(g,k*(a*m % p),r)
            eta = pow(small_root,r**depth,modulus)
            assert pow(eta,p,modulus) == pow(xi,m,modulus)
            T = eta+cut
            assert (pow(T,p,modulus)-pow(xi,m,modulus)) % modulus != 0
            assert (pow(T,p,modulus)-pow(xi,m,modulus)) % cut == 0
            assert pow(T,(r-1)//p,r) == pow(xi,m*k,r) != 1
        results.append((p,r,xi0))
    return results


def cofactor_digit():
    """Check (16) modulo p^(d+2), before and after division by p."""
    checked = 0
    for p in (11,17,37,67):
        for d in range(1,5):
            for b in (0,1,2,p-1):
                B = 1+b*p
                A = B+p*p
                for n in (0,1,p-1):
                    N = 1+n*p**d
                    mod = p**(d+2)
                    x,y = pow(A,p**(d-1),mod),pow(B,p**(d-1),mod)
                    phi = sum(pow(x,j,mod)*pow(y,p-1-j,mod) for j in range(p)) % mod
                    assert phi % p == 0 and phi % (p*p)
                    C = phi//p*pow(N,-1,mod//p) % (mod//p)
                    assert C == (1-(n+b)*p**d) % (mod//p)
                    checked += 1
    return checked


def power_mod(base, exponent, modulus):
    value = fmpz_poly([1])
    while exponent:
        if exponent & 1:
            value = value * base % modulus
        base = base * base % modulus
        exponent //= 2
    return value


def geom(x, k, modulus):
    # Applied only to x of exact order p in the residue field.
    return (pow(x, k, modulus)-1)*pow(x-1, -1, modulus) % modulus


def common_depth(p, q, x, u):
    for t in range(2, 100000):
        modulus = q**t
        x = pow(x, q, modulus)
        a = geom(x, u, modulus)
        z = geom(x, u+1, modulus)
        target = pow(z, p, modulus)
        if (pow(a,p,modulus)+1-target) % modulus or (pow(1+a,p,modulus)-target) % modulus:
            return t-1
    raise ArithmeticError("local precision limit")


def side_cases(coords, p, q):
    s = sum(coords)
    powers = [pow((s-x) % q, (q-1)//p, q) for x in coords]
    assert all(powers)
    multiplier = pow(p, (q-1)//p, q)
    yield 'I', len(set(powers)) == 1
    yield 'II', any(len({y*multiplier % q if i == j else y
                         for i, y in enumerate(powers)}) == 1 for j in range(3))


def certificates(p):
    if p < 11 or not fmpz(p).is_prime():
        raise ValueError("prime exponent at least 11 required")
    phi = fmpz_poly([1]*p)
    raw = set()
    accepted = {'I': {}, 'II': {}}
    for u in range(1, p-1):
        if u > pow(u, -1, p):
            continue
        y = fmpz_poly([1]*u)
        z = fmpz_poly([1]*(u+1))
        zp = power_mod(z,p,phi)
        f = 1 + power_mod(y,p,phi) - zp
        g = power_mod(1+y,p,phi) - zp
        common_norm = gcd(int(phi.resultant(f)),int(phi.resultant(g)))
        assert common_norm
        while common_norm % p == 0:
            common_norm //= p
        factors = fmpz(common_norm).factor()
        reconstructed = 1
        for prime, exponent in factors:
            assert prime.is_prime()
            reconstructed *= int(prime)**exponent
            q = int(prime)
            if q % p != 1:
                continue
            ring = fmpz_mod_poly_ctx(q)
            shared = ring(list(phi)).gcd(ring(list(f))).gcd(ring(list(g)))
            for root, mult in shared.roots():
                x = int(root)
                a, zval = geom(x,u,q), geom(x,u+1,q)
                coords = (a,1,-zval % q)
                assert mult == 1 and all(coords) and sum(coords) % q
                if any((j*j+j*l+l*l) % q == 0 for j,l in
                       [(coords[0],coords[1]),(coords[1],coords[2]),(coords[2],coords[0])]):
                    continue
                raw.add(q)
                for case, passes in side_cases(coords,p,q):
                    if passes:
                        depth = common_depth(p,q,x,u)
                        old = accepted[case].get(q, (0,0,0))
                        if old[0] < depth:
                            accepted[case][q] = (depth,u,x)
        assert reconstructed == common_norm
    return len(raw), accepted


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('primes', nargs='*', type=int, default=[11,13,17,19,37,59,67])
    parser.add_argument('--marked-only', action='store_true')
    args = parser.parse_args()
    print('marked local coordinates (p,r,root):', marked_binomials(), flush=True)
    print('cofactor digits:', cofactor_digit(), flush=True)
    if not args.marked_only:
        for p in args.primes:
            print(p, *certificates(p), flush=True)

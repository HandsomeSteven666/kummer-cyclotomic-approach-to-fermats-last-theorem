"""Recompute the local identities and bounded-cofactor prime sieve for two power rows."""

from functools import cache
from itertools import product
from math import gcd, prod

from sympy import Poly, cyclotomic_poly, factorint, isprime, primitive_root, symbols


def lifted_root(root, order, prime, precision):
    """The unique root of X^order-1 above root modulo prime^precision."""
    modulus = prime
    for _ in range(1, precision):
        next_modulus = modulus * prime
        error = (pow(root, order, next_modulus) - 1) // modulus
        derivative = order * pow(root, order - 1, prime)
        root += modulus * (-error * pow(derivative, -1, prime) % prime)
        modulus = next_modulus
    assert pow(root, order, modulus) == 1
    return root


def marked_identities():
    checked = 0
    for p, q in ((11, 67), (13, 79), (17, 103), (37, 223)):
        generator = int(primitive_root(q))
        for precision in (1, 2, 4):
            modulus = q**precision
            w = lifted_root(pow(generator, (q-1)//3, q), 3, q, precision)
            xi = lifted_root(pow(generator, (q-1)//p, q), p, q, precision)
            def ratio(x, y):
                return x * pow(y, -1, modulus) % modulus
            for mark in range(1, p):
                eta = pow(xi, mark, modulus)
                a, b, c = w*w*eta % modulus, w, 1
                assert (pow(a, p, modulus) + pow(b, p, modulus) + 1) % modulus == 0
                quad = lambda x,y: x*x + x*y + y*y
                r = ratio(eta-w*w, eta-w)
                assert ratio(quad(c,a),quad(a,b)) == r
                assert ratio(w*a-w*w*c,w*a-b) == r
                z = w*r % modulus
                b_unit, c_unit = (1+w*w*eta) % modulus, (1+w*eta) % modulus
                assert ratio(2*z+1,z-w) == b_unit
                assert ratio(-w*(z+2),z-w) == c_unit
                assert ratio(2*z+1,z+2) == -w*ratio(b_unit,c_unit) % modulus
                assert ratio(a+c,b+c) == -w*b_unit % modulus
                assert ratio(a+b,b+c) == -w*w*c_unit % modulus
                checked += 1
    return checked


def endpoint_lifts():
    p,q = 11,1783
    for ell in (1,2,5):
        precision = ell+3
        modulus = q**precision
        w = lifted_root(1589,3,q,precision)
        b = (w+q**ell) % modulus
        a = w*w*495 % q
        current = q
        for _ in range(1,precision):
            next_modulus = current*q
            error = ((pow(a,p,next_modulus)+pow(b,p,next_modulus)+1) % next_modulus)//current
            a += current*(-error*pow(p*pow(a,p-1,q),-1,q) % q)
            current = next_modulus
        assert (pow(a,p,modulus)+pow(b,p,modulus)+1) % modulus == 0
        assert (b*b+b+1) % q**ell == 0 and (b*b+b+1) % q**(ell+1)
        assert (a+b+1)%q
        scale = pow(b+1,-1,modulus)
        sides = (1,p*(a+1)*scale,(a+b)*scale)
        slope = ((w*w*a-w)*pow(w*w*a-b,-1,modulus))%modulus
        conjugate = ((w*a-w*w)*pow(w*a-b,-1,modulus))%modulus
        assert all(pow(v,(q-1)//p,q)==1 for v in (*sides,slope,conjugate))


def successor_distances():
    """Follow the chosen branches to five more successors at split primes in both cases."""
    checked = 0
    for p,q in ((11,67),(13,79),(17,103),(19,229),(37,223)):
        for ell,orientation in product((1,2),(1,2)):
            order = 2 if p%3 == 1 else 1
            precision = max(p*ell,ell*order**5)+3
            modulus = q**precision
            def root_of(value,residue):
                x,depth = residue%q,1
                assert (pow(x,p,q)-value)%q == 0
                while depth < precision:
                    depth = min(2*depth,precision)
                    cut = q**depth
                    derivative = p*pow(x,p-1,cut)
                    x = (x-(pow(x,p,cut)-value)*pow(derivative,-1,cut))%cut
                assert (pow(x,p,modulus)-value)%modulus == 0
                return x
            def check_depth(x,k):
                assert x % q**k == 0 and x % q**(k+1)
            g = int(primitive_root(q))
            w = lifted_root(pow(g,orientation*((q-1)//3),q),3,q,precision)
            a,c = q**ell,1
            b = root_of(-1-pow(a,p,modulus),-1)
            check_depth(b+c,p*ell)
            check_depth(a+b+c,ell)
            for step in range(2,8):
                rows = (b-w*c,w*c-w*w*a,w*w*a-b)
                assert all(val%q for val in rows)
                denominator = pow(rows[1],-1,modulus)
                delta = w if p%3 == 1 else w*w%modulus
                a = root_of(rows[0]*denominator,delta)
                b = 1
                c = root_of(rows[2]*denominator,delta*delta)
                assert (pow(a,p,modulus)+1+pow(c,p,modulus))%modulus == 0
                check_depth(a-delta,ell*order**(step-2))
                w = delta*delta%modulus
                checked += 1
    return checked


def reverse_projection_checks():
    """Verify the central linear factor and the three collinear Kummer-orbit directions."""
    from math import comb
    from verify_eisenstein_fermat_successor import ONE, OMEGA, OMEGA2, plus, power, times
    checked = 0
    for p,q in ((11,67),(13,79),(17,103),(19,229),(37,223)):
        for w in (OMEGA,OMEGA2):
            center = (times(w,w),w,ONE)
            for direction in ((ONE,OMEGA,ONE),((2,1),(-3,2),ONE)):
                coefficients = []
                for j in range(p+1):
                    value = (0,0)
                    for c,d in zip(center,direction):
                        value = plus(value,times(power(c,p-j),power(d,j)))
                    coefficients.append(times((comb(p,j),0),value))
                assert coefficients[0] == (0,0) and any(z != (0,0) for z in coefficients[1:])
                for t in (1,2,3):
                    direct = (0,0)
                    quotient = (0,0)
                    for c,d in zip(center,direction):
                        direct = plus(direct,power(plus(c,times((t,0),d)),p))
                    for z in reversed(coefficients[1:]):
                        quotient = plus(z,times((t,0),quotient))
                    assert direct == times((t,0),quotient)
                checked += 1
        xi = pow(int(primitive_root(q)),(q-1)//p,q)
        matches = []
        for i,j in [(0,1)]+[(1,k) for k in range(p)]:
            points = [(pow(xi,i*k,q),pow(xi,j*k,q)) for k in range(p)]
            first,second = points[:2]
            dx,dy = second[0]-first[0],second[1]-first[1]
            on_line = all(((x-first[0])*dy-(y-first[1])*dx)%q == 0 for x,y in points)
            if on_line:
                matches.append((i,j))
            checked += 1
        assert set(matches) == {(0,1),(1,0),(1,1)}
    return checked


def local_coefficients():
    from sympy import cancel, diff, fraction, invert, rem
    x,w = symbols('x w')
    phi = w*w+w+1
    derivative = x/(1+x)
    rows = {}
    def evaluate(arg):
        numerator, denominator = fraction(cancel(derivative.subs(x,arg)))
        return rem(numerator*invert(denominator,phi,w),phi,w).expand()
    for k in range(1,6):
        rows[k] = [evaluate(w*w), evaluate(w), evaluate(-w)-evaluate(-w*w)]
        derivative = cancel(x*diff(derivative,x))
    d = 1+2*w
    expected = {2: (1,1,0), 3: (d,-d,2*d/9), 5: (-11*d,11*d,-2*d/3)}
    for k, values in expected.items():
        assert all((value-want).expand() == 0 for value,want in zip(rows[k],values))
    return rows


def local_powers_and_factors():
    from verify_eisenstein_fermat_successor import (
        ONE, OMEGA, OMEGA2, conj, minus, mod, norm, plus, power, times)
    checked = 0
    for p in (11,13,17,19):
        for t in (1,2,3):
            n = p**t
            for h in (1,2,4):
                for direction in (ONE,OMEGA,(1,2),(2,-1)):
                    v = (2,1)
                    x = plus(v,times((p**h,0),direction))
                    precision = p**(h+t+1)
                    difference = mod(minus(power(x,n,precision),power(v,n,precision)),precision)
                    assert gcd(precision,gcd(*difference)) == p**(h+t)
                    checked += 1
    for t,p in ((1,11),(2,11),(1,13)):
        for u,v in (((2,1),(1,0)),((3,1),(-1,1)),((1,2),(2,-1))):
            n = p**t
            delta = OMEGA2 if n%3 == 1 else OMEGA
            assert power(delta,n) == OMEGA2
            ub,vc = power(u,n),power(v,n)
            assert minus(power(times(delta,u),n),vc) == minus(times(OMEGA2,ub),vc)
            partials = [norm(plus(power(u,p**j),power(v,p**j))) for j in range(t+1)]
            assert all(small > 0 and large%small == 0 for small,large in zip(partials,partials[1:]))
            layers = [partials[0]] + [large//small for small,large in zip(partials,partials[1:])]
            assert prod(layers) == norm(plus(ub,vc))
            for i,factor in enumerate(layers):
                for earlier in layers[:i]:
                    # Unrelated Eisenstein inputs can use both orientations over one prime.
                    # The congruence stays exact at either oriented prime.
                    for q in factorint(gcd(factor,earlier)):
                        if q == p:
                            continue
                        z = times(u,conj(v))
                        assert norm(z)%q != 0
                        assert q % 3 == 1
            checked += 1
    return checked


def ray_precision():
    """Compute the valuation of the reciprocal-polynomial difference in the pi basis."""
    X = symbols('X')
    checked = 0
    def vp(a,p):
        v = 0
        while a%p == 0:
            v += 1
            a //= p
        return v
    for p,j in ((11,1),(13,1),(11,2),(13,2)):
        pi_poly = Poly(cyclotomic_poly(p**j,1-X),X)
        e = pi_poly.degree()
        for d in (1,2,3):
            a,b,c = 1+2*p**d,3,1
            f = Poly(a+b*(1-X)+c*(1-X)**2,X)
            reverse = Poly(c+b*(1-X)+a*(1-X)**2,X)
            for m in (1,2,p,p*p):
                diff = (f**m-reverse**m).rem(pi_poly)
                value = min(e*vp(int(coef),p)+deg
                            for (deg,),coef in diff.terms() if coef)
                assert value == 1+e*(d+vp(m,p))
                checked += 1
    return checked


def weighted_artin_checks():
    """Factor norms, lift the prime orientations separately, and sum the actual exponents."""
    X = symbols('X')
    checked = 0
    for p in (5,7,11,13,17):
        phi = Poly(cyclotomic_poly(p,X),X)
        for a,b,c in ((1+p,1,1),(1-p,3,1),(2+p*p,1,2),
                      ((1+p)**2,2*(1+p),1),((2+p)**2,4*(2+p),4)):
            if (a+b+c)%p == 0:
                continue
            assert (a-c)%p == 0
            norm = abs(int(phi.resultant(Poly(a+b*X+c*X**2,X))))
            total = 0
            for q,multiplicity in factorint(norm).items():
                assert q != p
                if (q-1)%p:
                    # A rational quadratic can select a conjugate degree-two pair.
                    assert (q+1)%p == 0 and multiplicity%2 == 0
                    continue
                generator = int(primitive_root(q))
                xi = pow(generator,(q-1)//p,q)
                value = pow(p,(q-1)//p,q)
                counts = 0
                for j in range(1,p):
                    root = pow(xi,j,q)
                    if (a+b*root+c*root*root)%q:
                        continue
                    lift = lifted_root(root,p,q,multiplicity+1)
                    at_root = a+b*lift+c*lift*lift
                    order = 0
                    while at_root%q == 0:
                        at_root //= q
                        order += 1
                    counts += order
                    log = next(k for k in range(p) if pow(root,k,q)==value)
                    total += order*log
                assert counts == multiplicity
            assert total%p == -((a-c)//p)*pow(a+b+c,-1,p)%p
            checked += 1
    # A second cyclotomic layer is transferred to K_1 before evaluating the base-p symbol.
    for p,u,v in ((5,6,1),(7,8,1)):
        n = p*p
        factor = (u**n+v**n)//(u**p+v**p)
        total = 0
        for q,l in factorint(factor).items():
            assert (q-1)%n == 0
            root = pow(-u*pow(v,-1,q),p,q)
            c_q = next(k for k in range(p) if pow(root,k,q)==pow(p,(q-1)//p,q))
            total += 2*l*c_q
        assert total%p == 0
        checked += 1
    return checked


def projected_tower_digits():
    """Project the whole local logarithm modulo p in the group algebra at each depth."""
    from verify_eisenstein_fermat_successor import ONE, OMEGA, norm, plus, power
    x = symbols('x')
    checked = 0
    for p in (11,13,17):
        X = Poly(x,x,modulus=p)
        phi = Poly(cyclotomic_poly(p,x),x,modulus=p)
        monomials = [(X**i).rem(phi) for i in range(p)]
        for depth,j in product((1,2,3),(1,2)):
            r = p**(j-1)
            u = plus(OMEGA,(p**depth,0))
            ur = power(u,r)
            a,b,c = norm(ur),2*ur[0]-ur[1],1
            dj = depth+j-1
            digit,rem = divmod(a-c,p**dj)
            assert rem == 0 and digit%p and norm(plus(ur,ONE)) == a+b+c
            projected = Poly(0,x,modulus=p)
            gauss = Poly(0,x,modulus=p)
            for i in range(1,p):
                weight = pow(i*(p-1),-1,p)
                second = monomials[2*i%p]
                denominator = c+b*monomials[i]+a*second
                summand = (1-second)*denominator.invert(phi)
                projected += weight*digit*summand.rem(phi)
                gauss += weight*monomials[-i%p]
            assert projected == 2*digit*pow(a+b+c,-1,p)*gauss and gauss
            checked += 1
    return checked


@cache
def prime_divisors(n):
    try:
        from flint import fmpz
        factors = [(int(q),int(e)) for q,e in fmpz(n).factor()]
    except ImportError:
        factors = list(factorint(n).items())
    assert prod(q**e for q,e in factors) == n
    assert all(proved_prime(q) for q,e in factors)
    return tuple(q for q,e in factors)


@cache
def proved_prime(q):
    if q == 2:
        return True
    # Lucas certificate with a complete, recursively certified factorization of q-1.
    if q < 2 or not isprime(q):
        return False
    divisors = prime_divisors(q-1)
    g = int(primitive_root(q))
    return (pow(g,q-1,q) == 1
            and all(gcd(pow(g,(q-1)//r,q)-1,q) == 1 for r in divisors))


def axis_norm_candidates(m):
    """Take norms of the three unweighted equations at all pairs of m-th roots."""
    x = symbols('x')
    phi = Poly(cyclotomic_poly(m,x),x)
    powers = [Poly(1,x)]
    for _ in range(1,m):
        powers.append((powers[-1]*Poly(x,x)).rem(phi))
    result = [set(),set(),set()]
    c = m//3
    stabilizer = [k for k in range(1,m,3) if gcd(k,m) == 1]
    visited = set()
    for i,j in product(range(m), repeat=2):
        if i in (0,m//2,c,2*c) or (i,j) in visited:
            continue
        visited.update((k*i % m,k*j % m) for k in stabilizer)
        z,w,zw = powers[i],powers[j],powers[(i+j)%m]
        equations = (
            zw+2*w-2*z-1,
            zw-powers[(j+c)%m]-2*z-1,
            zw-powers[(j+c)%m]+powers[(i+c)%m]+2*powers[c],
        )
        for candidates, equation in zip(result,equations):
            norm = abs(int(phi.resultant(equation)))
            assert norm
            for q in prime_divisors(norm):
                p, remainder = divmod(q-1,m)
                if not remainder and p >= 11 and isprime(p):
                    assert proved_prime(p)
                    candidates.add((p,q))
    return result


def allowed_marks(p,q,kind,orientation=1):
    """Enumerate the m possible norm residues and test both original side weights."""
    m = (q-1)//p
    g = int(primitive_root(q))
    omega = pow(g,orientation*((q-1)//3),q)
    gamma = [p if kind == i else 1 for i in range(3)]
    inv = lambda y: pow(y,-1,q)
    def permitted(eta):
        units = (gamma[1]*inv(gamma[0])*(1+omega*omega*eta),
                 gamma[2]*inv(gamma[0])*(1+omega*eta),
                 (eta-omega*omega)*inv((eta-omega)%q))
        return all(pow(value,m,q) == 1 for value in units)
    marks = set()
    zeta = pow(g,p,q)
    for i in range(m):
        z = pow(zeta,i,q)
        if z == omega:
            continue
        eta = omega*(z-omega*omega)*inv((z-omega)%q)%q
        if eta != 1 and pow(eta,p,q) == 1 and permitted(eta):
            marks.add(eta)
    if p < 5000:
        xi = pow(g,m,q)
        direct = [pow(xi,j,q) for j in range(1,p)]
        assert {eta for eta in direct if permitted(eta)} == marks
    return marks


def main():
    print('marked identities at full precision:', marked_identities())
    endpoint_lifts()
    print('endpoint model lifted at multiplicities 1, 2, 5')
    print('successor branch distances at finite precision:',successor_distances())
    print('central fiber and orbit checks:',reverse_projection_checks())
    print('logarithmic derivatives in degrees 2,3,5:', local_coefficients())
    print('power-depth and norm-factor checks:', local_powers_and_factors())
    print('reciprocal-polynomial ray depths:',ray_precision())
    print('weighted Artin sums from norm factorizations:',weighted_artin_checks())
    print('fixed-tower leading digits from full local projection:',projected_tower_digits())
    # Kinds: no exceptional coordinate, or exceptional a, b, c, respectively.
    for m in range(6,163,6):
        a,b,c = axis_norm_candidates(m)
        actual = []
        for kind, candidates in ((None,b & c),(0,a),(1,c),(2,b)):
            for p,q in sorted(candidates):
                marks = set().union(*(allowed_marks(p,q,kind,d) for d in (1,2)))
                if marks:
                    actual.append((kind,p,q,len(marks)))
        expected = [(1,11,1783,1),(2,11,1783,1)] if m == 162 else []
        assert actual == expected
        print(f'm={m}: norm candidates {len(a),len(b),len(c)}; passing {actual}',flush=True)


if __name__ == '__main__':
    main()

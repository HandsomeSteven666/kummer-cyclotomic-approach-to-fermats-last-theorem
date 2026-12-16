"""Check the six integral identities and the local Frobenius on their roots."""

from itertools import permutations
from math import prod

import sympy as sp


def forms(coords):
    q, l = [], []
    for i, z in enumerate(coords):
        x, y = coords[(i+1) % 3], coords[(i+2) % 3]
        q.append(x*x+x*y+y*y)
        l.append(z*z-x*y)
    return q, l


def check_identities():
    z = sp.symbols("a b c")
    q, l = forms(z)
    s, n = sum(z), sum(x*x for x in z)
    middle = z[0]*z[1]+z[1]*z[2]+z[2]*z[0]
    assert sp.expand(prod(q)+prod(l)-n*middle**2) == 0
    for i, j, k in permutations(range(3)):
        assert sp.expand(q[i]+l[i]-n) == 0
        assert sp.expand(q[i]-l[j]-s*z[k]) == 0
        assert sp.expand(q[i]*q[j]-l[i]*l[j]-s*z[k]*n) == 0


def lift_power(target, exponent, residue, prime, precision):
    derivative = exponent*pow(residue,exponent-1,prime) % prime
    inverse = pow(derivative,-1,prime)
    assert pow(residue,exponent,prime) == target % prime
    for j in range(1,precision):
        modulus = prime**(j+1)
        residue = (residue-(pow(residue,exponent,modulus)-target)*inverse) % modulus
    assert pow(residue,exponent,modulus) == target % modulus
    return residue


def check_local(p, d):
    m = p**d
    step = p**(d+1)
    prime = int(next(q for q in range(2*step+1,500*step+1,2*step) if sp.isprime(q)))
    s = 0
    while (prime-1) % p**(s+1) == 0:
        s += 1
    generator = int(sp.primitive_root(prime))
    eta = pow(generator,(prime-1)//p,prime)
    xi = pow(generator,(prime-1)//m,prime)
    precision = 2*p+2
    modulus = prime**precision
    a, c = 1, prime**2
    b = lift_power(-1-c**p,p,-eta % prime,prime,precision)
    q, l = forms((a,b,c))
    y_a = lift_power(l[0],m,1,prime,precision)
    y_b = lift_power(l[1],m,pow(generator,2*((prime-1)//(p*m)),prime),prime,precision)
    rows = []
    for first, second in ((1,1),(1,2),(2,1),(p,1)):
        x_a = lift_power(q[0],m,(y_b*pow(xi,first,prime)) % prime,prime,precision)
        x_b = lift_power(q[1],m,(y_a*pow(xi,second,prime)) % prime,prime,precision)
        assert (pow(x_a,m,modulus)-pow(y_b,m,modulus)-(a+b+c)*c) % modulus == 0
        assert (pow(x_b,m,modulus)-pow(y_a,m,modulus)-(a+b+c)*c) % modulus == 0
        u,w = x_a*pow(y_b,-1,modulus) % modulus,x_b*pow(y_a,-1,modulus) % modulus
        for n in (s,s+1,s+2):
            f = p**(n-s)
            # Precision n+d determines the quotient exponent modulo m.
            power = (pow(prime,f,p**(n+d))-1) // p**n
            assert power % p and sp.n_order(prime,p**n) == f
            assert (pow(u,power,prime),pow(w,power,prime)) == (
                pow(xi,(first*power) % m,prime),pow(xi,(second*power) % m,prime))
        rows.append((first,second))
    assert (rows[0][0]*rows[1][1]-rows[0][1]*rows[1][0]) % p
    return len(rows)*3


def check_angular(p, d):
    m = p**d
    step = 6*p*m
    ell = next(q for q in range(step+1, 500*step+1, step) if sp.isprime(q))
    generator = int(sp.primitive_root(ell))
    rho0 = pow(generator, (ell-1)//3, ell)
    xi = pow(generator, (ell-1)//m, ell)
    eta = pow(generator, (ell-1)//p, ell)
    precision = 2*p+2
    modulus = ell**precision
    rho = lift_power(1, 3, rho0, ell, precision)
    rhobar = pow(rho, 2, modulus)
    a, c = 1, ell**2
    b = lift_power(-1-c**p, p, -eta % ell, ell, precision)
    first = -pow(generator, (ell-1)//(p*m), ell)
    for h in (1, 2, p):
        aa = lift_power(b-rho*c, m, first*pow(xi,h,ell) % ell, ell, precision)
        abar = lift_power(b-rhobar*c, m, first % ell, ell, precision)
        bb = lift_power(a-rhobar*c, m, 1, ell, precision)
        bbar = lift_power(a-rho*c, m, 1, ell, precision)
        angular = aa*bbar*pow(abar*bb,-1,modulus) % modulus
        den = (b-rhobar*c)*(a-rhobar*c)
        assert ((pow(angular,m,modulus)-1)*den-(rhobar-rho)*c*(a+b+c)) % modulus == 0
        assert angular % ell == pow(xi,h,ell)
    return 3


def check_shifted_moments(p):
    from math import comb

    step = 6*p
    ell = next(q for q in range(step+1, 500*step+1, step) if sp.isprime(q))
    generator = int(sp.primitive_root(ell))
    rho = pow(generator, (ell-1)//3, ell)
    xi = pow(generator, (ell-1)//p, ell)
    logs = {pow(xi,j,ell):j for j in range(p)}
    def residue_log(x):
        return logs[pow(x % ell,(ell-1)//p,ell)]

    values = [pow(xi,j,ell) for j in range(p)]
    angular = [(residue_log(1+rho*x)-residue_log(1+rho*rho*x)) % p for x in values]
    moments = [sum(pow(j,s,p)*value for j,value in enumerate(angular)) % p for s in range(53)]
    assert all(m == 0 for m in moments[::2])
    for s in range(1,52,2):
        unit = sum(pow(j,s,p)*residue_log(1-rho*values[j]) for j in range(1,p)) % p
        assert (moments[s]-2*(-1-pow(2,-s,p))*unit) % p == 0
    for r in (1,2,p-1):
        for b in range(2,53,2):
            shifted = sum(pow(j+r,b,p)*value for j,value in enumerate(angular)) % p
            lower = sum(comb(b,s)*pow(r,b-s,p)*moments[s] for s in range(1,b-1,2))
            assert (shifted-lower-b*r*moments[b-1]) % p == 0
            assert b*r % p
    return 26*3


def check_all_coordinate_places(p):
    step = 6*p*p
    ell = next(q for q in range(step+1, 500*step+1, step) if sp.isprime(q))
    generator = int(sp.primitive_root(ell))
    xi = pow(generator, (ell-1)//p, ell)
    logs = {pow(xi,j,ell):j for j in range(p)}
    def score(n):
        return logs[pow(n % ell, (ell-1)//p, ell)]

    precision = 2*p+2
    modulus = ell**precision
    a, c = 1, ell**2
    b = lift_power(-1-c**p, p, -xi % ell, ell, precision)
    v = logs[b*b % ell]
    V = (a**(2*p) - pow(b*c,p,modulus)) % modulus
    f = [-score(p)] + [score(1-pow(xi,j,ell)) for j in range(1,p)]
    assert sum(f) % p == 0
    def local_unit_score(n, expected):
        assert n % ell**expected == 0
        return score(n//ell**expected)

    readings = []
    for u in range(p):
        r = lift_power(V, p, pow(xi,u,ell), ell, precision)
        obs = (local_unit_score((r-a*a) % modulus, 2*p if u==0 else 0)
               -local_unit_score((r-b*b) % modulus, 2*p if u==v else 0)) % p
        assert obs == (f[u]-f[(u-v) % p]) % p
        readings.append(obs)
    moments = [sum(pow(j,m,p)*x for j,x in enumerate(f)) % p for m in range(p)]
    first = next((m for m,x in enumerate(moments) if x), p)
    # Test the reflected Fermat quotient at the two places where its raw residue is singular.
    rlabel = logs[-a*pow(b,-1,ell) % ell]
    root_of_unity = lift_power(1, p, xi, ell, precision)
    delta = []
    for h in range(p):
        zeta_h = pow(root_of_unity,h,modulus)
        num = (a+zeta_h*b) % modulus
        den = (zeta_h*a+b) % modulus
        val = (local_unit_score(num,2*p if h==rlabel else 0)
               -local_unit_score(den,2*p if h==(-rlabel) % p else 0)) % p
        assert val == (f[(h-rlabel) % p]-f[(h+rlabel) % p]) % p
        delta.append(val)
    if first <= p-3:
        lhs = sum(pow(h,first+1,p)*val for h,val in enumerate(delta)) % p
        assert lhs == 2*(first+1)*rlabel*moments[first] % p != 0
    from sympy.polys.matrices import DomainMatrix
    matrix = [[readings[(i-j) % p] for j in range(p)] for i in range(p)]
    rank = DomainMatrix.from_list(matrix, sp.GF(p)).rank()
    assert rank == max(0,p-first-1)
    return p


if __name__ == "__main__":
    check_identities()
    count = sum(check_local(p,d) for p in (5,7,11) for d in (1,2))
    angular = sum(check_angular(p,d) for p in (5,7,11) for d in (1,2))
    rows = sum(check_shifted_moments(p) for p in (59,61,67))
    places = sum(check_all_coordinate_places(p) for p in (5,7,11,13))
    print(f"Six integral forms, {count} Frobenius evaluations, {angular} oriented local roots, "
          f"{rows} translated moment rows and {places} radical-field coordinate places verified.")

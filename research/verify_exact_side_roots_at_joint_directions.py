"""Construct one primitive integer triple realizing three prescribed tame jets."""

from math import gcd

from flint import fmpz
from mpmath import mp
from sympy.ntheory.modular import crt


P, H = 17, 3
D = P**(P*H-1)
# direction, prime, primitive root, choice of z, second-layer exponent
MARKS = [(8, 17341, 6, 3, 119), (4, 299983, 3, 4, 85),
         (12, 655453, 5, 6, 272)]


def p_root(x, q):
    """Extract one p-th root in F_q, factoring only the p-part of q-1."""
    m = q-1
    while m % P == 0:
        m //= P
    order = (q-1)//m
    root = pow(x, pow(P, -1, m), q)
    if pow(root, P, q) == x % q:
        return root
    assert order > 1 and pow(x, (q-1)//P, q) == 1
    for n in range(2, q):
        generator = pow(n, m, q)
        if pow(generator, order//P, q) != 1:
            break
    correction = x*pow(root, -P, q) % q
    for k in range(order//P):
        if pow(generator, P*k, q) == correction:
            return root*pow(generator, k, q) % q
    raise AssertionError("missing p-th root")


def lift_tame_root(x, root, q):
    return (root + q*((x-pow(root, P, q*q))//q)
            * pow(P*pow(root, P-1, q), -1, q)) % (q*q)


def tame_jet(t, q, g, j, digit):
    assert fmpz(q).is_prime() and q % (3*P**2) == 1
    eta = pow(g, (q-1)//P**2, q)
    assert pow(eta, P, q) != 1 and pow(eta, P*P, q) == 1
    z, rho = pow(eta, P*j, q), pow(g, (q-1)//3, q)
    assert rho != 1 and pow(rho, 3, q) == 1
    # The integer finite-layer formula in the weight-one tower.
    unit = 1
    for i in range(P):
        term = 1
        for k in range(1, P):
            power = pow(k, P, P*P)*pow(1+P, i, P*P) % (P*P)
            term = term*(1-pow(eta, power, q)) % q
        unit = unit*pow(term, pow(1+P, P-1-i, P*P), q) % q
    assert digit % P == 0 and 0 < digit < P*P
    assert pow(unit, (q-1)//(P*P), q) == pow(eta, digit, q)
    b0 = rho*pow(z, t, q) % q
    a0 = b0*rho*z % q
    b = (pow(b0, q, q*q)+q) % (q*q)
    a = lift_tame_root(-1-pow(b, P, q*q), a0, q)
    scale = D*pow(a+b, -1, q*q) % (q*q)
    a, b, c = (a*scale) % (q*q), (b*scale) % (q*q), scale
    assert (a+b-D) % (q*q) == 0
    assert (pow(a,P,q*q)+pow(b,P,q*q)+pow(c,P,q*q)) % (q*q) == 0
    return tuple(lift_tame_root(x, p_root(x, q), q) for x in (a+c, b+c))


def wild_root(x, exponent, p=P):
    root = x % p
    for n in range(1, exponent):
        root = next(root + k*p**n for k in range(p)
                    if pow(root+k*p**n, p, p**(n+2)) == x % p**(n+2))
    return root


def central_quadratic_digit():
    count = 0
    for p in (11, 13, 17, 19, 37):
        for h in (3, 4, 5):
            n = p**(h-1)
            precision = 3*h+1
            modulus = p**precision
            delta = p**(p*h-1)
            for base in (1, 2, -3):
                a = base**p
                b = delta-a
                # This is the exact numerator of (Z/N)^p, before any reduction.
                quotient = (a**p+b**p)//(p**(p*h))
                Z = p**h*wild_root(quotient, precision, p)
                assert (a**p+b**p-Z**p) % modulus == 0
                m = wild_root(a-Z, precision, p)
                B = wild_root(Z-b, precision, p)
                assert (B-m) % n == 0
                k = (B-m)//n
                assert (k-2) % (n*n) == 0
                assert 3*((k-2)//(n*n))*m*m % p == 1
                count += 1
    print("central quadratic digits:", count)


def real_cusp_bounds():
    with mp.workdps(250):
        count = 0
        for p in (11, 13, 17, 37):
            for denominator in (2, 3, 7, 10, 100, 1000):
                x = mp.mpf(1)/denominator
                inverse = mp.mpf(1)/p
                delta = -mp.expm1(mp.log1p(-x**p)*inverse)
                y = 1-delta
                value = (p**(1-inverse)*((y+x)**inverse-(1-x)**inverse)
                         /delta**inverse)
                assert 0 < value-2 < 8*x*x/9
                if denominator == 1000:
                    limit = mp.mpf((p-1)*(2*p-1))/(3*p*p)
                    assert abs((value-2)/(x*x)-limit) < x*x
                count += 1
        print("real cusp bounds:", count)


def prime_in_class(moduli, residues, predicate):
    x, step = (int(i) for i in crt(moduli, residues))
    assert gcd(x, step) == 1
    while not (fmpz(x).is_prime() and predicate(x)):
        x += step
    return x


def main():
    central_quadratic_digit()
    real_cusp_bounds()
    jets = [tame_jet(*mark) for mark in MARKS]
    moduli = [q*q for _, q, _, _, _ in MARKS] + [P**7]
    jets.append((wild_root(1-P**H, 7), wild_root(-1-P**H, 7)))
    m = prime_in_class(moduli+[4], [x for x, _ in jets]+[(D+2) % 4],
                       lambda x: pow(P, (x-1)//P, x) == 1)
    residue = p_root(-D % m, m)
    mod_r = moduli + [m, 2]
    residues = [y*pow(-2, -1, n) % n for (_, y), n in zip(jets, moduli)]
    r = prime_in_class(mod_r, residues+[residue*pow(-2, -1, m) % m, 1],
                       lambda x: gcd(x, m**P-D) == 1 and x != m)
    v = -2*r
    a, b, c = (D+m**P-v**P)//2, (D-m**P+v**P)//2, (m**P+v**P-D)//2
    assert all(gcd(x,y) == 1 for x,y in [(a,b),(b,c),(c,a)])
    assert (a+c,b+c,P*(a+b)) == (m**P,v**P,(P**H)**P)
    assert b % m == 0 and a % 2 == 0 and c % (P**H) == 0 and c % (P**(H+1))
    assert r > 1 and a % r != 0  # The missing odd-prime divisibility.
    for (t, q, g, j, _), (m0, v0) in zip(MARKS, jets):
        assert (m-m0) % (q*q) == (v-v0) % (q*q) == 0
        rho, z = pow(g,(q-1)//3,q), pow(g,(q-1)//P*j,q)
        assert all((x-y*rho*pow(z,k,q)) % q == 0
                   for x,y,k in [(a,b,1),(b,c,t),(c,a,-1-t)])
        A, B, C = (pow(x,P,q*q) for x in (a,b,c))
        assert (A+B+C) % (q*q) == 0
        vals = [(x*x+x*y+y*y) % (q*q) for x,y in [(A,B),(B,C),(C,A)]]
        assert len(set(vals)) == 1 and vals[0] % q == 0 and vals[0] != 0
        print("direction, prime, common V/q mod q:", t, q, vals[0]//q)
    assert sum(pow(x,P,P**7) for x in (a,b,c)) % P**7 == 0
    print("m and r:", m, r)


if __name__ == "__main__":
    main()

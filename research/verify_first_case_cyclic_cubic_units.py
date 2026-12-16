"""Verify the cubic trace reconstruction, logarithmic ranks, and a split class-field example."""

import numpy as np
from flint import fmpz, fmpz_poly
from math import gcd, prod
from sympy import Poly, Symbol, discriminant, isprime, primerange


def orbit(x, modulus):
    y = pow(1-x, -1, modulus)
    return x, y, 1-pow(x, -1, modulus)


def trace(x, modulus):
    return sum(orbit(x, modulus)) % modulus


def lift_root(t, m, p, depth):
    modulus = p
    x = t
    for _ in range(1, depth):
        value = x**3 - m*x*x + (m-3)*x + 1
        derivative = 3*x*x-2*m*x+m-3
        assert value % modulus == 0
        x += modulus*(-(value//modulus)*pow(derivative, -1, p) % p)
        modulus *= p
    return x


def check_traces():
    checked = positive = transverse = 0
    for p in primerange(5, 165):
        for t in range(2, p):
            if (t*t-t+1) % p == 0:
                continue
            # Each residue has p distinct trace lifts to the next digit.
            for depth in (2, 3, 4, 5):
                modulus = p**depth
                unit = pow(t, p**(depth-1), modulus)
                complement = pow(1-t, p**(depth-1), modulus)
                m = trace(unit, modulus)
                assert trace(pow(unit,-1,modulus),modulus) == (3-m) % modulus
                expected = (unit+complement-1) % modulus == 0
                representatives = range(p) if depth == 2 else (0,1,p-1)
                for offset in representatives:
                    chosen = m+offset*(modulus//p)
                    x = lift_root(t, chosen, p, depth)
                    roots = orbit(x,modulus)
                    local = all(pow(z,p-1,modulus) == 1 for z in roots)
                    assert local == (expected and offset == 0)
                    checked += 1
                if expected:
                    positive += 1
                    for s in range(1,depth):
                        x = lift_root(t, m+p**s, p, s+1)
                        roots = orbit(x,p**(s+1))
                        # The logarithm and the (p-1)-st power have the
                        # same first digit after division by p-1.
                        digits = [((pow(z,p-1,p**(s+1))-1)//p**s) % p for z in roots]
                        diff = ((x-unit)//p**s) % p
                        assert diff
                        inv = pow(diff*(p-1),-1,p)
                        a,b,c = [d*inv % p for d in digits]
                        assert (a*t-1) % p == (b*(1-t)-1) % p == 0
                        assert (c*t*(1-t)+1) % p == 0
                        assert (a*c-b*b) % p
                        transverse += 1
    return checked, positive, transverse


def check_example():
    p, m = 79, -293
    assert trace(pow(12,p,p*p),p*p) == m % (p*p)
    assert all(pow(z,p-1,p*p) == 1 for z in orbit(lift_root(12,m,p,2),p*p))
    assert (pow(12,p*p,p**3)+pow(-11,p*p,p**3)-1) % p**3
    x = Symbol("x")
    polynomial = x**3-m*x*x+(m-3)*x+1
    conductor = 7*12391
    assert discriminant(polynomial,x) == conductor**2
    assert isprime(7) and isprime(12391) and isprime(317)
    for prime in (7,12391):
        center = m*pow(3,-1,prime) % prime
        assert Poly(polynomial-(x-center)**3,x,modulus=prime).is_zero
    assert all(int(polynomial.subs(x,i)) % 5 for i in range(5))
    roots = [z % 317 for z in orbit(13,317)]
    assert roots == [13,132,196]
    powers = {pow(16,i,317): i for i in range(p)}
    assert len(powers) == p and all(int(polynomial.subs(x,i)) % 317 == 0 for i in roots)
    row = [powers[pow(z,4,317)] for z in roots]
    assert row == [70,65,23] and (row[0]*row[2]-row[1]**2) % p

    logs = []
    for prime, generator in ((7,3),(12391,26)):
        values = np.full(prime,-1,dtype=np.int64)
        z = 1
        for i in range(prime-1):
            assert values[z] == -1
            values[z] = i % 3
            z = z*generator % prime
        logs.append(values)
    assert [table[5] for table in logs] == [2,1]
    inverse = np.array([0]+[pow(i,-1,p) for i in range(1,p)])
    expected = {2:[[8,8,8],[75,24,4]], 3:[[5,5,5],[60,11,23]]}
    modulus = conductor*p
    for c, answer in expected.items():
        sums = np.zeros((2,3),dtype=np.int64)
        for start in range(1,modulus,200000):
            a = np.arange(start,min(start+200000,modulus),dtype=np.int64)
            a = a[(a%7!=0) & (a%12391!=0) & (a%p!=0)]
            weight = (c*a//modulus)*inverse[a%p]
            for line, sign in enumerate((-1,1)):
                labels = (logs[0][a%7]+sign*logs[1][a%12391]) % 3
                for label in range(3):
                    sums[line,label] += weight[labels == label].sum()
        assert (sums % p).tolist() == answer


def norm_polynomials(p):
    m = fmpz_poly([0,1])
    one = (m**0,0*m,0*m)
    x = (0*m,m**0,0*m)

    def multiply(a,b):
        out = [0*m for _ in range(5)]
        for i in range(3):
            for j in range(3):
                out[i+j] += a[i]*b[j]
        for i in (4,3):
            out[i-1] += m*out[i]
            out[i-2] += (3-m)*out[i]
            out[i-3] -= out[i]
        return tuple(out[:3])

    def norm(a):
        b = multiply(a,x)
        c = multiply(b,x)
        return (a[0]*(b[1]*c[2]-b[2]*c[1])
                +a[1]*(b[2]*c[0]-b[0]*c[2])
                +a[2]*(b[0]*c[1]-b[1]*c[0]))

    ap = bp = one
    for _ in range(p):
        ap = multiply(ap,x)
        bp = multiply(bp,(m**0,-m**0,0*m))
    s_element = [o-a-b for o,a,b in zip(one,ap,bp)]
    assert all(not (int(c) % p) for poly in s_element for c in poly.coeffs())
    snorm = norm([poly//p for poly in s_element])
    qnorm = norm([a+b-ab for a,b,ab in zip(ap,bp,multiply(ap,bp))])
    delta = m*m-3*m+9
    es = 2 if p%3 == 1 else 1

    def cube_part(poly, exponent):
        quotient,remainder = divmod(poly,delta**exponent)
        assert not remainder and quotient.gcd(delta) == 1
        unit, factors = quotient.factor_squarefree()
        assert unit == 1
        result = m**0
        for factor, multiplicity in factors:
            assert multiplicity % 3 == 0
            result *= factor**(multiplicity//3)
        assert result**3 == quotient
        return result

    sa = cube_part(snorm,es)
    qb = cube_part(qnorm,3-es)
    assert sa.degree() == (p-3-2*es)//3 and qb.degree() == (2*p-2*(3-es))//3
    assert sa.gcd(qb) == 1
    power_sums = [3*m**0,m,m*m-2*(m-3)]
    for _ in range(3,p+1):
        power_sums.append(m*power_sums[-1]-(m-3)*power_sums[-2]-power_sums[-3])
    trace_p = power_sums[-1]
    assert p*delta*sa*qb == trace_p+trace_p(3-m)-3
    return sa,qb


def integral_checks():
    checked = 0
    for a in range(1,16):
        for b in range(1,a+1):
            if gcd(a,b) != 1:
                continue
            for c in range(-20,-1):
                if any(gcd(i,c) != 1 for i in (a,b)) or a+b+c == 0:
                    continue
                s,q = a+b+c,a*b+b*c+c*a
                if not q:
                    continue
                d = gcd(s,q)
                # (6) uses gcd of the three midpoint factors. Test precisely
                # that hypothesis here on small integer triples.
                if gcd(a*a-b*c,b*b-a*c,c*c-a*b) != d:
                    continue
                for m in (-9,0,2,5):
                    def evaluate(i,j):
                        return i**3-j**3+(3-m)*i*i*j-m*i*j*j
                    values = [evaluate(a,b),evaluate(b,c),evaluate(c,a)]
                    invariant = b*b*c+c*c*a+a*a*b+m*a*b*c
                    assert gcd(*values) == gcd(values[0],d*invariant)
                    checked += 1
    return checked


def valuation(n, prime):
    value = 0
    assert n
    while n % prime == 0:
        value += 1
        n //= prime
    return value


def contact_checks():
    checked = 0
    for p in (5,7,11,13,17,19,23,29,31,41,43,97):
        for prime in (3,7,13,19):
            if prime == p:
                continue
            modulus = prime**14
            if prime == 3:
                roots = (1,)
            else:
                roots = [pow(a,prime**13,modulus) for a in range(2,prime)
                         if (a*a+a+1) % prime == 0]
            for root in roots:
                for h in (1,2,3,4):
                    ratio = (root+prime**h) % modulus
                    for n in (p,-p):
                        value = (1+pow(ratio,n,modulus)-pow(1+ratio,n,modulus)) % modulus
                        if prime == 3:
                            expected = 1+valuation(n-1,prime)
                        elif n%3 == 1:
                            expected = 2*h+valuation(n-1,prime)
                        else:
                            expected = h
                        assert value and valuation(value,prime) == expected
                        checked += 1
    return checked


def collision_checks():
    total = 0
    survivors = {}
    witnesses = {59:(20887,4,7366),101:(5630953,63,1309581)}
    for p in (37,59,67,101,103,131,149,157):
        phi = fmpz_poly.cyclotomic(p)
        cache = {}
        for j in range(2,p):
            segment = fmpz_poly([1]*j)
            resultant = abs(int(phi.resultant(segment**2-segment+1)))
            assert resultant
            if resultant not in cache:
                factors = fmpz(resultant).factor()
                assert prod(int(q)**e for q,e in factors) == resultant
                assert all(q.is_prime() for q,_ in factors)
                cache[resultant] = factors
            for q,e in cache[resultant]:
                if (q-1) % (6*p*p) == 0:
                    assert e == 1
                    survivors.setdefault(p,set()).add(int(q))
            total += 1
    assert survivors == {p:{q} for p,(q,_,_) in witnesses.items()}
    for p,(q,j,z) in witnesses.items():
        assert pow(z,p,q) == 1 and z != 1
        beta = sum(pow(z,i,q) for i in range(j)) % q
        x,y = (1-beta)*z % q,beta*pow(z,j,q) % q
        assert (beta*beta-beta+1) % q == (x+y-1) % q == 0
        assert (x*x-x+1) % q != 0
        for side,c in (("S",-y),("Q",x*pow(y,-1,q))):
            assert (1+pow(-x,p,q)+pow(c,p,q)) % q == 0
            assert all(pow(v,(q-1)//p,q) == 1 for v in (1-x,1+c,c-x))
            s,q_value = 1-x+c,-x+c-x*c
            assert (s%q == 0) == (side == "S")
            assert (q_value%q == 0) == (side == "Q")
            # Independently lift all four local branches. Start at the root
            # of the selected sum/difference, then move off by q^e and solve
            # the actual Fermat equation for the third coordinate.
            def branch(u, modulus):
                other = (1-u) % modulus
                c0 = -other if side == "S" else u*pow(other,-1,modulus)
                return 1-pow(u,p,modulus)+pow(c0,p,modulus)

            if side == "S":
                derivative = p*(pow(y,p-1,q)-pow(x,p-1,q))
            else:
                derivative = p*pow(x,p-1,q)*(pow(y,-p-1,q)-1)
            exact_x = x
            modulus = q
            for _ in range(6):
                error = branch(exact_x,modulus*q)
                assert error % modulus == 0
                exact_x -= modulus*((error//modulus)*pow(derivative,-1,q) % q)
                modulus *= q
            for e in range(1,6):
                changed = exact_x+q**e
                third = c % q
                for j0 in range(1,e+2):
                    level = q**j0
                    error = 1-pow(changed,p,level*q)+pow(third,p,level*q)
                    assert error % level == 0
                    slope = p*pow(third,p-1,q)
                    third -= level*((error//level)*pow(slope,-1,q) % q)
                quantity = 1-changed+third if side == "S" else third*(1-changed)-changed
                assert valuation(quantity,q) == e
    return total


if __name__ == "__main__":
    counts = check_traces()
    check_example()
    print("Trace lifts, positive triangles, nonzero determinants:", *counts)
    print("Verified the 79-by-79 Kummer group and both oriented Stickelberger tests.")
    for p in (5,7,11,13,17,19,23,29,31,37,43):
        s,q = norm_polynomials(p)
        if p in (11,13):
            print("Norm factors", p,s,q,"resultant",abs(int(s.resultant(q))))
    print("Exact gcd cases and local multiplicities:",integral_checks(),contact_checks())
    print("Completely factored collision resultants:", collision_checks())

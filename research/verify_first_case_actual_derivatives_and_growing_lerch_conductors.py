"""Check the derivative identity, conductor descent and all Euler-weighted twists."""
from math import gcd, lcm

from flint import nmod_poly
from sympy import divisors, factorint, isprime, mobius, n_order, primitive_root, totient
from verify_first_case_character_blocks import unit_characters


def finite_derivatives(p, n, t):
    powers = [pow(t, k, p) for k in range(p)]
    inverses = [0] + [pow(k, -1, p) for k in range(1, p)]
    scalar = pow(1-t, -1, p)
    return [scalar*sum(powers[k]*inverses[(j+n*k) % p] for k in range(p)) % p
            for j in range(n)]


def primitive_data(character, modulus):
    for f in divisors(modulus):
        values = {}
        for u, value in character.items():
            if values.setdefault(u % f, value) != value:
                break
        else:
            return f, values
    raise AssertionError(modulus)


def check_sample(p, n, d):
    t = pow(int(primitive_root(p)), (p-1)//d, p)
    omega = pow(t, pow(n, -1, d), p)
    w = finite_derivatives(p, n, t)
    v = nmod_poly([0,1], p)
    finite_log = nmod_poly([0]+[pow(i,-1,p) for i in range(1,p)], p)
    assert (finite_log - (1-v**p)*nmod_poly(w,p)) % (v**n-t) == 0
    twists = [primitive_data(psi,d) for psi in unit_characters(d,p)]
    harmonic = [0]
    for i in range(1,p):
        harmonic.append((harmonic[-1]+pow(i,-1,p)) % p)
    checks = gaps = 0
    for chi in unit_characters(n,p):
        if all(y == 1 for y in chi.values()):
            continue
        target = sum(value*pow(omega,j,p)*w[j] for j,value in chi.items()) % p
        computed = 0
        for f, psi in twists:
            if psi[-1 % f] != chi[n-1]:
                continue
            modulus = n*f
            def eta(a):
                return chi[a % n]*psi[a % f] % p
            moment = sum(eta(a)*harmonic[a*p//modulus]
                         for a in range(1,modulus) if gcd(a,modulus)==1)
            bernoulli = -eta(p)*pow(modulus,-1,p)*moment % p
            gauss = sum(pow(value,-1,p)*pow(t,(d//f)*j,p) for j,value in psi.items()) % p
            coefficient = chi[(d//f) % n]*pow((d//f)*len(psi)*psi[n%f],-1,p)*gauss
            for ell in factorint(d):
                if f % ell:
                    coefficient *= ell*pow(ell-1,-1,p)*(1-pow(eta(ell),-1,p))
            if coefficient % p == 0:
                gaps += 1
            computed += coefficient*bernoulli
        assert computed % p == target, (p,n,d,target,computed % p)
        checks += 1
    return checks, gaps


def signed_generator(base, modulus):
    if modulus == 1:
        return
    units = {a for a in range(1,modulus) if gcd(a,modulus)==1}
    powers, x = set(), 1
    while x not in powers:
        powers.add(x)
        x = x*base % modulus
    assert powers | {(-a) % modulus for a in powers} == units


def check_descent():
    count = 0
    for d,q,k in ((5,3,2),(8,3,3),(10,3,3),(12,5,5)):
        assert max(min(a,d-a) for a in range(1,d) if gcd(a,d)==1) == k
        for j in range(6):
            u = q**j
            blocks = {5:((5,u),), 8:((2,u),), 10:((2,5*u),(5,u)),
                      12:((3,4*u),(2,3*u),(2,u))}
            for base, modulus in blocks[d]:
                signed_generator(base, modulus)
                count += 1
    return count


def check_primitive_projections():
    projections = comparisons = 0
    for p, q, e in ((241,2,3),(193,2,4),(109,3,2),(541,3,3),(101,5,2)):
        n = q**e
        # All primitive additive frequencies are roots of this polynomial,
        # while its remaining coefficients may be nonzero.
        v = nmod_poly([0,1], p)
        cyclotomic = (v**n-1)//(v**(n//q)-1)
        polynomial = cyclotomic*nmod_poly(list(range(1,n//q+1)),p)
        for chi in unit_characters(n,p):
            if primitive_data(chi,n)[0] == n:
                assert sum(value*int(polynomial[j]) for j,value in chi.items()) % p == 0
                projections += 1
    for d in (2,5,6,8,10,12,16,28,35,45,70,91):
        for q in (2,3,5,7):
            c = d
            while c % q == 0:
                c //= q
            for l in factorint(c):
                power = 2 if q == 2 else q-1
                difference = l**power - 1
                s = 0
                while difference % q == 0:
                    difference //= q
                    s += 1
                e = max(s+1,3 if q == 2 else 2)
                assert n_order(l**power, q**e) == q**(e-s)
                comparisons += 1
    return projections, comparisons


def check_real_unit_probes():
    """Read primitive even conjugate-unit components at exact split primes."""
    p = 241
    tested = []
    for d, m in ((2,3),(2,5),(2,7),(5,3),(5,7),(5,9),(8,3),(8,5),
                 (10,3),(10,7),(12,5)):
        base = 2*d if d % 4 == 2 else d
        modulus = base*m
        even = [theta for theta in unit_characters(modulus,p)
                if theta[modulus-1] == 1 and primitive_data(theta,modulus)[0] == modulus]
        primitive_count = sum(int(mobius(m//f))*int(totient(f)) for f in divisors(m))
        expected = sum((primitive_count+(1 if psi[base-1]==1 else -1)*int(mobius(m)))//2
                       for psi in unit_characters(base,p) if primitive_data(psi,base)[0] == base)
        assert expected == len(even)
        remaining = list(even)
        for multiplier in range(1,100):
            if not remaining:
                break
            probe = 1+p*modulus*multiplier
            if not isprime(probe):
                continue
            gen = int(primitive_root(probe))
            zeta = pow(gen,(probe-1)//modulus,probe)
            step = pow(gen,(probe-1)//p,probe)
            logarithm = {pow(step,k,probe): k for k in range(p)}
            readings = {}
            for a in remaining[0]:
                u = (1-pow(zeta,a,probe))*(1-pow(zeta,-a,probe)) % probe
                readings[a] = logarithm[pow(u,(probe-1)//p,probe)]
            remaining = [theta for theta in remaining
                         if sum(theta[a]*value for a,value in readings.items()) % p == 0]
        assert not remaining, (modulus,len(remaining))
        tested.append((modulus,expected))
    return tested


if __name__ == "__main__":
    total = gaps = samples = 0
    for d in (3,4,5,7,8,10,12,15,16,20,24,25,27):
        for n in (5,7,8,9,12):
            if gcd(n,d) != 1:
                continue
            step = lcm(d,int(totient(d)),int(totient(n)))
            p = next(1+step*i for i in range(1,500) if 1+step*i>max(n,d,7) and isprime(1+step*i))
            count, invisible = check_sample(p,n,d)
            total += count
            gaps += invisible
            samples += 1
    print(f"{samples} derivative identities in F_p[V]/(V^n-t); {total} nontrivial character readouts; "
          f"{gaps} zero Euler coefficients; {check_descent()} signed-subgroup checks")
    print("Primitive additive/Mellin projections and local order checks:",check_primitive_projections())
    print("Primitive even unit components detected at split primes (conductor, count):",
          check_real_unit_probes())

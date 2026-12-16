"""Check the marked local phases, finite affine groups, and extra norm prime."""

from itertools import combinations
from math import gcd

from flint import fq_default_ctx
from sympy import primitive_root
from sympy.ntheory.modular import crt


KAPPA = ((-1, 0), (1, -1), (0, 1))


def valuation(x, p):
    assert x != 0
    value = 0
    while x % p == 0:
        x //= p
        value += 1
    return value


def affine_product(g, h, modulus):
    u, x, y = g
    v, a, b = h
    return (u*v % modulus, (x+u*a) % modulus, (y+u*b) % modulus)


def affine_power(g, exponent, modulus):
    if exponent < 0:
        u, x, y = g
        inv = pow(u, -1, modulus)
        g = (inv, -inv*x % modulus, -inv*y % modulus)
        exponent = -exponent
    result = (1, 0, 0)
    while exponent:
        if exponent % 2:
            result = affine_product(result, g, modulus)
        g = affine_product(g, g, modulus)
        exponent //= 2
    return result


def directly_read_phases(p, n, primes):
    local_triples = []
    for i, q in enumerate(primes):
        lam = valuation(q-1, p)
        degree = p**max(0, n+1-lam)
        field = fq_default_ctx(q, degree, "w")
        order = q**degree - 1
        if degree == 1:
            candidates = [field(int(primitive_root(q)))]
        else:
            candidates = (field.gen()+j for j in range(q))
        eta = next(u**(order//p**(n+1)) for u in candidates
                   if u**(order//p) != 1)
        assert eta**p**n != 1 and eta**p**(n+1) == 1
        zeta = eta**p**n
        cube = field(pow(int(primitive_root(q)), (q-1)//3, q))
        triple = [field.zero()] * 3
        triple[i], triple[(i+1)%3], triple[(i+2)%3] = cube**2/zeta, cube, field.one()
        assert sum((a**p for a in triple), field.zero()) == 0
        assert zeta == -(triple[(i+1)%3]+triple[(i+2)%3])/triple[i]
        residues = [int(a.polynomial()[0]) for a in triple]
        assert all(a == field(b) for a, b in zip(triple, residues))
        local_triples.append(residues)
        for j, k in enumerate(KAPPA[i]):
            ratio = triple[j]/triple[j+1]
            prime_to_p_part = ratio/zeta**k
            root = prime_to_p_part**pow(p**n, -1, 3)
            for extra in (0, 1, 3):
                lifted = root*eta**(k+p*extra)
                assert lifted**p**n == ratio
                predicted = (eta**p)**((q-1)//p*(k+p*extra))
                assert lifted**q/lifted == predicted
    triple = [int(crt(primes, values)[0]) for values in zip(*local_triples)]
    return tuple(triple)


def check_group_laws(p, primes):
    depths = [valuation(q-1, p) for q in primes]
    checks = 0
    for n in range(1, 7):
        modulus = p**n
        for seed in range(6):
            gs = []
            for i, (q, k) in enumerate(zip(primes, KAPPA)):
                a, b = (k[0]+p*seed*(i+1), k[1]+p*(2*seed-i))
                gs.append((q % modulus, ((q-1)//p*a) % modulus,
                           ((q-1)//p*b) % modulus))
            for i, j in combinations(range(3), 2):
                h = (1, 0, 0)
                for z, exp in ((gs[i], 1), (gs[j], 1), (gs[i], -1), (gs[j], -1)):
                    h = affine_product(h, affine_power(z, exp, modulus), modulus)
                expected = p**max(0, n+1-depths[i]-depths[j])
                assert h[0] == 1 and modulus//gcd(modulus,h[1],h[2]) == expected
                checks += 1
            depth = max(depths)
            if n < depth:
                continue
            target = 1+p**depth
            aligned = []
            for g, q, low in zip(gs, primes, depths):
                exponent = next(k for k in range(p**(n+1-low))
                                if pow(q,k,p**(n+1)) == target)
                aligned.append(affine_power(g,exponent,modulus))
            diffs = [affine_product(z,affine_power(aligned[0],-1,modulus),modulus)
                     for z in aligned[1:]]
            divisor = p**(depth-1)
            assert all(u == 1 and a % divisor == b % divisor == 0 for u,a,b in diffs)
            _, a,b = diffs[0]
            _, c,d = diffs[1]
            assert (a*d-b*c)//divisor**2 % p == 3 % p
            checks += 1
    return checks


def check_extra_prime():
    p, q = 11, 2707
    a,b,c,zeta = 644,2064,1230,1085
    assert pow(zeta,p,q) == 1 and zeta != 1
    assert (a+b+c*zeta) % q == (pow(a,p,q)+pow(b,p,q)+pow(c,p,q)) % q == 0
    big_a,big_b = pow(a,p,q), pow(b,p,q)
    assert (big_a**2+big_a*big_b+big_b**2) % q != 0
    xy = a*b*pow(a+b,-2,q) % q
    assert xy == 79 and pow(xy,(q-1)//p,q) == 596


if __name__ == "__main__":
    primes = (31, 151, 61)
    print("One simultaneous CRT triple for the three local labels:",
          directly_read_phases(5, 2, primes))
    print("Affine commutators and aligned generators:", check_group_laws(5, primes))
    check_extra_prime()
    print("Extra norm prime with a nontrivial readout:", 2707)

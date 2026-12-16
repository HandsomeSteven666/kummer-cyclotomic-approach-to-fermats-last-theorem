"""Check genus characters, Kummer inertia and explicit pure-compositum norms."""

from collections import deque
from itertools import combinations, product
from math import gcd, lcm, prod

from flint import fmpz, fmpz_poly, nmod_poly

from verify_marked_layer_reciprocity import valuation


def genus_groups():
    groups = 0
    for p in (3, 5, 7):
        for exponents in ((1, 1), (2, 1), (2, 2), (1, 1, 1)):
            full = [p**a for a in exponents]
            for bounds in product(*(range(a+1) for a in exponents)):
                orders = [p**a for a in bounds]
                # Test all characters of the full rational tame p-group.
                chars = [v for v in product(*(range(m) for m in full))
                         if all(mod//gcd(mod, i) <= bnd
                                for i, mod, bnd in zip(v, full, orders))]
                assert len(chars) == prod(orders)
                assert all(all(v % (mod//bnd) == 0 for v, mod, bnd
                               in zip(char, full, orders)) for char in chars)
                groups += 1
    return groups


def residue_orders():
    tests = 0
    for p, ell in ((3, 7), (3, 19), (3, 109), (5, 11),
                   (5, 101), (7, 197), (11, 727), (37, 714619)):
        n = valuation(ell-1, p)
        for m in range(n+2):
            g = min(n, m)
            powers = {pow(a, p**g, ell) for a in range(1, ell)}
            x, d = p, 1
            while x not in powers:
                x = pow(x, p, ell)
                d *= p
            frob = pow(p, (ell-1)//p**g, ell)
            assert pow(frob, d, ell) == 1
            if d > 1:
                assert pow(frob, d//p, ell) != 1
            tests += 1
    return tests


def tame_branches(p, ell, a, m, epsilon):
    """Compute the branch subgroup using minors and a separate finite enumeration."""
    modulus = gcd(ell-1, p**m)
    generator = next(x for x in range(1, ell)
                     if all(pow(x, (ell-1)//int(q), ell) != 1
                            for q, _ in fmpz(ell-1).factor()))
    logs = {pow(generator, k, ell): k % modulus for k in range(ell-1)}
    equation = nmod_poly([-epsilon] + [0]*(p**a-1) + [1], ell)
    _, factors = equation.factor()
    branches = []
    for factor, mult in factors:
        assert mult == 1
        f = factor.degree()
        branches.append((f, logs[(-1)**f*int(factor[0]) % ell]))
    assert sum(f for f, _ in branches) == p**a
    degrees = [f for f, _ in branches]
    common = gcd(*degrees)
    minors = [((f*mj-g*mi)//common)
              for (f, mi), (g, mj) in combinations(branches, 2)]
    quotient = gcd(modulus, *minors)

    # Every zero-mod-period valuation lifts to valuation zero without changing
    # its residue class, by changing any one branch by period/f steps.
    period = modulus*lcm(*degrees)
    seen = {(0, 0)}
    out = deque(seen)
    while out:
        val, unit = out.popleft()
        for f, residue in branches:
            state = ((val+f) % period, (unit+residue) % modulus)
            if state not in seen:
                seen.add(state)
                out.append(state)
    actual = [i for i in range(modulus) if (0, i) in seen]
    assert actual == list(range(0, modulus, quotient))
    w = valuation(ell-1, p)
    t = max(t for t in range(min(a, w)+1)
            if pow(epsilon, (ell-1)//p**t, ell) == 1)
    assert quotient == p**min(m, w-t)
    return modulus, quotient, quotient//gcd(quotient, logs[p % ell])


def branch_models():
    tests = 0
    for p, ell in ((3, 7), (3, 19), (3, 109), (5, 11), (5, 101), (11, 23)):
        shapes = [(0, 1), (1, 1), (1, 2), (2, 1)]
        if p == 3:
            shapes.append((3, 2))
        units = sorted({pow(j, p**k, ell) for j in (1, 2, 3, ell-1)
                        for k in range(3) if j % ell})
        for a, m in shapes:
            for eps in units:
                tame_branches(p, ell, a, m, eps)
                tests += 1
    q = 10859218994500109918476043413237357
    assert fmpz(q).is_prime() and q % 11 == 6 and q % 23 == 12
    d0 = 2*23**11*q
    assert valuation(d0-1, 11) == 31 and valuation(d0**11-1, 11) == 32
    assert gcd(q-1, 121) == gcd(2-1, 121) == 1
    assert valuation(d0, 23) == 11 and (2*q) % 23 == 1
    assert pow(11, 2, 23) != 1
    assert tame_branches(11, 23, 1, 1, 2*q % 23) == (11, 1, 1)
    return tests


def pure_norm(p, H, h, d0, conductor=0):
    t, e = p**H, p**(H-1)
    assert valuation(d0-1, p) == p*H-1-(H-h)
    # The example's coefficient is 1 mod p^3 and divisible by all prime factors of d0.
    C = d0
    assert (C-1) % p**3 == 0
    T = fmpz_poly([0,1])
    phi = fmpz_poly.cyclotomic(t)
    tame = {pow(k, p**(H-1), t) for k in range(1, p)}
    gamma = fmpz_poly([1])
    for k in tame:
        gamma = (gamma*(1-(T**k % phi))) % phi
    assert abs(int(gamma.resultant(phi))) == p**(p-1)
    deg = p**h
    value = ((1+C*p*gamma)**deg-C**deg*d0) % phi
    full = fmpz(abs(int(phi.resultant(value))))
    norm = full.root(p-1)
    assert norm**(p-1) == full
    norm = int(norm)
    target = (h+1)*e+1
    assert valuation(norm, p) == target
    rational = norm//p**target
    assert rational > 1 and gcd(rational, C*p) == 1
    phases = [(0, e+1)] + [(i, p**(H-i)) for i in range(1, h+1)
                            for _ in range(p**(i-1))]
    assert sum(v for i,v in phases) == target
    if conductor:
        assert d0 % conductor == 0 and valuation(d0, conductor) == 1
        character = lambda n: pow(n, (conductor-1)//p, conductor)
        assert character(p) != 1
        assert character(rational) == pow(character(p), -target, conductor) != 1
        factors = [(int(q),int(w)) for q,w in fmpz(rational).factor()]
        assert prod(q**w for q,w in factors) == rational
        actual = [q for q,w in factors if pow(character(q), w, conductor) != 1]
        assert actual
        print("marked tame cyclic conductor, non-p part, factorization, witnesses:",
              conductor, rational, factors, actual)
    return len(phases), norm.bit_length()


if __name__ == "__main__":
    print("finite tame character groups:", genus_groups())
    print("cyclotomic Frobenius comparisons:", residue_orders())
    print("local branch norm subgroup checks:", branch_models())
    for p,H,h,d0,ell in ((3,2,1,406,7), (3,2,2,244,0),
                         (5,2,1,1+5**8,0), (5,2,2,1+5**9,0),
                         (3,3,2,1+3**7,0)):
        print("p, H, h, primes over p, absolute norm bits:",
              p, H, h, *pure_norm(p,H,h,d0,ell))

"""Cyclotomic arithmetic, finite reconstruction, signed norms and neighbour checks."""

from collections import Counter
from fractions import Fraction
from math import factorial, gcd, isqrt, prod

from sympy import Poly, QQ, invert, n_order, nextprime, resultant, symbols


def center(a, modulus):
    return (a+modulus//2) % modulus-modulus//2


def valuation(a, p):
    if not a:
        raise ValueError("valuation of zero")
    n = 0
    while a % p == 0:
        n += 1
        a //= p
    return n


class Cyclotomic:
    def __init__(self, p, modulus):
        self.p = p
        self.modulus = modulus
        self.one = [1]+[0]*(p-1)

    def reduce(self, a):
        return [(x-a[-1]) % self.modulus for x in a]

    def times(self, a, b):
        c = [0]*self.p
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    c[(i+j) % self.p] += x*y
        return self.reduce(c)

    def power(self, a, n):
        assert n >= 0
        b = self.one
        while n:
            if n % 2:
                b = self.times(a, b)
            a = self.times(a, a)
            n //= 2
        return b

    def shift(self, a, h):
        return self.reduce([a[(i-h) % self.p] for i in range(self.p)])


def minimal_precision(prime, target):
    q, k = prime, 1
    while q <= 2*target:
        q *= prime
        k += 1
    return q, k


def inert_prime(p):
    q = 2
    while q == p or n_order(q, p*p) != p*(p-1):
        q = int(nextprime(q))
    return q


def reconstruct_inert(p, target, sign, quotient_at):
    """Formula (7); quotient_at(ring, exponent) returns the actual local B."""
    ell = inert_prime(p)
    q, k = minimal_precision(ell, target)
    ring = Cyclotomic(p, q)
    m = ((ell**(p-1)-1)//p)*ell**(k-1)
    d = p*pow(p*p, -1, m) if m > 1 else 0
    y = ring.power(quotient_at(ring, p*m), d)
    # Trace(y*z^-j) = p*y[j] - sum(y).
    return [center(target*(sign+p*x-sum(y))*pow(p, -1, q), q) for x in y]


def check_vector(p, target, root, v):
    q = target*target
    w = [pow(root, i, q) for i in range(p)]
    return (sum(x*x for x in v) == q
            and all((x-v[0]*u) % target == 0 for x, u in zip(v, w))
            and sum(x*u for x, u in zip(v, w)) % q == 0)


def fermat_minus_zero(p, a, b, c, target):
    """Decision for a primitive Fermat triple, with T the norm of its marked ideal."""
    assert a*b*c and gcd(gcd(a, b), c) == 1 and a**p+b**p+c**p == 0
    assert (a**p+b**p)//(a+b) == (p if c % p == 0 else 1)*target**p
    def quotient_at(ring, exponent):
        numerator = [a, b]+[0]*(p-2)
        denominator = [a]+[0]*(p-2)+[b]
        return ring.times(numerator, ring.power(denominator, exponent-1))
    sign = -1 if c % p == 0 else 1
    v = reconstruct_inert(p, target, sign, quotient_at)
    r = -a*pow(b, -1, target**2) % target**2
    return check_vector(p, target, r, v)


def ramified_binomial(p, k, D, work):
    # D-1=p*V; compute the finite sum using guard precision for j!.
    modulus = p**(k+1)
    length = (k+1)*(p-1)
    v = [(x-y) % work.modulus for x, y in zip(D, work.one)]
    assert all(x % p == 0 for x in v)
    v = [x//p for x in v]
    power = work.one
    result = [0]*p
    scalar = 1
    for j in range(length):
        fac = factorial(j)
        divisor = p**valuation(fac, p)
        assert work.modulus//p >= divisor*modulus
        assert all(x % divisor == 0 for x in power)
        factor = scalar*pow(fac//divisor, -1, modulus)
        result = [(a+factor*(b//divisor)) % modulus for a, b in zip(result, power)]
        power = work.times(power, v)
        scalar = scalar*(1-j*p) % modulus
    return result


def positive_examples(count):
    for p, base, sign, phase in ((5, 2, 1, 3), (7, 2, -1, 4), (11, 2, 1, 8),
                                 (13, 3, -1, 7), (37, 2, 1, 10)):
        target = (base**p+1)//(base+1)
        assert target % p and gcd(base+1, target) == 1
        square = target*target
        seed = -base
        root = (seed-(pow(seed, p, square)-1)*pow(p*pow(seed, p-1, square), -1, square)) % square
        assert pow(root, p, square) == 1
        # I=(base+z), y=sign*(base+z)/(base+z^-1).
        def quotient_at(ring, exponent):
            alpha = [base, 1]+[0]*(p-2)
            bar = [base]+[0]*(p-2)+[1]
            y = ring.times(alpha, ring.power(bar, exponent-1))
            return ring.shift([sign*x for x in ring.power(y, p)], phase)
        v = reconstruct_inert(p, target, sign, quotient_at)
        assert check_vector(p, target, root, v) and sum(v) == sign*target
        assert all(sum(v[j]*v[(j+t) % p] for j in range(p)) == 0 for t in range(1, p))
        count["global principal examples reconstructed at an inert prime"] += 1
        if p > 13:
            continue
        q, k = minimal_precision(p, target)
        length = (k+1)*(p-1)
        work = Cyclotomic(p, p**(k+2+valuation(factorial(length), p)))
        exponent = (p-1)*p**(valuation(work.modulus, p)*(p-1)-1)
        B = quotient_at(work, exponent)
        D = work.shift([sign*x for x in B], -phase)
        y = ramified_binomial(p, k, D, work)
        y = [sign*x for x in y]
        nums = [target*(sign+p*x-sum(y)) for x in y]
        assert all(x % p == 0 for x in nums)
        ramified = [center(x//p, q) for x in nums]
        assert check_vector(p, target, root, ramified)
        assert any(v == ramified[j:]+ramified[:j] for j in range(p))
        count["same roots recovered independently at the ramified prime"] += 1


def nonprincipal_example(count):
    for target, root, expected in ((149, 16, 61090), (149**2, 5231, 796993699)):
        assert pow(root, 37, target) == 1 and root % 149 == 16
        w = [pow(root, j, target) for j in range(37)]
        orders = (sum(center(k*x, target)**2 for x in w)
                  for k in range(1, target) if gcd(k, target) == 1)
        assert min(orders) == expected > target**2
        count["exhaustive marked-prime energy minima"] += 1


def signed_norm_examples(count):
    # Arbitrary exact norm-one roots. Verify common square classes and norm products
    # without assuming that a nontrivial rational Fermat triple exists.
    t = symbols("t")
    for p, a in ((5, 2), (7, 2), (11, 3)):
        phi = Poly(sum(t**j for j in range(p)), t, domain=QQ)
        alpha, bar = Poly(a+t, t, domain=QQ), Poly(a+t**(p-1), t, domain=QQ)
        y = (alpha*invert(bar, phi)).rem(phi)
        target = int(resultant(phi.as_expr(), alpha.as_expr(), t))
        for sign in (1, -1):
            norms = [Fraction(target*resultant(phi.as_expr(), (y+Poly(sign*t**k, t)).as_expr(), t))
                     for k in range(p)]
            assert all(x.denominator == 1 and x > 0 for x in norms)
            mass = prod(norms)
            for x in norms:
                assert isqrt(int(x*mass))**2 == x*mass
            rhs = (y**p+Poly(sign, t)).rem(phi)
            assert mass == target**p*resultant(phi.as_expr(), rhs.as_expr(), t)
            count["exact signed norm families"] += 1


def lift_power_root(residue, target, p, modulus):
    x = residue
    while (error := (pow(x, p, modulus)-target) % modulus):
        x = (x-error*pow(p*pow(x, p-1, modulus), -1, modulus)) % modulus
    return x


def check_joint_phases(count):
    # Lift actual local points c=q^e, a=1 in every phase of the displayed split primes.
    for p, q in ((5, 11), (7, 29), (11, 23), (13, 53)):
        phases = [z for z in range(1, q) if pow(z, p, q) == 1]
        for e in (1, 2):
            c = q**e
            modulus = q**(p*e+4)
            for phase in phases:
                b = lift_power_root(-phase, -1-c**p, p, modulus)
                for t in phases[1:]:
                    z = lift_power_root(t, 1, p, modulus)
                    inverse = pow(z, -1, modulus)
                    roots_pth = [(a+c*z)*pow(a+c*inverse, -1, modulus) % modulus for a in (1, b)]
                    diff = (prod(roots_pth)-1) % modulus
                    assert valuation(diff, q) == (2*e if phase == 1 else e)
                    assert all(valuation((x-1) % modulus, q) == e for x in roots_pth)
                    count["joint phase valuations on local Fermat points"] += 1


if __name__ == "__main__":
    count = Counter()
    positive_examples(count)
    nonprincipal_example(count)
    signed_norm_examples(count)
    check_joint_phases(count)
    for check, total in count.items():
        print(f"{check}: {total}")

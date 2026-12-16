"""Exact certificates for the diagonal orbit of the first-case congruences."""

from math import comb, prod

from flint import fmpq, fmpz
from sympy import factorint, primerange


def finite_phi(p, m, t):
    power, value = 1, 0
    for j in range(1, p):
        power = power*t % p
        value = (value + pow(j, m-1, p)*power) % p
    return value


def eligible_primes(common, largest_ineligible):
    factors = factorint(int(common))
    assert prod(q**e for q,e in factors.items()) == common
    assert all(fmpz(q).is_prime() for q in factors)
    return [int(q) for q in factors if q > largest_ineligible]


def even_certificate(limit=5050):
    expected = {(224, 449), (800, 4051), (3200, 8101)}
    actual = set()
    adjacent = set()
    resonant = set()
    # Ordered Bell numbers: row[j] = j! S(n,j).
    row = [fmpz(1)]
    previous = []
    preceding_value = fmpz(1)
    for n in range(1, limit):
        row = ([fmpz(0)] + [(left+right)*j for j,(left,right)
                              in enumerate(zip(row, row[1:]), 1)]
               + [row[-1]*n])
        value = sum(row, fmpz(0))
        m = n+1
        if n >= 2:
            adjacent.update((n,q) for q in eligible_primes(value.gcd(preceding_value),n+2))
        preceding_value = value
        if n % 2 == 0:
            resonant.update((m,q) for q in eligible_primes(value.gcd((fmpz(1)<<n)-1),m+1))
        if n < 30:
            # Independent exponential-series convolution.
            if not previous:
                previous = [fmpz(1)]
            assert value == sum(comb(n,j)*previous[j] for j in range(n))
            previous.append(value)
            for p in primerange(m+2,m+50):
                assert finite_phi(p,m,2) == ((-1)**(m+1)*2*value) % p
                if m % 2:
                    assert finite_phi(p,m,-1) == 0
        if m % 2 == 0:
            tangent = ((fmpz(1) << m)-1)*fmpq.bernoulli(m)/m
            common = value.gcd(abs(tangent.p))
            if m < 30:
                for p in primerange(m+2,m+50):
                    expected_value = -2*int(tangent.p)*pow(int(tangent.q),-1,p) % p
                    assert finite_phi(p,m,-1) == expected_value
            actual.update((m,q) for q in eligible_primes(common,m+1))
    assert actual == expected
    assert adjacent == {(168,1493)} and resonant == {(709,1181)}
    print("consecutive ordered Bell indices (last n) / exponent resonance",adjacent,resonant)
    for m,p in sorted(actual):
        q2 = (pow(2,p-1,p*p)-1)//p
        assert q2 % p != 0
        assert all(finite_phi(p,m,t) == 0 for t in (2,-1,pow(2,-1,p)))
        print("weight, simultaneous-zero prime, base-two Fermat quotient",m,p,q2)


def one_hole_checks():
    # Vandermonde: a quadratic orbit lies in X^2-X+1; no entry is diagonal.
    for p in primerange(7,400):
        two = {x for x in range(2,p) if (x*x-x+1) % p == 0}
        assert len(two) == (2 if p % 3 == 1 else 0)
        assert not two.intersection({2,p-1,pow(2,-1,p)})
        for x in two:
            assert pow(x,3,p) == p-1 and pow(x,6,p) == 1
    bound = 5050
    for hole in range(3,bound,2):
        assert max(hole-1,bound-hole) >= 2525
        assert max((hole-3)//2,(5049-hole)//2) >= 1262
    for p,even_row in ((1093,141),(3511,2971)):
        assert finite_phi(p,p-4,2) == even_row
    # Test the Newton recurrence for a single nonzero power sum.
    for p,H in ((101,34),(151,67)):
        for h in range(3,25,2):
            values = [1]
            fact, coefficient = 1, 1
            for n in range(1,81):
                values.append(H*values[n-h]*pow(n,-1,p) % p if n >= h else 0)
                if n % h:
                    assert values[n] == 0
                else:
                    fact = fact*(n//h) % p
                    coefficient = coefficient*H*pow(h,-1,p) % p
                    assert values[n] == coefficient*pow(fact,-1,p) % p


if __name__ == "__main__":
    even_certificate()
    one_hole_checks()

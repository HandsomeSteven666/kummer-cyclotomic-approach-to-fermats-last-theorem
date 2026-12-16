"""Check the two fixed centres in the first-case six-permutation invariant."""

from collections import Counter
from fractions import Fraction

from flint import nmod_poly
from sympy import primerange


def carry_roots(p):
    # L_1(t) = (1 - t^p + (t-1)^p)/p modulo p.  The lift t is integral.
    powers = [pow(t, p, p * p) for t in range(p)]
    return {0} | {t for t in range(1, p)
                  if (1 - powers[t] + powers[t - 1]) % (p * p) == 0}


def invariant_image(p):
    # Coordinates (t,1-t,-1); omit the cyclic, diagonal and golden fibres.
    image = set()
    for t in range(2, p):
        q = (t * t - t + 1) % p
        if q:
            w = 4 * pow(q, 3, p) * pow(t * (t - 1), -2, p) % p
            if w not in {27 % p, 32 % p}:
                image.add(w)
    return image


def verify_polynomial(p, simultaneous):
    x = nmod_poly([0, 1], p)
    def scaled_log(centre):
        base = pow(centre, -1, p)
        return nmod_poly([0] + [pow(base, j, p) * pow(j, -1, p) % p
                                  for j in range(1, p)], p)
    a = scaled_log(27)
    b = scaled_log(32)
    d = (x - 27) * a - (x - 32) * b
    assert d.derivative() == a - b
    assert d.derivative().derivative() * (x - 27) * (x - 32) == -5 * (x**(p-1) - 1)
    multiple = d.gcd(d.derivative())
    observed = {int(t): int(m) + 1 for t, m in multiple.roots()}
    assert observed == {t: 2 if t in {0, 27 % p, 32 % p} else 3
                        for t in simultaneous}


if __name__ == "__main__":
    a, b, c = 1, 2, -3
    q = a*a + a*b + b*b
    w = Fraction(4*q**3, (a*b*c)**2)
    alternating = Fraction((a-b)*(b-c)*(c-a), a*b*c)
    side_product = (a*a+b*c)*(b*b+c*a)*(c*c+a*b)
    assert w - 27 == alternating**2 == Fraction(100, 9)
    assert w - 32 == Fraction(-4*side_product, (a*b*c)**2) == Fraction(55, 9)
    counts = Counter()
    first_examples = {}
    for prime in primerange(7, 3000):
        p = int(prime)
        log_roots = carry_roots(p)
        old = {32 * t % p for t in log_roots}
        new = {27 * t % p for t in log_roots}
        simultaneous = old & new
        image = invariant_image(p)
        if p < 300:
            verify_polynomial(p, simultaneous)
        single = image & old
        both = image & simultaneous
        counts["primes"] += 1
        counts["one nonempty"] += bool(single)
        counts["both nonempty"] += bool(both)
        counts["one orbit total"] += len(single)
        counts["both orbit total"] += len(both)
        for label, entries in (("both", both), ("only old", single - both)):
            if entries and label not in first_examples:
                first_examples[label] = (p, min(entries))
    print(dict(counts))
    print(first_examples)
    assert (counts["primes"], counts["one nonempty"], counts["one orbit total"],
            counts["both orbit total"]) == (427, 106, 140, 0)

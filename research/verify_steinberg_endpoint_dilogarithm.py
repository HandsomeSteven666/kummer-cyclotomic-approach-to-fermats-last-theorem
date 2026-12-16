"""Check the finite-coordinate part of the central-root formula over Z[rho]."""

import argparse
from math import isqrt


class EisensteinRing:
    """Pairs represent a+b*rho, with rho^2=-1-rho, modulo m."""

    def __init__(self, modulus):
        self.m = modulus

    def add(self, x, y):
        return ((x[0] + y[0]) % self.m, (x[1] + y[1]) % self.m)

    def scale(self, x, n):
        return (x[0] * n % self.m, x[1] * n % self.m)

    def sub(self, x, y):
        return self.add(x, self.scale(y, -1))

    def mul(self, x, y):
        a, b = x
        c, d = y
        return ((a*c - b*d) % self.m, (a*d + b*c - b*d) % self.m)

    def inv(self, x):
        a, b = x
        return self.scale((a-b, -b), pow(a*a - a*b + b*b, -1, self.m))

    def div(self, x, y):
        return self.mul(x, self.inv(y))

    def power(self, x, n):
        result = (1, 0)
        while n:
            if n & 1:
                result = self.mul(result, x)
            x = self.mul(x, x)
            n //= 2
        return result


ONE, ZERO, RHO = (1, 0), (0, 0), (0, 1)


def coordinates(ring, t):
    numerator = ring.sub((t, 0), RHO)
    rho2 = ring.mul(RHO, RHO)
    x = ring.div(numerator, ring.sub(rho2, RHO))
    w = ring.div(numerator, ring.sub((t, 0), rho2))
    return x, w


def finite_log(ring, x, coefficients):
    value = ZERO
    for c in reversed(coefficients):
        value = ring.mul(ring.add(value, (c, 0)), x)
    return value


def weighted_jet(ring, x):
    """Extract the weighted truncated logarithm by series division f'=f*g'."""
    p = ring.m
    slope = ring.div(ring.scale(x, -1), ring.sub(ONE, x))
    f = [ONE]
    dg = [ZERO]
    factorial = 1
    top = ZERO
    for n in range(1, p-1):
        factorial = factorial*n % p
        f.append(ring.scale(slope, pow(factorial, -1, p)))
        coef = ring.scale(f[n], n)
        for j in range(1, n):
            coef = ring.sub(coef, ring.mul(dg[j], f[n-j]))
        dg.append(coef)
        moment = sum(pow(j, n+1, p) for j in range(1, p)) % p
        top = ring.scale(coef, moment * pow(n, -1, p))
        if n < p-2:
            assert top == ZERO
    return top


def small_checks():
    checked = on_log_locus = 0
    for p in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43):
        ring = EisensteinRing(p)
        reciprocals = [pow(i, -1, p) for i in range(1, p)]
        squares = [i*i % p for i in reciprocals]

        def k_func(w):
            return ring.div(finite_log(ring, w, squares),
                            ring.sub(ONE, ring.power(w, p)))

        for t in range(1, p-1):
            if (t*t+t+1) % p == 0:
                continue
            x, w = coordinates(ring, t)
            y = ring.sub(ONE, x)
            dx = finite_log(ring, x, squares)
            single = ring.div(dx, ring.power(y, p))
            assert weighted_jet(ring, x) == single
            assert weighted_jet(ring, y) == ring.div(finite_log(ring, y, squares),
                                                     ring.power(x, p))
            value = ZERO
            current = w
            for _ in range(3):
                value = ring.add(value, k_func(current))
                current = ring.mul(current, RHO)
            assert ring.scale(value, 3) == k_func(ring.power(w, 3))
            d1 = finite_log(ring, x, reciprocals)
            lifted = EisensteinRing(p*p)
            defect = lifted.sub(ONE, lifted.add(lifted.power(x, p),
                                    lifted.power(lifted.sub(ONE, x), p)))
            assert tuple(c // p for c in defect) == d1
            if d1 == ZERO:
                assert ring.add(single, k_func(w)) == ZERO
                on_log_locus += 1
            checked += 1
    return checked, on_log_locus


def primes_to(limit):
    sieve = bytearray([1]) * (limit+1)
    for n in range(2, isqrt(limit)+1):
        if sieve[n]:
            sieve[n*n::n] = bytes((limit-n*n)//n+1)
    return [n for n in range(11, limit+1) if sieve[n]]


def census(limit):
    primes = primes_to(limit)
    original = one_log = three_logs = orbit_equal = 0
    survivors = []
    for p in primes:
        lifted = EisensteinRing(p*p)
        ring = EisensteinRing(p)

        def log_vanishes(t):
            x, _ = coordinates(lifted, t)
            return lifted.add(lifted.power(x, p),
                              lifted.power(lifted.sub(ONE, x), p)) == ONE

        for t in range(1, p-1):
            if (t*t+t+1) % p == 0:
                continue
            if (pow(t, p, p*p) + pow(-1-t, p, p*p) + 1) % (p*p):
                continue
            original += 1
            if not log_vanishes(t):
                continue
            one_log += 1
            t1 = pow((-1-t) % p, -1, p)
            t2 = (-1-t)*pow(t, -1, p) % p
            if not all(log_vanishes(s) for s in (t1, t2)):
                continue
            three_logs += 1
            invsq = [pow(k, -2, p) for k in range(1, p)]
            values = []
            for s in (t, t1, t2):
                _, w = coordinates(ring, s)
                values.append(ring.div(finite_log(ring, w, invsq),
                                       ring.sub(ONE, ring.power(w, p))))
            if len(set(values)) == 1:
                orbit_equal += 1
                survivors.append((p, t))
    return len(primes), original, one_log, three_logs, orbit_equal, survivors


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=3000)
    args = parser.parse_args()
    print("weighted jets and cubic distribution; vanishing log cases:", small_checks())
    print("primes, original ratios, first log, three logs, equal K, survivors:",
          census(args.limit))


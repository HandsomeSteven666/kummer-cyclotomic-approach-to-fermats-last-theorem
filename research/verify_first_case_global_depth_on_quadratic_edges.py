"""Independent local checks for the two quadratic coordinate edges.

The residue tests and the synthetic Lehmer pairs make no assumption that an
integer Fermat point exists.
"""

from collections import Counter
from fractions import Fraction
from math import isqrt


def prime_list(limit):
    return [n for n in range(2, limit + 1)
            if all(n % d for d in range(2, isqrt(n) + 1))]


def ring_mul(x, y, radicand, modulus):
    a, b = x
    c, d = y
    return ((a * c + b * d * radicand) % modulus,
            (a * d + b * c) % modulus)


def ring_power(x, n, radicand, modulus):
    result = (1, 0)
    while n:
        if n % 2:
            result = ring_mul(result, x, radicand, modulus)
        x = ring_mul(x, x, radicand, modulus)
        n //= 2
    return result


def lucas(n, z, modulus):
    a, b = 0, 1
    for bit in bin(n)[2:]:
        even = a * (2 * b - z * a) % modulus
        odd = (b * b - a * a) % modulus
        if bit == "0":
            a, b = even, odd
        else:
            a, b = odd, (z * odd - even) % modulus
    return a


def residue_checks():
    counts = Counter()
    examples = {}
    for p in prime_list(353)[2:]:
        mod = p**3
        teich = [pow(t, p*p, mod) for t in range(p)]
        half = pow(2, -1, mod)
        for t in range(2, p):
            sign = 1 if pow(t, (p-1)//2, p) == 1 else -1
            point_a, point_b, point_c = -teich[t], 1, -teich[(1-t) % p]
            a = (point_a - point_b - point_c) * half % mod
            b = (point_b - point_a - point_c) * half % mod
            radicand = -a * pow(b, -1, mod) % mod
            inv = pow(1-radicand, -1, mod)
            u = ((1+radicand)*inv % mod, 2*inv % mod)
            trace = 2*(1+teich[t])*pow(teich[(1-t) % p], -1, mod) % mod
            assert trace == 2*(b-a)*pow(a+b, -1, mod) % mod
            m = p-sign
            scalar = lucas(m, trace, mod)
            direct = ring_power(u, m, radicand, mod)
            assert direct[1] == scalar * u[1] % mod
            for precision in (p, p*p, mod):
                is_one = (direct[0] % precision, direct[1] % precision) == (1, 0)
                assert (scalar % precision == 0) == is_one
            counts["canonical residue tests"] += 1

            # Classical W_{0,2}=W_{1,2}=0 at this single ratio: both square
            # roots pass precisely when 1+sqrt([t]) passes in the etale ring.
            if ring_power((1, 1), p, teich[t], p*p) != (1, sign % (p*p)):
                continue
            assert scalar % (p*p) == 0
            counts["single-edge denominator-two tests passed"] += 1
            key = (sign, scalar != 0)
            examples.setdefault(key, (p, t, scalar))
    return counts, examples


def trace_power(z, n):
    a, b = 2, z
    for _ in range(n):
        a, b = b, z*b-a
    return a


def valuation(x, q):
    assert x
    e = 0
    while x % q == 0:
        x //= q
        e += 1
    return e


def prime_support_checks():
    counts = Counter()
    examples = {}
    primes = prime_list(6000)
    for z in map(Fraction, ["3", "5/2", "3/2", "-3/2", "1/3", "7/4"]):
        for p in [5, 7, 11, 31]:
            for h in [1, 2]:
                n = p**h
                zn = trace_power(z, n)
                ratio = (zn-2)/(zn+2)
                # C^2 from the quotient in equation (3), before Furtwängler.
                c_squared = (z-2)/(z+2)/ratio
                assert isqrt(c_squared.numerator)**2 == c_squared.numerator
                assert isqrt(c_squared.denominator)**2 == c_squared.denominator
                for q in primes:
                    if q in (2, p) or z.denominator % q == 0:
                        continue
                    discr = z.numerator**2-4*z.denominator**2
                    if discr % q == 0:
                        continue
                    for side, integer in [(1, ratio.numerator), (-1, ratio.denominator)]:
                        if integer % q:
                            continue
                        v = valuation(integer, q)
                        assert v % 2 == 0
                        zq = z.numerator * pow(z.denominator, -1, q) % q
                        inv = pow(2*z.denominator, -1, q)
                        root = (z.numerator*inv % q, inv)
                        stages = [j for j in range(1, h+1)
                                  if ring_power(root, p**j, discr, q) == (side % q, 0)]
                        j = min(stages)
                        splitting = 1 if pow(discr, (q-1)//2, q) == 1 else -1
                        order = p**j * (1 if side == 1 else 2)
                        assert (q-splitting) % order == 0
                        assert pow(zq*zq-4, (q-1)//2, q) == splitting % q
                        counts["prime multiplicity and exact order checks"] += 1
                        examples.setdefault((side, j, splitting), (str(z), p, q, v))
    return counts, examples


def exact_layer_depths():
    counts = Counter()
    for p in [5, 7, 11, 13]:
        for z in map(Fraction, ["3", "-3", "5/2", "3/2", "-3/2", "1/3", "7/4"]):
            discriminant = z.numerator**2 - 4*z.denominator**2
            if z.denominator % p == 0 or discriminant % p == 0:
                continue
            sign = 1 if pow(discriminant, (p-1)//2, p) == 1 else -1
            h = 2
            endpoint = trace_power(z, p**h)
            # Directly over the rationals, using Lucas recurrence.
            a, b = 0, 1
            for _ in range(p-sign):
                a, b = b, endpoint*b-a
            nu = valuation(a.numerator, p)
            assert a.denominator % p
            for i in range(1, h+1):
                trace = trace_power(z, p**(i-1))
                a, b = 0, 1
                for _ in range(p):
                    a, b = b, trace*b-a
                c = (trace_power(trace, p)+2)/((trace+2)*a)
                diff = c-sign
                assert diff.denominator % p
                assert valuation(diff.numerator, p) == nu-h+i-1
                counts["exact signed local depths"] += 1
    for p in (1093, 3511):
        mod = p*p
        sign = 1 if p % 4 == 1 else -1
        assert ring_power((1, 1), p, -1, mod) == (1, sign % mod)
        assert lucas(p-sign, 0, p**3) == 0
    return counts, {}


def check_coordinate_prime_fibres():
    counts = Counter()
    for p in (11, 17, 31, 59):
        for ell in [q for q in prime_list(13) if q < p]:
            for w in (1, 2, 3):
                precision = ell**(p*w+4)
                radicand = 1 + ell**(p*w)
                near_root = 1 + ell**(p*w-1)
                assert pow(near_root, ell, precision) == radicand % precision
                near_value = valuation(near_root-1, ell)
                if ell == 2:
                    assert near_value - valuation(near_root+1, 2) == p*w-2
                    counts["dyadic mixed valuations"] += 1
                    continue
                other_norm = sum(near_root**i for i in range(ell))
                far_value = valuation(other_norm, ell)
                assert far_value == 1
                valuations = [[(ell-1)*near_value if i == j else far_value
                               for j in range(ell)] for i in range(ell)]
                matrix = [[(row[j]-row[0]) % p for j in range(1, ell)]+[ell-1]
                          for row in valuations]
                for j in range(ell):
                    pivot = next(k for k in range(j, ell) if matrix[k][j] % p)
                    matrix[j], matrix[pivot] = matrix[pivot], matrix[j]
                    inverse = pow(matrix[j][j], -1, p)
                    for k in range(j+1, ell):
                        factor = matrix[k][j] * inverse % p
                        matrix[k] = [(a-factor*b) % p
                                     for a, b in zip(matrix[k], matrix[j])]
                counts["independent valuation matrices at odd coordinate primes"] += 1
    return counts, {}


if __name__ == "__main__":
    for check in (residue_checks, prime_support_checks, exact_layer_depths,
                  check_coordinate_prime_fibres):
        counts, examples = check()
        print(dict(counts))
        if examples:
            print(examples)

"""Finite checks of the Bernoulli-to-Lerch signs and conductor count."""

from functools import lru_cache
from math import comb, gcd, lcm
from sympy import Rational, bernoulli, divisors, isprime, mobius, totient
from verify_first_case_actual_derivatives_and_growing_lerch_conductors import (
    primitive_data, unit_characters,
)


def bernoulli_difference(p):
    # The only Bernoulli number in this polynomial with denominator divisible
    # by p is its constant B_(p-1), which the definition explicitly subtracts.
    out = []
    for i in range(p-1):
        b = Rational(-1, 2) if i == 1 else bernoulli(i)
        out.append(comb(p-1, i)*int(b.p)*pow(int(b.q), -1, p) % p)
    return out


def interval_checks(p, cap):
    polynomial = bernoulli_difference(p)
    tables = {}
    for m in range(1, cap + 1):
        inverse_m = pow(m, -1, p)
        values = []
        for j in range(m):
            x = j*inverse_m % p
            value = 0
            for a in polynomial:
                value = (value + a)*x % p
            values.append(inverse_m*value % p)
        tables[m] = values
        for j in range(m):
            g = gcd(j, m)
            assert (values[j]*g - tables[m//g][j//g]) % p == 0
            low, high = j*p//m, min((j+1)*p//m, p-1)
            total = sum(pow(i, -1, p) for i in range(low+1, high+1))
            assert (total - m*(values[j*p % m] - values[(j+1)*p % m])) % p == 0
    return sum(map(len, tables.values()))


@lru_cache(None)
def primitive_even_count(m):
    prim = sum(mobius(m//f)*totient(f) for f in divisors(m))
    balance = mobius(m) + (mobius(m//2) if m % 2 == 0 else 0)
    return int((prim+balance)//2)


def check_conductors():
    counts = {}
    for m in range(3, 81):
        step = lcm(m, int(totient(m)))
        p = next(1+step*k for k in range(1, 100) if isprime(1+step*k))
        outputs = unit_characters(m, p)
        observed = sum(primitive_data(theta, m)[0] == m and theta[m-1] == 1
                       for theta in outputs)
        counts[m] = observed
        assert observed == primitive_even_count(m)
    return sum(counts.values())


def check_lucas():
    checks = hits = 0
    for p in [7, 11, 13, 17, 31, 43]:
        modulus = p*p
        for a in range(1, 31):
            for b in [-1, 1]:
                disc = a*a - 4*b
                if disc <= 0 or disc % p == 0:
                    continue
                sign = 1 if pow(disc, (p-1)//2, p) == 1 else -1
                # Basis 1,T with T^2 = aT-b. Compare T^p to its Frobenius conjugate.
                def mul(x, y):
                    v, w = x
                    z, t = y
                    return (v*z-b*w*t) % modulus, (v*t+w*z+a*w*t) % modulus

                base, result, exponent = (0, 1), (1, 0), p
                while exponent:
                    if exponent % 2:
                        result = mul(result, base)
                    base = mul(base, base)
                    exponent //= 2
                target = (0, 1) if sign == 1 else (a % modulus, modulus-1)
                prev, curr = 0, 1
                for _ in range(p-sign):
                    prev, curr = curr, (a*curr-b*prev) % modulus
                # Norm b = ±1 and p odd: a first-order scalar error forced by
                # U_k=0 is itself zero, since the norm fixes its square.
                assert (result == target) == (prev == 0)
                hits += prev == 0
                checks += 1
    return checks, hits


if __name__ == "__main__":
    intervals = sum(interval_checks(p, 15) for p in [17, 31, 43, 61, 73])
    chars = check_conductors()
    print(f"Checked {intervals} Bernoulli differences, interval sums and divisor scalings.")
    print(f"Checked {chars} primitive even characters at conductors 3 through 80.")
    checks, hits = check_lucas()
    print(f"Compared {checks} Lucas congruences to quadratic Frobenius; {hits} were zero.")

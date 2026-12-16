"""Second coefficient for a cyclic triple and its transpose, with independent signs."""

from fractions import Fraction
from itertools import combinations, product
from math import lcm

from flint import fmpz_poly
from sympy import primerange


def signs_collide(values, modulus=None):
    a, b, c, d, e, f = values
    left = {a+i*b+j*c for i, j in product((1, -1), repeat=2)}
    right = {i*d+j*e+k*f for i, j, k in product((1, -1), repeat=3)}
    if modulus:
        left = {v % modulus for v in left}
        right = {v % modulus for v in right}
    return not left.isdisjoint(right)


def cells(a, b, c):
    return ((a, b), (b, c), (c, a), (b, a), (c, b), (a, c))


def rational_test():
    units = [None] + [Fraction(1+2**i, 1-2**i) for i in range(1, 31)]
    count = 0
    for i, j, k in combinations(range(1, 31), 3):
        values = [u**3*v*(1-v*v) for u, v in cells(units[i], units[j], units[k])]
        denominator = lcm(*(v.denominator for v in values))
        integers = [v.numerator*(denominator//v.denominator) for v in values]
        assert not signs_collide(integers), (i, j, k)
        count += 1
    return count


def local_test(p):
    g = (p-1)//2
    mod = p*p
    t = fmpz_poly([0, 1])
    phi = fmpz_poly([1]*p)
    left, right = {}, {}
    for d in range(1, g+1):
        q = sum((t**(a*d % p) for a in range(pow(d, -1, p))), fmpz_poly()) % phi
        q3 = q**3 % phi
        left[d] = (1+t**d)**3*q3 % phi
        right[d] = -4*t**d*(1+t**d)*q3 % phi
    entries = {(i, j): u*v % phi for i, u in left.items() for j, v in right.items() if i != j}
    probes = {pair: int(value(2)) % mod for pair, value in entries.items()}
    count = 0
    for j, k in combinations(range(2, g+1), 2):
        indices = cells(1, j, k)
        if signs_collide([probes[pair] for pair in indices], mod):
            values = [entries[pair] for pair in indices]
            for signs in product((1, -1), repeat=5):
                candidate = sum((s*v for s, v in zip(signs, values[1:])), values[0])
                assert any(int(candidate[d]) % mod for d in range(p-1)), (p, j, k, signs)
        count += 1
    return count


if __name__ == "__main__":
    primes = list(primerange(7, 149))
    local = sum(local_test(p) for p in primes)
    print(f"{rational_test()} bounded rational triples and {local} normalized "
          f"local triples for {len(primes)} primes; all 32 sign choices checked.")

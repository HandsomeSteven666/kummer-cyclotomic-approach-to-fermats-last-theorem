"""Exact checks for the character ranks, nonrational traces and quintic norm equation."""

from fractions import Fraction
from itertools import permutations
from math import inf, isqrt

from flint import fmpz_mod_poly_ctx, fmpz_poly, fmpq_poly
from sympy import bernoulli, primerange, primitive_root


def character_weights(p):
    """Evaluate the two integer character sums modulo p^2 along a primitive root."""
    order = p - 1
    generator = int(primitive_root(p))
    residues = [pow(generator, j, p) for j in range(order)]
    modulus = p**2
    ring = fmpz_mod_poly_ctx(modulus)
    linear = ring(residues)
    quadratic = ring([a*a for a in residues])
    teich = pow(generator, p, modulus)
    odd = {k for k in range(1, order, 2) if linear(pow(teich, k, modulus))}
    even = {0} | {k for k in range(2, order, 2) if quadratic(pow(teich, k, modulus))}
    irregular = {k for k in range(2, order, 2) if bernoulli(k).p % p == 0}
    assert odd == {k for k in range(1, order, 2) if k+1 not in irregular}
    assert even == {k for k in range(0, order, 2) if k+2 not in irregular}
    assert order//2 - 2*len(irregular) >= 2
    return odd, even


def valuation(value, p):
    if value == 0:
        return inf
    count = 0
    while value % p == 0:
        value //= p
        count += 1
    return count


def power_mod(base, exponent, modulus):
    result = fmpz_poly([1])
    while exponent:
        if exponent % 2:
            result = result*base % modulus
        base = base*base % modulus
        exponent //= 2
    return result


def trace_product(left, right, p):
    # Tr(T^a) equals p-1 at a=0 modulo p, and -1 otherwise.
    return p*sum(left[j]*right[-j % p] for j in range(p)) - left(1)*right(1)


def nonrational_rows(p, depth, weights):
    g = (p-1)//2
    T = fmpz_poly([0, 1])
    modulus = T**p-1
    uniformizer = 2-T-T**(p-1)
    exponent = (depth*p-2*(p-1))//2
    x = power_mod(uniformizer, exponent, modulus)*(1+uniformizer) % modulus
    x_squared = x*x % modulus
    scaled_units = []
    for i in range(1, g+1):
        coefficients = [-p] + [0]*(p-1)
        for a in range(1, p):
            coefficients[a*i % p] = -2*a
        scaled_units.append(fmpz_poly(coefficients))
    squares = [u*u % modulus for u in scaled_units]
    delta = Fraction(2*exponent, p-1)
    odd_rows = even_rows = 0
    for unit, square in zip(scaled_units, squares):
        odd_left = x*unit % modulus
        even_left = x_squared*square % modulus
        odd = [valuation(trace_product(odd_left, v, p), p)-2 for v in scaled_units]
        even = [trace_product(even_left, v, p) for v in squares]
        difference_orders = [valuation(a-even[0], p)-4 for a in even]
        assert min(difference_orders) >= 2*delta-Fraction(4, p-1)
        odd_rows += min(odd) < delta+2
        even_rows += min(difference_orders) < 2*delta+2
    odd, even = weights
    assert odd_rows >= sum((-depth-k) % (p-1) in odd for k in odd)
    assert even_rows >= sum((-2*depth-k) % (p-1) in even-{0} for k in even)
    return 2*g*g


def quintic_quadric():
    T = fmpq_poly([0, 1])
    phi = 1+T+T**2+T**3+T**4
    units = [None]
    for i in range(1, 5):
        units.append((-1-sum(2*a*T**(i*a) for a in range(1, 5))/5) % phi)
    u, v = units[1:3]
    assert (u*u+v*v+2) % phi == 0
    assert (5*u*u*v*v-1) % phi == 0
    assert (5*u*v*(v*v-u*u)+4) % phi == 0
    for first, second in ((125*u, 125*v), (T+2, T**2+1), (u*v-1, u+v)):
        values = {b: (1+units[b]*first)*(1+units[2*b % 5]*second) % phi
                  for b in range(1, 5)}
        s1, s2 = (values[1]+values[4])/2, (values[2]+values[3])/2
        t1, t2 = (values[1]-values[4])/2, (values[2]-values[3])/2
        assert (5*(s1**2-s2**2)-(t1**2-t2**2-4*t1*t2)) % phi == 0
    scale = 2**100
    residual = (5*((scale+1)**2-4)-(scale-1)**2)//4
    assert residual == (scale-1)*(scale+4) != 0
    discriminant_part = scale**2+3*scale+1
    assert isqrt(discriminant_part) == scale+1
    assert 5*discriminant_part % 8 == 5
    assert valuation(scale-1, 5) == 3
    # Each cross-ratio triple includes the zero label when appropriate.
    # Work with z in homogeneous coordinates to avoid field inversions.
    z_num, z_den = 1+125*u, 1-125*u
    for b, c, d in permutations(range(5), 3):
        B, C, D = T**b, T**c, T**d
        first = (C-D)*(z_num-B*z_den) % phi
        second = (B-C)*(z_num-D*z_den) % phi
        common = (B-D)*(z_num-C*z_den) % phi
        assert first+second == common != 0
        conjugate = T**4
        assert (first(conjugate)*common-common(conjugate)*first) % phi == 0


if __name__ == "__main__":
    primes = list(primerange(5, 1000))
    weights = {p: character_weights(p) for p in primes}
    traces = sum(nonrational_rows(p, n, weights[p])
                 for p in (5, 7, 11, 37, 59, 67) for n in (4, 6))
    quintic_quadric()
    print(f"{len(primes)} character tables, {traces} exact half-trace entries, "
          "quintic Segre equation and excluded ideal tuple verified.")

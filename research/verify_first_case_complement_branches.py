"""Exact cross-coordinate norms, and local Fermat lifts on a complementary branch."""

from math import lcm
from sympy import Poly, cyclotomic_poly, factorint, isprime, symbols


def split_part(value, p):
    factors = factorint(abs(int(value)))
    product = 1
    for prime, exponent in factors.items():
        assert isprime(prime)
        if prime % p**2 == 1:
            product *= int(prime)**exponent
    return product


def collision_bounds(p):
    x = symbols("x")
    phi = Poly(cyclotomic_poly(p, x), x)
    def reduced_power(expr):
        return (Poly(expr, x).rem(phi)**p).rem(phi)
    bound = 1
    for d in range(1, p):
        element = (reduced_power(1+x-x**d) + reduced_power(1-x+x**d)
                   - reduced_power(1+x+x**d))
        bound = lcm(bound, split_part(phi.resultant(element), p))
    shifted = Poly(phi.as_expr().subs(x, x-1), x)
    return bound, split_part(phi.resultant(shifted), p)


def lift(function, root, prime, depth):
    step = prime
    assert function(root, step) % step == 0
    for _ in range(1, depth):
        mod = step * prime
        val = function(root, mod) % mod
        derivative = ((function(root+step, mod) - val) // step) % prime
        root += step * ((-val // step) * pow(derivative, -1, prime) % prime)
        assert function(root, mod) % mod == 0
        step = mod
    return root


def local_branch(p, prime, xi0, t0, weight):
    depth = weight + 2
    modulus = prime**depth
    xi = lift(lambda x, mod: pow(x, p*p, mod)-1, xi0, prime, depth)
    zeta = pow(xi, p, modulus)
    assert zeta % prime != 1 and pow(1-zeta, (prime-1)//p, prime) != 1
    b = prime**weight
    def fermat(t, mod):
        return pow(t, p, mod) + pow(1-t, p, mod) + pow(-zeta+b-t, p, mod)
    t = lift(fermat, t0, prime, depth)
    yj = -zeta + b
    xj = lift(lambda x, mod: pow(x, p, mod)-yj, -xi0, prime, depth)
    yi = 1-zeta+b-2*t
    start = next(x for x in range(1, prime) if pow(x, p, prime) == yi % prime)
    xi_side = lift(lambda x, mod: pow(x, p, mod)-yi, start, prime, depth)
    coords = (t, 1-t, yj-t)
    for i, root in enumerate((xi_side, xj, 1)):
        assert (sum(coords)-coords[i]-pow(root, p, modulus)) % modulus == 0
    assert (pow(xj, p, modulus)+zeta) % modulus == b
    a, side_b, side_c = coords
    u, w = a + side_b, a + side_c
    midpoint = a*a - side_b*side_c
    numerator = side_b*w*w + side_c*u*u
    match = prime**weight
    twin = w*a*pow(midpoint, -1, match) % match
    assert ((1-zeta-2*twin)*u*midpoint + numerator) % match == 0
    assert pow(1-zeta-2*twin, (prime-1)//p, prime) != 1


def valuation(n, prime):
    assert n != 0
    exponent = 0
    while n % prime == 0:
        n //= prime
        exponent += 1
    return exponent


def power_root(value, exponent, prime, digits, seed):
    # When exponent equals the residue prime, retain the extra equation digit.
    ram = prime if exponent == prime else 1
    root, step = seed % prime, prime
    assert (pow(root, exponent, step*ram) - value) % (step*ram) == 0
    for _ in range(1, digits):
        mod = step * ram * prime
        error = (pow(root, exponent, mod) - value) % mod
        derivative = (exponent//ram) * pow(root, exponent-1, prime)
        root += step * (-(error//(step*ram)) * pow(derivative, -1, prime) % prime)
        assert (pow(root, exponent, mod) - value) % mod == 0
        step *= prime
    return root


def common_depth(p, prime, weight):
    digits = 3*weight + 8
    modulus = prime**digits
    if prime == 3:
        b = 1 + 3*weight
        expected = 1 + valuation(p-1, 3)
        seed = 1
    else:
        cubic = next(x for x in range(2, prime) if (x*x+x+1) % prime == 0)
        omega = lift(lambda x, mod: x*x+x+1, cubic, prime, digits+2)
        b = omega + prime**weight
        expected = 2*weight + valuation(p-1, prime) if p % 3 == 1 else weight
        seed = cubic*cubic
    c = power_root(-1-b**p, p, prime, digits, seed)
    s = 1 + b + c
    assert valuation(s, prime) == expected
    assert min(valuation(s, prime), valuation(b+c+b*c, prime)) == (1 if prime==3 else weight)
    if p != prime:
        return
    # Compute both original cofactors independently as roots of the integer equations.
    def cofactor(a):
        target_modulus = modulus * prime
        target = pow(a, p, target_modulus) * pow(a-s, -1, target_modulus)
        return power_root(target, p, prime, digits, 1)
    ra, rb = cofactor(1), cofactor(b)
    assert valuation(rb-ra, p) == weight-1
    z = (pow(rb * pow(ra, -1, modulus), p, modulus) - 1) % modulus
    plog = z - z*z*pow(2, -1, modulus)
    assert (2*(p-1)*s - omega**2*plog**2) % p**(3*weight) == 0


def midpoint_branch(p, prime, y, xi, weight):
    digits = weight + 3
    modulus = prime**digits
    eta = power_root(1, 3*p*p, prime, digits, y)
    r = pow(eta, -p, modulus)
    a = pow(1+r, -1, modulus)
    b = a*r + prime**weight
    c = power_root(-a**p-b**p, p, prime, digits, a*pow(r, -1, prime))
    assert valuation(a*a-b*c, prime) == weight
    roots = [power_root(v, p, prime, digits, seed)
             for v,seed in [(b+c,xi), (a+c,y), (a+b,1)]]
    rb, rc = -b*pow(roots[1], -1, modulus), -c*pow(roots[2], -1, modulus)
    ratio = rb * pow(rc, -1, modulus)
    assert (ratio - pow(eta, -2*p-1, modulus)) % prime**weight == 0
    actual_y = roots[1] * pow(roots[2], -1, modulus) % modulus
    assert valuation(actual_y-eta, prime) == weight
    phase = pow(eta, p, modulus)
    cubic = pow(phase, p, modulus)
    slope = 1-p*cubic**2 + phase*(cubic-p*cubic**2)
    # Checking modulo the available digits also handles an identically zero difference.
    extra = min(weight, digits-weight)
    rho_delta = (ratio - pow(eta, -2*p-1, modulus)) % modulus
    from math import gcd
    assert gcd(prime**extra, rho_delta//prime**weight) == gcd(prime**extra, slope)
    order = p*p if p % 3 == 1 else 3*p*p
    assert pow(ratio, order, prime**weight) == 1
    for divisor in factorint(order):
        assert pow(ratio, order//divisor, prime) != 1
    for k in (1,2):
        value = pow(ratio, weight*(prime-1)//p**k, prime)
        unit_root = pow(eta, 3*p**(2-k), prime)
        assert value == pow(unit_root, -(2*p+1)*((prime**weight-1)//(3*p*p)), prime)


if __name__ == "__main__":
    for p, expected in [(5, 2254801), (7, 867884729447)]:
        assert collision_bounds(p) == (expected, 1)
    for parameters in [(5,251,123,111), (7,1667,1366,1067), (11,727,288,49)]:
        for weight in (1,2,4):
            local_branch(*parameters, weight)
    print("Two exact resultant bounds and nine non-splitting local Fermat lifts verified.")
    for p, prime in [(5,7), (13,7), (43,7), (883,7), (5,3), (19,3),
                     (109,3), (7,7), (13,13), (19,19), (37,37)]:
        for weight in (2,3,4):
            common_depth(p, prime, weight)
    for data in [(5,601,9,43), (7,883,740,37), (11,727,625,68), (13,10141,8530,537)]:
        for weight in (1,2,4):
            midpoint_branch(*data, weight)
    print("Verified 33 common-factor lifts and 12 midpoint lifts with their weighted symbols.")
    x = symbols("x")
    witnesses = []
    for p in (5, 7, 11, 13):
        norm = abs(Poly(cyclotomic_poly(3*p, x), x).resultant(
            Poly(1-p*x**(2*p) + x*(x**p-p*x**(2*p)), x)))
        for prime in factorint(norm):
            assert isprime(prime)
            if prime % (3*p*p) == 1:
                witnesses.append((p, int(prime)))
    assert witnesses == [(11, 4283401)]
    p, prime = witnesses[0]
    for omega in (147235, 4136165):
        assert (omega**2 + omega + 1) % prime == 0
        phase = -(1-p*omega**2) * pow(omega-p*omega**2, -1, prime) % prime
        assert pow(phase, p, prime) == omega
        third_sum = (1+phase**2) * pow(1+phase, -1, prime)
        assert pow(third_sum, (prime-1)//p, prime) == 352484
    print("The three side powers eliminate the only possible excess prime for p=5,7,11,13.")

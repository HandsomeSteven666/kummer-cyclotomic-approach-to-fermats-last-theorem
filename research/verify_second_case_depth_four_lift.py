"""Check local digit formulas and semilinear readings for the depth-four lift."""

from itertools import product
from math import comb, isqrt, prod

from flint import fmpz_mod_poly_ctx, fq_default_ctx


def principal_pth_root(target, p, precision):
    """Recover a root congruent to 1 mod p, to precision p**precision."""
    assert target % (p * p) == 1
    root = 1
    for k in range(1, precision):
        step = p ** (k + 1)
        digit = (target - pow(root, p, p * step)) // step % p
        root += digit * p**k
    assert pow(root, p, p ** (precision + 1)) == target % p ** (precision + 1)
    return root


def check_integer_digits(p, h, seed, n_unit):
    precision = 2 * h + 4
    modulus = p**precision
    a = 1 + p**4 * seed
    n = p**h * n_unit
    s = n**p // p
    b = s - a
    target = sum(
        comb(p, k) // p * (-a)**(p - k) * s**(k - 1) for k in range(1, p)
    ) + s**(p - 1) // p
    central = principal_pth_root(target, p, precision)
    c = -n * central
    m = principal_pth_root(a + c, p, precision)
    v = -principal_pth_root(-b - c, p, precision)
    sides = (b * pow(-m, -1, modulus), a * pow(-v, -1, modulus))
    sides = tuple(w % modulus for w in sides)
    ratios = tuple(w * pow(central, -1, modulus) % modulus for w in sides)
    first_scale = p ** (h - 1)
    second_scale = p ** (2 * h - 1)
    c_unit = c // p**h
    for coord, ratio in zip((a, b), ratios):
        expected = -c_unit * pow(coord, -1, p) % p
        assert (ratio - 1) % (p * first_scale) == first_scale * expected
        inv_two = pow(2, -1, modulus)
        argument = c * pow(coord, -1, modulus) % modulus
        omega_two = pow(2, p ** (precision - 1), modulus)
        projected_series = argument - omega_two * inv_two * argument**2
        log_ratio = (ratio - 1) - inv_two * (ratio - 1)**2
        correction = (omega_two - 1) * inv_two * argument**2
        assert (-projected_series - p * log_ratio - correction) % p ** (2 * h + 1) == 0
    opposed = sides[0] * pow(sides[1], -1, modulus)
    assert (opposed - 1) % (p * first_scale) == (
        first_scale * (-2 * c_unit * pow(a, -1, p) % p)
    )
    assert (prod(ratios) - 1) % (p * second_scale) == (
        second_scale * (-c_unit**2 * pow(a * b, -1, p) % p)
    )
    if h == 4:
        assert all(w % p**3 == 1 for w in (*sides, central))
        assert len({(w - 1) // p**3 % p for w in (*sides, central)}) == 3


def small_prime(n):
    return n > 2 and n % 2 == 1 and all(n % d for d in range(3, isqrt(n) + 1, 2))


def unit_root(ell, order, p):
    roots = (pow(base, (ell - 1) // order, ell) for base in range(2, ell))
    return next(root for root in roots if pow(root, order // p, ell) != 1)


def check_frobenius(p, ell, residue_degree):
    order = p**3
    if residue_degree == 1:
        field = fq_default_ctx(ell, 1)
        xi = field(unit_root(ell, order, p))
    else:
        base_root = unit_root(ell, p * p, p)
        modulus = fmpz_mod_poly_ctx(ell)([-base_root] + [0] * (p - 1) + [1])
        field = fq_default_ctx(modulus=modulus)
        xi = field.gen()
    assert xi**order == 1 and xi**(order // p) != 1
    orbit_size = p * p
    twists = [pow(t, orbit_size, order) for t in range(1, p)]
    action = [pow(1 + p, j, order) for j in range(orbit_size)]
    coefficients = [pow(t, -1, order) for t in action]
    units = [prod(1 - xi**(d * t % order) for d in twists) for t in action]
    shift = action.index(ell % order)
    exponents = [ell * u - coefficients[(i - shift) % orbit_size] for i, u in enumerate(coefficients)]
    assert all(power % order == 0 for power in exponents)
    residue = prod(unit**(power // order) for unit, power in zip(units, exponents))
    index = next(k for k in range(order) if xi**k == residue)
    value = index * pow(ell, -1, order) % order
    radicand = prod(unit**u for unit, u in zip(units, coefficients))
    upper_value = radicand**((ell**residue_degree - 1) // order)
    assert upper_value == xi**(residue_degree * value)
    if residue_degree == p:
        assert xi**(residue_degree * (value + p**2)) == upper_value
        assert xi**(ell * (value + p**2)) != residue


def check_norm_operator(p):
    for size in range(1, p + 1):
        for position in range(size):
            vector = tuple(int(j == position) for j in range(size))
            orbit = vector
            norm = [0] * size
            for _ in range(p):
                norm = [(a + b) % p for a, b in zip(norm, orbit)]
                orbit = tuple((a + b) % p for a, b in zip(orbit, (0, *orbit[:-1])))
            expected = (0,) * min(size, p - 1) + vector[:max(0, size - p + 1)]
            assert tuple(norm) == expected
    return p * (p + 1) // 2


def main():
    cases = 0
    norms = 0
    fibers = 0
    for p in (5, 7, 11, 13, 17, 19):
        for h, seed, n_unit in product((3, 4, 5), range(-3, 4), (1, 2, 3, 4)):
            check_integer_digits(p, h, seed, n_unit)
            cases += 1
        norms += check_norm_operator(p)
    for p, degree in product((5, 7, 11), (1, None)):
        modulus = p**3 if degree == 1 else p**2
        candidates = (1 + k * modulus for k in range(1, 400) if degree == 1 or k % p)
        primes = [ell for ell in candidates if small_prime(ell)][:3]
        assert len(primes) == 3
        for ell in primes:
            check_frobenius(p, ell, 1 if degree == 1 else p)
            fibers += 1
    print(f"Local models: {cases}; third-layer residue readings: {fibers}; norm vectors: {norms}")


if __name__ == "__main__":
    main()

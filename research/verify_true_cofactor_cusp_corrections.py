"""Check the marked valuations from local Fermat points, without global FLT."""

from math import isqrt


def is_prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n) + 1))


def lift_root(value, initial, p, q, precision):
    """Lift a specified simple root modulo q to q**precision."""
    x = initial
    exponent = 1
    assert pow(x, p, q) == value % q
    while exponent < precision:
        exponent = min(2 * exponent, precision)
        modulus = q**exponent
        derivative = p * pow(x, p - 1, modulus)
        x = (x - (pow(x, p, modulus) - value) * pow(derivative, -1, modulus)) % modulus
    assert pow(x, p, q**precision) == value % q**precision
    return x


def valuation(residue, q, precision):
    for depth in range(precision):
        if residue % q:
            return depth
        residue //= q
    return precision


def check_cusps(p, q, w):
    precision = 4 * w + 7
    modulus = q**precision
    t = q**w
    root = next(i for i in range(2, q) if pow(i, p, q) == 1)
    root = lift_root(1, root, p, q, precision)
    marks = [pow(root, j, modulus) for j in range(p)]
    z = lift_root(1 + t**p, 1, p, q, precision)
    m = lift_root(1 + t, 1, p, q, precision)
    v_unit = lift_root(z - t, 1, p, q, precision)
    unit_power = sum(pow(z, j, modulus) for j in range(p)) * pow(p, -1, modulus)
    unit = lift_root(unit_power, 1, p, q, precision)
    for e, epsilon in enumerate(marks):
        v = -epsilon * v_unit
        for r, rho in enumerate(marks):
            numerator = p * rho * unit * (m + v)
            # Difference x-zeta^i after multiplication by 2t.
            depths = [valuation((numerator - 2 * t * mark) % modulus, q, precision)
                      for mark in marks]
            for i in range(2, p):
                correction = 2 * w * ((e == 0 and r == i) - (e == 0 and r == 1))
                assert depths[i] - depths[1] == correction
            if e == 0 and r:
                assert depths[r] - w == 2 * w
    return p * p


def find_external_point(p, bound):
    """Seek a smooth noncuspidal finite-field point with x a primitive root."""
    for q in range(2 * p + 1, bound + 1, 2 * p):
        if not is_prime(q):
            continue
        roots = {}
        for x in range(1, q):
            roots.setdefault(pow(x, p, q), []).append(x)
        marks = set(roots[1]) - {1}
        for t in range(1, q):
            # a=1, c=t, a,b,c,m,v,n all units.
            for b in roots.get((-1 - pow(t, p, q)) % q, []):
                for m in roots.get((1 + t) % q, []):
                    for v in roots.get((b + t) % q, []):
                        for n in roots.get((p * (1 + b)) % q, []):
                            x = (-p * (m + v) * pow(2 * n, -1, q)) % q
                            if x not in marks:
                                continue
                            # Differentiate b^p=-1-t^p, m^p=1+t,
                            # v^p=b+t, n^p=p(1+b) along this branch.
                            db = -pow(t, p - 1, q) * pow(pow(b, p - 1, q), -1, q)
                            dm = pow(p * pow(m, p - 1, q), -1, q)
                            dv = (1 + db) * pow(p * pow(v, p - 1, q), -1, q)
                            dn = db * pow(pow(n, p - 1, q), -1, q)
                            if ((dm + dv) * n - (m + v) * dn) % q:
                                return q, t, b, m, v, n, x
    raise AssertionError(f"No example through {bound}")


def check_external_lifts(p, point, depth):
    """Lift a fixed marked smooth external branch to any specified multiplicity."""
    q, t0, b0, m0, v0, n0, x0 = point
    precision = depth + 2
    modulus = q**precision
    mark = lift_root(1, x0, p, q, precision)
    target = (mark + q**depth) % modulus

    def branch(t):
        b = lift_root(-1 - pow(t, p, modulus), b0, p, q, precision)
        m = lift_root(1 + t, m0, p, q, precision)
        v = lift_root(b + t, v0, p, q, precision)
        n = lift_root(p * (1 + b), n0, p, q, precision)
        return (-p * (m + v) * pow(2 * n, -1, modulus)) % modulus

    derivative = ((branch(t0 + q) - branch(t0)) // q) % q
    assert derivative
    t = t0
    for d in range(1, precision):
        difference = (branch(t) - target) % modulus
        assert difference % (q**d) == 0
        t += q**d * (-(difference // q**d) * pow(derivative, -1, q) % q)
    x = branch(t)
    assert x == target
    assert valuation(sum(pow(x, j, modulus) for j in range(p)), q, precision) == depth
    for b_index in range(1, p):
        chosen_root = pow(mark, pow(b_index, -1, p), modulus)
        depths = [valuation((x - pow(chosen_root, i, modulus)) % modulus, q, precision)
                  for i in range(1, p)]
        assert depths == [depth * (i == b_index) for i in range(1, p)]


def wild_unit_root(value, p, precision):
    """Root in 1+p Z_p of an input in 1+p^2 Z_p, modulo p^precision."""
    assert value % (p * p) == 1
    x = 1
    for d in range(1, precision):
        step = p**d
        error = (pow(x, p, step * p * p) - value) % (step * p * p)
        assert error % (step * p) == 0
        x += step * (-(error // (step * p)) % p)
    assert (pow(x, p, p**(precision + 1)) - value) % p**(precision + 1) == 0
    return x


def check_zero_phase(p, h):
    t = p**h
    precision = 4 * h + 7
    z = wild_unit_root(1 + t**p, p, precision + 3)
    m = wild_unit_root(1 + t, p, precision)
    v_unit = wild_unit_root(z - t, p, precision)
    unit_sum = sum(pow(z, j, p**(precision + 2)) for j in range(p))
    assert unit_sum % p == 0
    central_unit = wild_unit_root(unit_sum // p, p, precision)
    numerator = p * central_unit * (m - v_unit)
    assert numerator % t == 0
    modulus = p**(precision - h)
    x = (numerator // t) * pow(2, -1, modulus) % modulus
    assert valuation(x - 1, p, precision - h) == 2 * h - 2


def check_mod_p_squared(p):
    modulus = p**2
    # Both possible denominator factors are tested at base-2 Wieferich primes.
    scales = [scale for scale in (1, 2) if pow(scale, p - 1, modulus) == 1]
    for scale in scales:
        for beta in range(min(p, 20)):
            for delta in range(min(p, 20)):
                b_factor, d_factor = 1 + p * beta, 1 + p * delta
                w = pow(scale * d_factor, p - 1, modulus) * pow(b_factor, -2, modulus)
                assert (w * b_factor**2 * d_factor) % modulus == 1
                assert (w % modulus == 1) == ((2 * beta + delta) % p == 0)
    return len(scales)


if __name__ == "__main__":
    branches = 0
    for prime in (5, 7, 11, 13):
        q = next(q for q in range(2 * prime + 1, 2000, 2 * prime) if is_prime(q))
        for w in (1, 2, 3):
            branches += check_cusps(prime, q, w)
    print(f"All {branches} central branch/depth pairs have the predicted correction.")
    for prime in (5, 7):
        point = find_external_point(prime, 10_000)
        print(f"p={prime}, (q,t,b,m,v,n,x)={point}")
        for exponent in (1, prime, prime**2):
            check_external_lifts(prime, point, exponent)
        print(f"All {prime - 1} marks agree at multiplicities 1, {prime}, {prime**2}.")
    for prime in (5, 7, 11, 13, 37):
        for depth in (3, 4, 7):
            check_zero_phase(prime, depth)
    for prime in (5, 7, 11, 13, 37, 59, 1093, 3511):
        assert check_mod_p_squared(prime) == (2 if prime in (1093, 3511) else 1)
    print("All 15 wild zero-phase lifts and eight prime-square support tests passed.")

"""Check the explicit conductor ideal, its signs, and the cyclotomic correction."""

from math import factorial, gcd, isqrt
from flint import arb
from sympy import Poly, Symbol, cyclotomic_poly, isprime, n_order, primerange, primitive_root, resultant
from verify_colliding_coordinate_ring_class_character import pth_root_unit


def symbol(value, p):
    residue = pow(value % p, (p - 1) // 2, p)
    assert residue in (1, p - 1)
    return 1 if residue == 1 else -1


def horner(coefficients, x, modulus):
    value = 0
    for coefficient in coefficients:
        value = (value * x + coefficient) % modulus
    return value


def tame_pair(a, unit_a, b, unit_b, p):
    return symbol(-1, p) ** (a * b) * symbol(unit_a, p) ** b * symbol(unit_b, p) ** a


def verify(p):
    variable = Symbol("t")
    e = int(n_order(2, p))
    coefficients = list(map(int, Poly(cyclotomic_poly(e, variable), variable).all_coeffs()))
    degree = len(coefficients) - 1
    derivative_coefficients = [a * (degree - i) for i, a in enumerate(coefficients[:-1])]
    derivative = horner(derivative_coefficients, 2, p)
    norm = int(cyclotomic_poly(e, 2))
    U = norm
    c = 0
    while U % p == 0:
        U //= p
        c += 1
    W, remainder = divmod(2 ** (p - 1) - 1, p ** c)
    assert c and remainder == 0 and W % p
    correction = symbol(2 * (-1) ** c * W, p)
    assert correction == symbol((-1) ** (c - 1) * U * derivative, p)
    if c == 1:
        return False

    root = pth_root_unit(2, p, c + 2)
    first_digit = ((2 ** (p - 1) - 1) // p**2) % p
    assert (root - 2) // p % p == -2 * first_digit % p
    value0 = horner(coefficients, root, p ** (c + 1))
    assert value0 % p ** (c - 1) == 0
    unit0 = value0 // p ** (c - 1)
    assert unit0 % p == U % p
    leading = (pow(-root, p - 1, p) * pow(factorial(p - 1) % p, -1, p)) % p
    assert leading == p - 1
    assert (root - 2 + 1) % p == 1
    assert -root % p == -2 % p
    for local_unit in range(1, p):
        marked_sign = tame_pair(1, local_unit, 1, -root, p)
        assert marked_sign == symbol(2 * local_unit, p)
        left = tame_pair(1, 1, c - 1, unit0, p)
        right = tame_pair(1, local_unit, 1, -root * derivative, p)
        assert left * right == marked_sign * correction
        for k in (1, 2, 3, 5):
            local_root = -pow(root, -2 * k, p) % p
            leading_unit = -2 * k * local_root % p
            assert symbol(leading_unit * local_unit, p) == marked_sign * symbol(k, p)
    print(p, e, c, W % p, U % p, correction, "local unit classes tested:", p - 1)
    return True


def gaussian_power(a, b, p):
    real, imaginary = 1, 0
    for _ in range(p):
        real, imaginary = a * real - b * imaginary, a * imaginary + b * real
    return real, imaginary


def check_global_models():
    p = 11
    x = Symbol("x")
    d = 4
    odd = 2 * d * pow(2, -(2 * p + 1), p) % p
    if odd % 2 == 0:
        odd += p
    a, b = 2 ** (2 * p + 1) * odd, p
    real, imaginary = gaussian_power(a, b, p)
    m = real // d**p
    B = a*a + b*b
    assert gcd(real, imaginary) == 1 and real == m * d**p
    assert m % 4 == 2 and (m - (a * pow(d, -1, p**3))**p) % p**3 == 0
    assert resultant(x**p - m, B - d*d*x*x, x) == imaginary**2
    assert B % 8 == 1 and d*d % 8 == 0
    assert (a * pow(d, -1, p)) % p == 2

    q, A = 7, 13
    m = A**p - p**3*q**2
    assert int(n_order(q, p)) == p - 1 and m % 4 == 2 and gcd(m, q) == 1
    assert (m - A**p) % p**3 == 0 and A % p == 2
    assert resultant(x**p - m, A - x, x) == p**3*q**2
    assert symbol(-1, p) == -1
    print("Pure-field models with opposite global behavior, p=11: exact resultants verified.")


def check_coefficient_bounds():
    for p in (11, 17, 1093, 3511):
        g = (p - 1) // 2
        field_disc = 2**(p-1) * p**(p-2)
        assert (p*p * field_disc) == 4**g * p**p
        arch_bound = p * (4 / arb.pi()) ** (arb(p-1)/p)
        assert p < arch_bound < arb(4)*p/3
        print("Conjugate bound for a ramified strict character at", p, ":", arch_bound)

        # Finite-field Fourier orthogonality verifies the coefficient and
        # Plancherel normalizations at the actual dimension p.
        q = next(k*p + 1 for k in range(2, 1000, 2) if isprime(k*p + 1))
        root = pow(int(primitive_root(q)), (q-1)//p, q)
        assert root != 1 and pow(root, p, q) == 1
        sample = {1: -1, g: 2, p-1: 3}
        sample[0] = -sum(c * pow(2, i, p) for i, c in sample.items()) % p
        assert sum(c * pow(2, i, p) for i, c in sample.items()) % p == 0
        assert 9 * sum(c*c for c in sample.values()) < 16*p*p
        values = [sum(c * pow(root, (i*t) % p, q) for i, c in sample.items()) % q
                  for t in range(p)]
        for i in (*sample, 2):
            recovered = sum(v * pow(root, (-t*i) % p, q) for t, v in enumerate(values))
            assert recovered % q == p * sample.get(i, 0) % q
        diagonal = sum(c*c for c in sample.values())
        assert p * diagonal % q == sum(v * values[-t] for t, v in enumerate(values)) % q


def check_linear_radicands(p):
    limit = (16*p*p - 1)//9
    bound = isqrt(limit)
    candidates = []
    for b in range(-bound, bound+1):
        if not b:
            continue
        a_bound = isqrt(limit-b*b)
        start = (-2*b + a_bound) % p - a_bound
        for a in range(start, a_bound+1, p):
            a0, b0 = a, b
            while a0 % p == b0 % p == 0:
                a0 //= p
                b0 //= p
            if (a0+2*b0) % p == 0 and b0 % p != 0:
                candidates.append((a, b))
    count = len(candidates)
    for q in primerange(3, 100):
        squares = {a*a % q for a in range(q)}
        powers = [pow(a, p, q) for a in range(q)]
        candidates = [(a, b) for a, b in candidates
                      if (powers[a % q]+2*powers[b % q]) % q in squares]
        if not candidates:
            break
    expected = {1093: (5686, 61), 3511: (18280, 97)}
    assert not candidates and (count, q) == expected[p]
    print("Linear radicands at", p, ":", count, "excluded using primes through", q)


def check_quadratic_radicands():
    import numpy as np
    from numba import njit

    primes = np.array(list(primerange(3, 128)), dtype=np.int64)
    offsets = np.append(np.int64(0), np.cumsum(primes**3))

    def square_table(q, p):
        residues = np.arange(q, dtype=np.int64)
        squares = np.zeros(q, dtype=bool)
        squares[residues**2 % q] = True
        powers = np.array([pow(i, p, q) for i in range(q)])
        # U_n, U_{n+1}, P^n for all pairs S,P, where U_n is the
        # sum of the n-th powers of the roots of X^2-SX+P.
        S = residues[:, None]
        P = residues[None, :]
        x, y, power = 2, S, 1
        for bit in bin(p)[2:]:
            even = (x*x-2*power) % q
            odd = (x*y-S*power) % q
            next_even = (y*y-2*power*P) % q
            power = power*power % q
            if bit == "1":
                x, y, power = odd, next_even, power*P % q
            else:
                x, y = even, odd
        a, b, c = residues[:, None, None], residues[None, :, None], residues[None, None, :]
        norms = (powers[a]+4*powers[c]-2*x[(-b) % q, a*c % q]) % q
        return squares[norms].ravel()

    @njit
    def integer_sqrt(n):
        h = int(np.sqrt(n))
        while h*h > n:
            h -= 1
        while (h+1)*(h+1) <= n:
            h += 1
        return h

    @njit
    def sieve(p, moduli, starts, allowed):
        limit = (16*p*p-1)//9
        bound = integer_sqrt(limit)
        count = 0
        survivors = []
        for c in range(-bound, bound+1):
            if c == 0:
                continue
            for ell in range(-6, 7):
                h = ell*p-4*c
                disc = 5*(limit-c*c)-h*h
                if disc < 0:
                    continue
                root = integer_sqrt(disc)
                for b in range(-((root-2*h)//5), (2*h+root)//5 + 1):
                    a = h-2*b
                    aa, bb, cc = a, b, c
                    while aa % p == bb % p == cc % p == 0:
                        aa //= p
                        bb //= p
                        cc //= p
                    if (aa+2*bb+4*cc) % p or (bb+4*cc) % p == 0:
                        continue
                    count += 1
                    for i, q in enumerate(moduli):
                        index = ((a % q)*q+(b % q))*q+c % q
                        if not allowed[starts[i]+index]:
                            break
                    else:
                        survivors.append((a, b, c))
        return count, survivors

    def norm(a, b, c, p):
        previous, current = 2, -b
        for _ in range(1, p):
            previous, current = current, -b*current-a*c*previous
        return a**p+4*c**p-2*current

    x = Symbol("x")
    for a, b, c in ((2, -3, 1), (3, 0, -2), (0, 2, 7)):
        assert norm(a, b, c, 11) == resultant(x**11-2, a+b*x+c*x*x, x)
    for p, expected in ((1093, (11813584, 2, 137)), (3511, (122016050, 3, 149))):
        allowed = np.concatenate([square_table(int(q), p) for q in primes])
        for a, b, c in ((12, -4, 0), (-9, 15, 6), (0, 11, -3), (16, -8, 1)):
            value = norm(a, b, c, p)
            for start, prime in zip(offsets, primes):
                q = int(prime)
                key = ((a % q)*q+(b % q))*q+c % q
                assert allowed[start+key] == (pow(value % q, (q-1)//2, q) != q-1)
        count, survivors = sieve(p, primes, offsets, allowed)
        witnesses = []
        for a, b, c in survivors:
            value = norm(a, b, c, p)
            witnesses.append(next(q for q in primerange(3, 150)
                                  if pow(value % q, (q-1)//2, q) == q-1))
        assert (count, len(survivors), max(witnesses)) == expected
        print("Quadratic radicands at", p, ":", count, "excluded using primes through", max(witnesses))


if __name__ == "__main__":
    primes = list(primerange(11, 500)) + [1093, 3511]
    print("Digit formulas checked:", len(primes), "Wieferich completions:", sum(verify(p) for p in primes))
    check_global_models()
    check_coefficient_bounds()
    for p in (1093, 3511):
        check_linear_radicands(p)
    check_quadratic_radicands()

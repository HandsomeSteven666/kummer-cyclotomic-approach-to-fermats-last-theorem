"""Exact checks of (H4)–(H6) in INDEPENDENT_PROOF_GAP_AUDIT.md."""

from math import comb, gcd

from sympy import cyclotomic_poly, resultant, symbols


def check_signed_expansions():
    coordinates = (6, 35, -143)
    cofactors = (3, 7, 13)
    checks = 0
    for p in (5, 7, 11, 37, 41):
        error = sum(a**p for a in coordinates)
        for index, (a, cofactor) in enumerate(zip(coordinates, cofactors)):
            gaps = [a + b for j, b in enumerate(coordinates) if j != index]
            partial = 0
            for j in range(p):
                partial += comb(p, j) * (-a)**j * sum(g**(p-j) for g in gaps)
                assert (error - partial) % cofactor**(j+1) == 0
                checks += 1
    return checks


def check_linear_root_divisibility():
    checks = 0
    for p in (5, 7, 11, 37, 41):
        for root, mark in ((3, 1), (p, p)):
            for sign in (-1, 1):
                gap = sign * root**p // mark
                error = root**p + 2**p + (gap - 2)**p
                assert error % root**p == 0
                checks += 1
    return checks


def valuation(value, prime):
    count = 0
    while value % prime == 0:
        count += 1
        value //= prime
    return count


def check_composite_marks():
    checks = 0
    for exponent in (9, 15, 21, 25, 27, 45):
        for root in (4, 9, 15, 35, 66):
            support = [q for q in (2, 3, 5, 7, 11) if root % q == 0]
            mark = 1
            for q in support:
                mark *= q**valuation(exponent, q)
            gap = root**exponent // mark
            assert gap % root == 0
            for sign in (-1, 1):
                power_sum = (sign*gap - 1)**exponent + 1
                for q in support:
                    assert valuation(power_sum, q) == exponent * valuation(root, q)
                checks += 1
    return checks


def phase_at_prime_power(q, exponent, p):
    modulus = q**exponent
    power = (q - 1) * q**(exponent-1) // p
    for seed in range(2, q):
        phase = pow(seed, power, modulus)
        if phase % q != 1:
            assert pow(phase, p, modulus) == 1
            return phase
    raise AssertionError("No nontrivial p-th root of unity")


def check_local_models():
    t = symbols("t")
    checks = 0
    overlaps = 0
    for p, q, other in ((5, 11, 31), (7, 29, 43), (11, 23, 67)):
        determinant = abs(int(resultant(cyclotomic_poly(2*p, t), (1+t)**p+1, t)))
        cofactor = q**2 * other
        first_mod, second_mod = q**(2*p), other**p
        first = phase_at_prime_power(q, 2*p, p)
        second = phase_at_prime_power(other, p, p)
        phase = first + first_mod * ((second-first)*pow(first_mod, -1, second_mod) % second_mod)
        root, gap_a = 2, 1
        height = root * cofactor
        y = height - gap_a
        gap_b_at_full_depth = (height + phase*y) % cofactor**p

        for depth in range(1, p+1):
            gap_b = gap_b_at_full_depth + (cofactor**depth if depth < p else 0)
            x = height - gap_b
            error = x**p + y**p - height**p
            assert error % cofactor**depth == 0
            if depth < p:
                assert gcd(error // cofactor**depth, cofactor) == 1

            gap_sum = gap_a + gap_b
            quotient = (gap_a**p + gap_b**p) // gap_sum
            assert gcd(gap_a * gap_b * gap_sum, cofactor) == 1
            assert quotient % cofactor == 0
            residue = gap_sum * (quotient // cofactor) - p*root*(gap_a**(p-1) + gap_b**(p-1))
            assert (residue % cofactor == 0) == (depth >= 2)
            if depth >= 2:
                assert gcd(quotient // cofactor, cofactor) == 1

            fx = (x+y)**p + (x-height)**p
            fy = (x+y)**p + (y-height)**p
            assert (fx - fy - 2*x**p) % cofactor == 0
            assert gcd(fx - fy, cofactor) == 1
            overlap = gcd(cofactor, fx*fy)
            assert determinant % overlap == 0
            overlaps += overlap > 1
            checks += 1
    return checks, overlaps


def crt(values, moduli):
    product = 1
    for m in moduli:
        product *= m
    total = 0
    for value, m in zip(values, moduli):
        other = product // m
        total += value * other * pow(other, -1, m)
    return total % product


def check_joint_second_layers():
    z = symbols("z")
    checks = 0
    for p, primes in ((5, (11, 31, 41)), (7, (29, 43, 71)), (11, (23, 67, 89))):
        factors = (primes[0]**2, primes[1], primes[2])
        moduli = [r**2 for r in factors]
        product = factors[0] * factors[1] * factors[2]
        bound = abs(int(resultant(cyclotomic_poly(2*p, z), (1+z)**(p-1)-1-z**(p-1), z)))
        for mask in range(8):
            local = []
            for i, (q, r) in enumerate(zip(primes, factors)):
                phase = phase_at_prime_power(q, 4 if i == 0 else 2, p)
                row = [1, 1, 1]
                row[i] = r
                row[(i+2) % 3] = -phase + (0 if mask & (1 << i) else r)
                local.append(row)
            coords = [crt(column, moduli) for column in zip(*local)]
            error = sum(a**p for a in coords)
            total = sum(coords)
            gaps = [total-a for a in coords]
            value = sum(g**p for g in gaps) - total**p
            slope = 2*total**(p-1) - sum(g**(p-1) for g in gaps)
            residues = [(a//r) * pow(product//r, -1, r) for a, r in zip(coords, factors)]
            lift = crt(residues, factors)
            assert all((error % r**2 == 0) == bool(mask & (1 << i))
                       for i, r in enumerate(factors))
            assert value % product == 0
            assert (value + p*product*lift*slope - error) % product**2 == 0
            assert ((value//product + p*lift*slope) % product == 0) == (mask == 7)
            assert bound % gcd(product, slope) == 0
            if mask == 7:
                assert gcd(product, value//product) == gcd(product, slope)
            checks += 1
    return checks


if __name__ == "__main__":
    print("Signed binomial expansions:", check_signed_expansions())
    print("Linear root divisibilities, including wild marks:", check_linear_root_divisibility())
    print("Composite-exponent linear marks:", check_composite_marks())
    models, overlaps = check_local_models()
    print("One-edge lift models:", models)
    print("Models with a nontrivial cross-edge gcd:", overlaps)
    print("Simultaneous second-layer tests at three prescribed moduli:", check_joint_second_layers())

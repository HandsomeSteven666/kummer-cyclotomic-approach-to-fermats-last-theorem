"""A single-prime check in Q(zeta_25) using a p-primary generator and disjoint divisors."""

from math import comb, isqrt, prod
from itertools import permutations

from flint import fmpz_mod_poly_ctx
from sympy import factorint, isprime, primerange, primitive_root

from verify_fermat_root_differences_and_split_support import irregular_weights


P, ORDER, DEGREE, MODULUS = 5, 25, 20, 125
ring = fmpz_mod_poly_ctx(MODULUS)
x = ring.gen()
cyclotomic = sum(x**(5 * i) for i in range(5))
labels = [s for s in range(1, ORDER) if s % P]


def leading(unit):
    """First digit of unit-1 in the 1-zeta basis, modulo (1-zeta)^60."""
    coefficients = [int(unit[i]) for i in range(DEGREE)]
    coefficients[0] -= 1
    digits = []
    for i in range(DEGREE):
        c = (-1)**i * sum(comb(j, i) * coefficients[j] for j in range(i, DEGREE)) % MODULUS
        if c:
            v = 0
            while c % P == 0:
                v += 1
                c //= P
            digits.append((DEGREE * v + i, (-1)**v * c % P))
    return min(digits) if digits else (60, 0)


def unit_basis():
    """Gaussian elimination in successive unit quotients, retaining global unit exponents."""
    pivots = {}
    for pos, s in enumerate(labels):
        unit = (1 + x**s).pow_mod(4, cyclotomic)
        exponents = [int(i == pos) for i in range(len(labels))]
        while unit != 1:
            degree, digit = leading(unit)
            if degree not in pivots:
                inverse = unit.pow_mod(5**6 - 1, cyclotomic)
                assert unit * inverse % cyclotomic == 1
                pivots[degree] = digit, inverse, exponents
                unit = unit.pow_mod(P, cyclotomic)
                exponents = [P * v for v in exponents]
            else:
                other, inverse, vector = pivots[degree]
                multiple = digit * pow(other, -1, P) % P
                unit = unit * inverse.pow_mod(multiple, cyclotomic) % cyclotomic
                exponents = [a - multiple * b for a, b in zip(exponents, vector)]
    return pivots


def primary_generator(t, pivots):
    precision = P**6
    weights = {}
    unit = ring.one()
    for i in range(1, P):
        s = pow(i, P**5, precision)
        coefficient = 4 * (pow(4 * 4 * s**2, -1, precision) % precision)
        weights[s % ORDER] = coefficient
        unit = unit * (1 - t * x**(s % ORDER)).pow_mod(coefficient, cyclotomic) % cyclotomic
    correction = [0] * len(labels)
    while unit != 1:
        degree, digit = leading(unit)
        other, inverse, vector = pivots[degree]
        multiple = digit * pow(other, -1, P) % P
        unit = unit * inverse.pow_mod(multiple, cyclotomic) % cyclotomic
        correction = [a - multiple * b for a, b in zip(correction, vector)]
    # Direct multiplication in the cyclotomic ring, independent of the digit test.
    value = ring.one()
    for s, c in weights.items():
        value = value * (1 - t * x**s).pow_mod(c, cyclotomic) % cyclotomic
    for s, c in zip(labels, correction):
        value = value * (1 + x**s).pow_mod(4 * (c % (P**6)), cyclotomic) % cyclotomic
    assert value == 1
    return weights, correction


def log_root(value, root, modulus, order):
    return {pow(root, i, modulus): i for i in range(order)}[value % modulus]


def evaluate_primary(t, weights, correction, local, q):
    value = prod(pow(1 - t * pow(local, s, q), c, q) for s, c in weights.items()) % q
    for s, c in zip(labels, correction):
        value = value * pow(1 + pow(local, s, q), 4 * c, q) % q
    return value


def check_symbol(t, side, weights, correction):
    ell = sum(t**(5 * j) for j in range(5))
    assert isprime(ell) and (ell - 1) % ORDER == 0 and (ell - 1) % 125
    eta = pow(t, -1, ell)
    assert pow(eta, ORDER, ell) == 1 and pow(eta, P, ell) != 1
    power = (ell - 1) // P
    direct = phase = 0
    for s, coefficient in weights.items():
        local = pow(eta, pow(s, -1, ORDER), ell)
        zeta = pow(local, P, ell)
        w = pow((side - zeta) * pow(side - pow(zeta, -1, ell), -1, ell), power, ell)
        direct += coefficient * log_root(pow(w, (ell - 1) // ORDER, ell), local, ell, ORDER)
        phase += coefficient * log_root(w, zeta, ell, P)
    projected = P * ((ell - 1) // ORDER) * phase % ORDER
    assert projected == direct % ORDER

    reciprocal = 0
    for prime, multiplicity in factorint(sum(side**j for j in range(5))).items():
        q = int(prime)
        assert q % ORDER == 1 and q != ell
        primitive = pow(int(primitive_root(q)), (q - 1) // ORDER, q)
        for emb in labels:
            local = pow(primitive, emb, q)
            zeta = pow(local, P, q)
            sign = int(side % q == zeta) - int(side % q == pow(zeta, -1, q))
            if not sign:
                continue
            y = evaluate_primary(t, weights, correction, local, q)
            symbol = log_root(pow(y, (q - 1) // ORDER, q), local, q, ORDER)
            reciprocal += sign * power * multiplicity * symbol
    assert projected == reciprocal % ORDER
    return projected


def check_jacobi_transpose(t, weights, correction, q):
    ell = sum(t**(5 * j) for j in range(5))
    eta = pow(t, -1, ell)
    primitive = pow(int(primitive_root(q)), (q - 1) // ORDER, q)
    teich = [pow(i, P, ORDER) for i in range(1, P)]
    eigenvalue = sum((2 * i // P) * pow(teich[i - 1], -3, ORDER) for i in range(1, P))
    projector = {s: pow(4 * eigenvalue * s**3, -1, ORDER) for s in teich}
    primary_logs = {}
    for emb in labels:
        local = pow(primitive, emb, q)
        value = prod(pow(evaluate_primary(t, weights, correction, pow(local, s, q), q), c, q)
                     for s, c in weights.items()) % q
        primary_logs[emb] = log_root(pow(value, (q - 1) // ORDER, q), local, q, ORDER)
    symbols = []
    for chosen in range(1, P):
        residue = pow(primitive, P * chosen, q)
        dlog = {pow(residue, i, q): i for i in range(P)}
        chi = [0] + [dlog[pow(a, (q - 1) // P, q)] for a in range(1, q)]
        jacobi = [0] * P
        for a in range(2, q):
            jacobi[(-chi[a] - chi[(1 - a) % q]) % P] += 1
        # Compare the carry divisor to actual reductions at all four base primes.
        for i in range(1, P):
            value = sum(c * pow(residue, i * j, q) for j, c in enumerate(jacobi))
            assert (value % q == 0) == (2 * i >= P)
        z = 1
        for s, exponent in projector.items():
            value = sum(c * pow(eta, P * s * j, ell) for j, c in enumerate(jacobi))
            z = z * pow(value, exponent, ell) % ell
        symbol = log_root(pow(z, (ell - 1) // ORDER, ell), eta, ell, ORDER)
        assert symbol == sum(primary_logs[i] for i in labels if i % P == chosen) % ORDER
        symbols.append(symbol)
    return symbols


def support_matrix_37():
    p, weight = 37, 35
    sources = (5477, 13691, 30119)
    targets = (38333, 65713, 82141)
    assert all(isprime(q) and q % p**2 == 1 for q in sources + targets)
    eigenvalue = sum((2 * i // p) * pow(i, -weight, p) for i in range(1, p))
    projector = [pow((p - 1) * eigenvalue * i**weight, -1, p) for i in range(1, p)]
    jacobis = []
    for q in sources:
        z = pow(int(primitive_root(q)), (q - 1) // p, q)
        logs = {pow(z, i, q): i for i in range(p)}
        chi = [0] + [logs[pow(a, (q - 1) // p, q)] for a in range(1, q)]
        coefficients = [0] * p
        for a in range(2, q):
            coefficients[(-chi[a] - chi[(1 - a) % q]) % p] += 1
        jacobis.append(coefficients)
    matrix = []
    for ell in targets:
        z = pow(int(primitive_root(ell)), (ell - 1) // p, ell)
        row = []
        for coeffs in jacobis:
            value = 1
            for i, exponent in enumerate(projector, start=1):
                reduction = sum(c * pow(z, i * j, ell) for j, c in enumerate(coeffs))
                value = value * pow(reduction, exponent, ell) % ell
            row.append(log_root(pow(value, (ell - 1) // p, ell), z, ell, p))
        matrix.append(row)
    determinant = 0
    for perm in permutations(range(3)):
        inversions = sum(perm[i] > perm[j] for i in range(3) for j in range(i + 1, 3))
        determinant += (-1)**inversions * prod(matrix[i][perm[i]] for i in range(3))
    assert determinant % p
    return matrix, determinant % p


def certified_weight_count(p, irregular):
    g, n, box = (p - 1) // 2, p - 1, p // 16

    def necessary_record_dimension(columns, cells):
        low, high = 0, g
        while low < high:
            mid = (low + high) // 2
            if columns > cells * p**mid:
                low = mid + 1
            else:
                high = mid
        return low

    bound = necessary_record_dimension(2**g, 1)
    for number in {g // 8, g // 4, g // 2, 3 * g // 4, g}:
        if number < 3:
            continue
        low, high = 0, min(number - 1, isqrt(number) + 2)
        while low < high:
            t = (low + high + 1) // 2
            if box**(number - t) > (5 * number * n)**t * p**(2 * t * (t - 1)):
                low = t
            else:
                high = t - 1
        t = low
        maximum = min(p, ((p - 2) * n * t - 3 * p) // (p * g))
        if maximum >= 1:
            bound = max(bound, necessary_record_dimension((maximum + 1)**g,
                                                          comb(g + number - 2, g)))
    return bound - irregular - 1


if __name__ == "__main__":
    pivots = unit_basis()
    transposes = []
    for t in (-6, -17, 22, 33):
        weights, correction = primary_generator(t, pivots)
        results = [check_symbol(t, side, weights, correction)
                   for side in (7, 24, 32, 43, 50, 68, 74, 99)]
        print(f"t={t}, direct and reciprocal exponents mod 25: {results}")
        assert any(results)
        for q in (601, 1801, 2801):
            transposes.extend(check_jacobi_transpose(t, weights, correction, q))
    print("Jacobi transposes, nonzero, exact order 25:",
          len(transposes), sum(bool(v) for v in transposes), sum(v % P != 0 for v in transposes))
    print("p=37, k=2, support matrix and determinant:", support_matrix_37())
    counts = {}
    for p in primerange(37, 10000):
        irregular = len(irregular_weights(p))
        if irregular:
            counts[p] = certified_weight_count(p, irregular)
    print("Irregular exponents below 10000, minimum per ordered pair:", len(counts), min(counts.values()))
    print("Selected guaranteed regular weights per ordered pair:",
          {p: counts[p] for p in (37, 59, 157, 691, 3617, 9923)})

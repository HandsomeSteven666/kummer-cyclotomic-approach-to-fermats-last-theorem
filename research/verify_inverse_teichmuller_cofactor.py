"""Exact finite checks for the marked cyclotomic cofactor and its odd ray coordinates."""

from itertools import permutations
from math import gcd, isqrt

from sympy import factorint


def valuation(number, prime):
    if not number:
        raise ValueError("zero has no finite valuation")
    result = 0
    while number % prime == 0:
        number //= prime
        result += 1
    return result


def cyclic_product(left, right, modulus=None):
    size = len(left)
    result = [0] * size
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            result[(i + j) % size] += a * b
    return [x % modulus for x in result] if modulus else result


def marked_symbols():
    checks = repeated = 0
    for p in (5, 7, 11):
        exponents = [pow((p-1)*a*a, -1, p) for a in range(1, p)]
        exponents[0] -= sum(exponents)
        assert sum(exponents) == 0
        repeated_examples = {5: [(41, 6), (51, 1)], 7: [(78, 1), (507, 17)],
                             11: [(57, 2), (-112, 9)]}
        pairs = [(den+step, den) for den in range(1, 7) if den % p
                 for step in (-p*p, -p, p, p*p) if gcd(den, step) == 1]
        for num, den in pairs + repeated_examples[p]:
            step = num - den
            value = (num**p-den**p)//((num-den)*p)
            symbols = 0
            for prime, mult in factorint(value).items():
                prime = int(prime)
                root = num * pow(den, -1, prime) % prime
                assert root != 1 and pow(root, p, prime) == 1
                unit = 1
                for a, weight in enumerate(exponents, 1):
                    unit = unit * pow(1-pow(root, a, prime), weight, prime) % prime
                target = pow(unit, (prime-1)//p, prime)
                digit = next(i for i in range(p) if pow(root, i, prime) == target)
                symbols += mult * digit
                repeated += mult > 1
            assert (symbols % p != 0) == (valuation(step, p) == 1)
            checks += 1
    assert repeated >= 6
    return checks, repeated


def quadratic_digit():
    checks = 0
    for p in (7, 11, 19, 23, 31):
        squares = {a*a % p for a in range(1, p)}
        nonsquares = set(range(1, p))-squares
        class_number = (sum(nonsquares)-sum(squares))//p
        for e in (1, 2, 4):
            for num, den in ((1 + p**e, 1), (2 - p**e, 2)):
                product = [1]+[0]*(p-1)
                for a in sorted(squares):
                    factor = [0]*p
                    factor[0] = den
                    for b in range(1, p):
                        factor[(a*b) % p] = -((num-den)//p)*b
                    product = cyclic_product(product, factor)
                positive, = {product[a] for a in squares}
                negative, = {product[a] for a in nonsquares}
                trace = 2*product[0] - positive - negative
                anti = positive - negative
                modulus = p**(e+1)
                assert trace % p and valuation(anti, p) == e
                lhs = 2*anti*pow(trace, -1, modulus)
                rhs = class_number*(num-den)*pow(den, -1, modulus)
                assert (lhs-rhs) % modulus == 0
                checks += 1
    return checks


def inverse_matrix(rows, modulus):
    size = len(rows)
    array = [row[:] + [int(i == j) for j in range(size)] for i, row in enumerate(rows)]
    for i in range(size):
        # Each leading principal minor is a unit, so this pivot is invertible.
        inv = pow(array[i][i], -1, modulus)
        array[i] = [(inv*x) % modulus for x in array[i]]
        for k in range(size):
            if k != i:
                multiplier = array[k][i]
                array[k] = [(x-multiplier*y) % modulus for x, y in zip(array[k], array[i])]
    return [row[size:] for row in array]


class OddCoordinates:
    def __init__(self, p, highest, precision):
        self.p, self.highest, self.precision = p, highest, precision
        self.modulus = p**precision
        self.work = p**(precision+highest+3)
        self.labels = list(range(1, highest+1, 2))
        omega = [pow(a, p**(precision+highest+2), self.work) for a in range(1, p)]
        self.characters = [[pow(a, p-1-r, self.work) for a in omega] for r in self.labels]
        # Coefficients of p/(1-zeta) and p*(1+zeta)/(1-zeta).
        self.inverse_pi = [0]+[-a for a in range(1, p)]
        w = [-p]+[-2*a for a in range(1, p)]
        power = [1]+[0]*(p-1)
        matrix = [[] for _ in self.labels]
        for k in range(1, highest+1):
            power = cyclic_product(power, w, self.work)
            if k % 2:
                for i, coeff in enumerate(self.project(power)):
                    divis = p**(k-1)
                    assert coeff % divis == 0
                    matrix[i].append((coeff//divis)*pow(k, -1, self.modulus) % self.modulus)
        self.rows = []
        for i, label in enumerate(self.labels):
            assert matrix[i][i] % p and all(x % p == 0 for x in matrix[i][:i])
            prefix = [a[:i+1] for a in matrix[:i+1]]
            self.rows.append(inverse_matrix(prefix, self.modulus)[-1])
        self.characters.append(omega)

    def project(self, coefficients):
        return [sum(v*c for v, c in zip(coefficients[1:], character)) % self.work
                for character in self.characters]

    def values(self, z, with_weight_one=False):
        p, mod, prec = self.p, self.modulus, self.precision
        e = valuation(z, p)
        t_over_p = (2*(z//p) * pow(1-z, -1, self.work)) % self.work
        base = [x*t_over_p % self.work for x in self.inverse_pi]
        power = [1]+[0]*(p-1)
        values = [0]*len(self.characters)
        k = 1
        # This monotone lower bound controls every omitted term, even when p divides k.
        while k*(e*(p-1)-2) - (p-3) < prec*(p-1):
            power = cyclic_product(power, base, self.work)
            pk = p**valuation(k, p)
            for i, coeff in enumerate(self.project(power)):
                assert coeff % pk == 0
                term = coeff//pk * pow(k//pk, -1, mod)
                values[i] = (values[i] + (term if k % 2 else -term)) % mod
            k += 1
        coordinates = [sum(a*b for a, b in zip(row, values)) % mod for row in self.rows]
        if with_weight_one:
            assert values[-1] % p == 0
            return coordinates, values[-1]//p, values[0]
        return coordinates


def determinant(columns):
    size = len(columns)
    result = 0
    for perm in permutations(range(size)):
        sign = (-1)**sum(x > y for i, x in enumerate(perm) for y in perm[i+1:])
        term = sign
        for i, col in enumerate(perm):
            term *= columns[col][i]
        result += term
    return result


def rays():
    count = 0
    for p in (7, 11, 13, 19, 37):
        highest = min(9, p-4)
        chart = OddCoordinates(p, highest, 4*(highest+2))
        for e in (1, 2, 4):
            for multiplier in (-2, 1):
                z = multiplier*p**e
                for r, value in zip(chart.labels, chart.values(z)):
                    assert valuation(value, p) == r*e - 1
                    assert (value-z**r//p) % p**((r+2)*e-1) == 0
                    count += 1
    for p in (11, 13):
        h = 3
        det_depth = (p+18)*h-18
        chart = OddCoordinates(p, 7, det_depth+2)
        depths = (h-1, h, 2*h-2, p*h-1)
        columns = [chart.values((i+1)*p**e) for i, e in enumerate(depths)]
        assert valuation(determinant(columns), p) == det_depth
    return count


def directional_recovery():
    cases = 0
    for p in (7, 11, 13, 19, 37):
        chart = OddCoordinates(p, 3, 19)
        samples = (1, -2, 1+p, 1+p**2, 1+p**4, -1-p**3, p, 2*p, p+p**4)
        slopes = []
        positive_slopes = []
        for y in samples:
            coord, a_plus, a_minus = chart.values(p*y, with_weight_one=True)
            divisor = p**valuation(a_minus, p)
            assert a_plus % divisor == 0
            assert (12*(a_plus//divisor)+(a_minus//divisor)) % p == 0
            den = p*p*coord[0]
            v = p**valuation(den, p)
            mod = p**14
            assert coord[1] % v == 0
            slopes.append((coord[1]//v)*pow(den//v, -1, mod) % mod)
            first_scale = p**valuation(coord[0], p)
            positive_slopes.append((a_plus//first_scale)*pow(coord[0]//first_scale, -1, mod) % mod)
        for i, left in enumerate(samples):
            for j in range(i):
                right = samples[j]
                difference = left*left-right*right
                assert valuation(slopes[i]-slopes[j], p) == valuation(difference, p)
                assert (positive_slopes[i]-positive_slopes[j]) % p**(2+valuation(difference, p)) == 0
                cases += 1
    return cases


def determinant_with_colliding_depths():
    checks = 0
    for p in (11, 13, 19):
        chart = OddCoordinates(p, 7, 60)
        for units in ((1, 1+p, 1+p**2, 1+p**3), (1, p, 1-p**3, 2*p)):
            z = [p*x for x in units]
            expected = sum(valuation(x, p)-1 for x in z)
            expected += sum(valuation(x*x-y*y, p) for i, x in enumerate(z) for y in z[:i])
            assert valuation(determinant([chart.values(x) for x in z]), p) == expected
            checks += 1
    return checks


def lift_power_unit(target, seed, p, q, precision):
    """Lift a unit p-th root at a tame q, starting from its exact residue."""
    mod = q**precision
    value = seed
    assert (pow(seed, p, q)-target) % q == 0
    for _ in range(precision.bit_length()):
        residual = (pow(value, p, mod)-target) % mod
        derivative = p*pow(value, p-1, mod)
        value = (value - residual*pow(derivative, -1, mod)) % mod
    assert pow(value, p, mod) == target % mod
    return value


def tangent_quotient_at_tame_primes():
    central = linear = 0
    for p, q, sigma in ((11, 727, 662), (13, 4057, 78), (17, 3469, 2388),
                        (19, 20939, 12197), (29, 23549, 18299), (37, 5477, 840)):
        assert q % (p*p) == 1 and sigma != 1 and pow(sigma, p, q) == 1
        seed_v = next(t for t in range(1, q) if pow(t, p, q) == -sigma % q)
        seed_n = next(t for t in range(1, q) if pow(t, p, q) == p*(1-sigma) % q)
        for w in (1, 2, 3):
            precision = p*w+2
            mod = q**precision
            a, c = 1, q**w
            root = lift_power_unit(1+c**p, 1, p, q, precision)
            sigma_big = lift_power_unit(1, sigma, p, q, precision)
            b = -sigma_big*root % mod
            assert (a**p+pow(b, p, mod)+c**p) % mod == 0
            m = lift_power_unit(a+c, 1, p, q, precision)
            v = lift_power_unit(b+c, seed_v, p, q, precision)
            n = lift_power_unit(p*(a+b), seed_n, p, q, precision)
            R = -c*pow(n, -1, mod) % mod
            assert valuation(R, q) == w
            tangent_root = (-m*pow(v, -1, q)) % q
            assert pow(tangent_root, p*p, q) == 1 and pow(tangent_root, p, q) != 1
            shared_mark = (-a*pow(b, -1, q)) % q
            assert pow(tangent_root, p, q) == shared_mark == -(a+c)*pow(b+c, -1, q) % q

            # Read every conjugate individually, preserving the unique positive valuation.
            for k in range(1, p):
                xi = pow(sigma_big, k, mod)
                inv = pow(1-xi, -1, mod)
                old = (a+xi*b)*inv % mod
                new = (a+c+xi*(b+c))*inv % mod
                assert valuation(old, q) == (p*w if xi % q == shared_mark else 0)
                assert valuation(new, q) == (w if xi % q == shared_mark else 0)
            central += 1

            # At the other type of prime of c, b=-root, hence q divides the linear part.
            b = -root % mod
            assert (a**p+pow(b, p, mod)+c**p) % mod == 0
            assert valuation((p*(a+b)) % mod, q) == p*w
            assert -(a+c)*pow(b+c, -1, q) % q == 1
            assert all((a+c+pow(sigma_big, k, q)*(b+c)) % q for k in range(1, p))
            linear += 1
    return central, linear


def tangent_quotient_at_wild_prime():
    cases = 0
    for p in (11, 13, 17):
        for h in (3, 4):
            chart = OddCoordinates(p, 7, 7*h+5)
            prec = p*h+7*h+7
            big = p**(prec+1)
            a, c, root = 1, p**h, 1
            for _ in range(prec.bit_length()+2):
                residual = (pow(root, p, big) - 1-c**p) % big
                assert residual % p == 0
                root = (root - (residual//p)*pow(root, 1-p, big)) % big
            b = -root % big
            assert (a**p+pow(b, p, big)+c**p) % big == 0
            denom = pow(a-b, -1, big)
            z2 = (a+b+2*c)*denom % big
            z4 = (a+b)*denom % big
            assert valuation(z2, p) == h and valuation(z4, p) == p*h-1
            for r, new, old in zip(chart.labels, chart.values(z2), chart.values(z4)):
                assert old % p == 0 and valuation(new-old//p, p) == r*h-1
                cases += 1
    return cases


def direct_wendt_resultants():
    # Factor small D_p directly by integer resultants, independently of the k-wise sieve.
    from flint import fmpz_poly
    from math import prod
    t = fmpz_poly([0, 1])
    tested = {}
    for p in (11, 13, 17, 19, 23, 29, 31, 37):
        phi = fmpz_poly([1]*p)
        result = abs(phi.resultant(phi(1-t)))
        mersenne = 2**p-1
        other = isqrt(int(result)//mersenne)
        assert mersenne*other**2 == result
        from flint import fmpz
        primes = set()
        for factor in (fmpz(mersenne), fmpz(other)):
            factors = factor.factor()
            assert all(q.is_prime() for q, exponent in factors)
            assert prod(q**exponent for q, exponent in factors) == factor
            primes.update(int(q) for q, exponent in factors)
        split = sorted(q for q in primes if q % (p*p) == 1)
        tested[p] = [(q, pow(p, (q-1)//p, q)) for q in split]
    assert {p: row for p, row in tested.items() if row} == {
        29: [(18503, 18330)], 37: [(1385429, 816524)]}
    return len(tested)


if __name__ == "__main__":
    for p, num, den, q in ((7, 4, -3, 379), (13, 7, -6, 650589967)):
        assert (num**p-den**p)//((num-den)*p) == q
        assert all(q % d for d in range(2, isqrt(q)+1))
    count, repeated = marked_symbols()
    print(f"Oriented residue products: {count}, repeated-prime factors: {repeated}")
    print(f"Signed imaginary quadratic digits: {quadratic_digit()}")
    print(f"Odd ray coordinates from the independent full logarithm: {rays()}")
    print("Four-column determinant depths checked for p=11 and 13.")
    print(f"Isometric pairs of directional readings: {directional_recovery()}")
    print(f"Four-column determinants with coincident or mixed depths: {determinant_with_colliding_depths()}")
    print(f"Tame tangent models, central and linear: {tangent_quotient_at_tame_primes()}")
    print(f"Wild quotient readings after removing the central ideal: {tangent_quotient_at_wild_prime()}")
    print(f"Fully factored direct Wendt resultants: {direct_wendt_resultants()}")

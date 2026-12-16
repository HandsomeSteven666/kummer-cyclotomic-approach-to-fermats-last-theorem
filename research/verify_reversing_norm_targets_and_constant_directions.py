"""Finite arithmetic checks for the rational norm criteria and the two-prime test."""

from dataclasses import dataclass
from itertools import combinations, product
from math import gcd

from flint import nmod_poly
from sympy import discrete_log, primerange, primitive_root
from sympy.ntheory.modular import crt


def valuation(number, prime, cap):
    depth = 0
    while depth < cap and number % prime == 0:
        number //= prime
        depth += 1
    return depth


@dataclass(frozen=True)
class PrimeRow:
    q: int
    h: int
    delay: int
    length: int
    first: int
    second: int

    def precision(self, level):
        return min(self.length, max(0, level-self.delay))


def prime_row(q, p, weight):
    h = valuation(q-1, p, (q-1).bit_length())
    generator = int(primitive_root(q))
    modulus = p**h
    root = pow(generator, (q-1)//modulus, q)
    logs = [int(discrete_log(q, pow(b, (q-1)//modulus, q), root)) if h else 0
            for b in (2, 3)]
    s = min(valuation(x, p, h) for x in logs)
    k = valuation(weight, p, weight.bit_length())
    return PrimeRow(q, h, k+s, h-s, *(x//p**s for x in logs))


def agreement(left, right, p):
    determinant = left.first*right.second-left.second*right.first
    return valuation(determinant, p, min(left.length, right.length))


def first_failure(rows, p):
    thresholds = []
    for a, b in combinations(rows, 2):
        contact = agreement(a, b, p)
        if contact < min(a.length, b.length):
            thresholds.append(1+contact+max(a.delay, b.delay))
    return min(thresholds, default=None)


def projective_directions(p, level):
    modulus = p**level
    yield from ((1, v) for v in range(modulus))
    yield from ((u, 1) for u in range(0, modulus, p))


def lies_in_kernel(vector, rows, p, level):
    u, v = vector
    return all((r.first*u+r.second*v) % p**r.precision(level) == 0 for r in rows)


def local_bidirectionality():
    checks = 0
    for p in (5, 7):
        for q in primerange(7, 480):
            if (q-1) % p:
                continue
            for weight, level in product((1, p, 2*p, p*p), (1, 2, 3)):
                row = prime_row(q, p, weight)
                m = p**level
                residue_extension_order = q**weight-1
                for u, v in product(range(-2, 4), repeat=2):
                    if u % p == v % p == 0:
                        continue
                    b = pow(2, u, q)*pow(3, v, q) % q
                    # Existence of an m-th root in F_(q^weight).
                    direct = pow(b, residue_extension_order//gcd(m, residue_extension_order), q) == 1
                    # Target b as a unit norm, using the tame ramification index.
                    ramification = m//gcd(m, weight)
                    reverse = pow(b, (q-1)//gcd(ramification, q-1), q) == 1
                    assert direct == reverse == lies_in_kernel((u, v), [row], p, level)
                    checks += 1
    return checks


def invariants(rows, p, level):
    deepest = max(rows, key=lambda r: r.precision(level))
    e1 = deepest.precision(level)
    e2 = max([0]+[row.precision(level)-agreement(row, deepest, p)
                  for row in rows if row != deepest])
    return e1, e2


def projective_checks():
    p = 5
    data = ((11, 1), (31, 5), (101, 1), (151, 25), (251, 1),
            (601, 1), (2851, 1), (4051, 1))
    available = [prime_row(q, p, w) for q, w in data]
    checks = 0
    for count in (1, 2, 3):
        for rows in combinations(available, count):
            threshold = first_failure(rows, p)
            for level in (1, 2, 3):
                primitive_exists = any(lies_in_kernel(v, rows, p, level)
                                       for v in projective_directions(p, level))
                assert primitive_exists == (threshold is None or level < threshold)
                e1, e2 = invariants(rows, p, level)
                # Compute the order of the image by taking all exponent pairs.
                # The rows factor through p**e1.
                distinct = {tuple((row.first*u+row.second*v) % p**row.precision(level) for row in rows)
                            for u, v in product(range(p**e1), repeat=2)}
                assert len(distinct) == p**(e1+e2)
                checks += 1
    example = available[-2:]
    assert first_failure(example, 5) == 2
    assert [invariants(example, 5, level) for level in (1, 2, 3)] == [(1, 0), (2, 1), (2, 1)]
    return checks


def integer_with_two_prescribed_prime_factors():
    p = 5
    primes = (2851, 4051)
    residues = []
    for q in primes:
        modulus = q*q
        rho = pow(int(primitive_root(modulus)), q*(q-1)//3, modulus)
        residues.append(int(rho)*(1+q) % modulus)
    z = int(crt([q*q for q in primes]+[2, 49], residues+[0, 8])[0])
    v = 1+z**p+z**(2*p)
    for q in primes:
        assert v % q == 0 and v % (q*q) != 0
        c = pow(z, 2, q)
        assert (1+pow(z, p, q)+pow(c, p, q)) % q == 0
        for pair_sum in (1+z, 1+c, z+c):
            assert pow(pair_sum, (q-1)//25, q) == 1
    assert valuation(1-z**p, 7, 2) == 1 and valuation(2+z**p, 2, 2) == 1
    return z


def prescribed_unit_branches():
    """Lift the same two oriented roots with different units after dividing by q^25."""
    p = 5
    weight = 25
    primes = (2851, 4051)

    def value(z):
        return 1 + z**p + z**(2*p)

    def derivative(z, q):
        return p * pow(z, p-1, q) * (1 + 2*pow(z, p, q)) % q

    def local_lift(q, exponent, unit):
        root = pow(int(primitive_root(q)), (q-1)//3, q)
        target = exponent + 1
        digits = 1
        while digits < target:
            digits = min(2*digits, target)
            modulus = q**digits
            root = (root - value(root)*pow(derivative(root, modulus), -1, modulus)) % modulus
        return (root + q**exponent * unit * pow(derivative(root, q), -1, q)) % modulus

    for preserve_row in (False, True):
        moduli = [q**(weight+1) for q in primes]
        units = [int(primitive_root(q)) if preserve_row else 1 for q in primes]
        residues = [local_lift(q, weight, eps) for q, eps in zip(primes, units)]
        z = int(crt(moduli+[31**2, 2, 49], residues+[local_lift(31, 1, 1), 0, 8])[0])
        v = value(z)
        assert v % 31 == 0 and v % 31**2 != 0
        for q, eps in zip(primes, units):
            assert v % q**weight == 0 and v//q**weight % q == eps
            h = valuation(q-1, p, 4)
            tau = max(j for j in range(h+1) if weight % p**j == 0
                      and pow(eps, (q-1)//p**j, q) == 1)
            assert h-tau == (h if preserve_row else 0)
            c = pow(z, 2, q)
            for pair_sum in (1+z, 1+c, z+c):
                assert pow(pair_sum, (q-1)//25, q) == 1
    return len(primes)*2


def denominator_degrees():
    """Compare all cancellable residue classes with quotients of two minimal branches."""
    from verify_pure_genus_and_explicit_norm_ideals import tame_branches

    checks = set()
    for p, q in ((5, 11), (5, 101), (5, 251), (7, 197)):
        h = valuation(q-1, p, 5)
        generator = int(primitive_root(q))
        logarithm = {pow(generator, k, q): k for k in range(q-1)}
        for a, r in product(range(1, 3), range(1, h+1)):
            for depth in range(1, h+1):
                eps = pow(generator, p**depth, q)
                modulus, quotient, _ = tame_branches(p, q, a, r, eps)
                if quotient == modulus:
                    continue
                t = min(a, h, depth)
                expected_degree = p**(a-t) if t < h else 1
                polynomial = nmod_poly([-eps]+[0]*(p**a-1)+[1], q)
                _, factors = polynomial.factor()
                minimum_degree = min(factor.degree() for factor, _ in factors)
                assert minimum_degree == expected_degree
                logs = [logarithm[(-1)**minimum_degree * int(factor[0]) % q]
                        for factor, _ in factors if factor.degree() == minimum_degree]
                one_denominator = {(x-y) % modulus for x, y in product(logs, repeat=2)}
                assert one_denominator == set(range(0, modulus, quotient))
                checks.add((p, q, a, r, depth, minimum_degree))
    assert any(degree > 1 for *_, degree in checks)
    return len(checks)


if __name__ == "__main__":
    print("Direct finite-field and reverse unit-norm comparisons:", local_bidirectionality())
    print("Projective thresholds and independently enumerated image sizes:", projective_checks())
    print("Integral parameter with both prescribed simple factors:", integer_with_two_prescribed_prime_factors())
    print("Opposite ordinary norm conditions at the same marked primes:", prescribed_unit_branches())
    print("Exact minimal denominator degrees across all cancellable classes:", denominator_degrees())

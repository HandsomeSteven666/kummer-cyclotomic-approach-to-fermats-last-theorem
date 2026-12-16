"""Finite checks on the residue computations in the two norm manuscripts."""

from itertools import permutations, product
from math import comb, gcd, prod


def is_prime(n):
    return n > 1 and all(n % i for i in range(2, int(n**0.5) + 1))


def vp(n, p):
    assert n != 0
    depth = 0
    while n % p == 0:
        n //= p
        depth += 1
    return depth


def find_prime(p, nu):
    for k in range(1, 10000):
        ell = 6 * k * p**nu + 1
        if k % p and is_prime(ell):
            return ell
    raise ValueError((p, nu))


def root_of_order_p(p, ell):
    for a in range(2, ell):
        zeta = pow(a, (ell - 1) // p, ell)
        if zeta != 1:
            return zeta
    raise ValueError(ell)


def verify_moments(p):
    ell = find_prime(p, 2)
    zeta = root_of_order_p(p, ell)
    remaining_order = (ell - 1) // p**2
    tests = 0
    for m in range(1, p):
        k = pow(m, -1, p**2)
        for phase in range(1, p):
            j = m * phase % p
            target = pow(zeta, phase, ell)
            # One simple pole over j=0 and one simple zero over j.
            ratio = pow(zeta, j * k, ell)
            assert ratio == target
            assert pow(target, remaining_order, ell) != 1
            tests += 1
    return tests


def verify_unit_filtration(p):
    cases = 0
    for nu in (1, 2, 3):
        ell = find_prime(p, nu)
        zeta = root_of_order_p(p, ell)
        for n, s in product(range(1, 7), range(5)):
            e = p ** max(n - s, 0)
            passes = pow(zeta, (ell - 1) // gcd(e, ell - 1), ell) == 1
            assert passes == (n < s + nu)
            assert pow(zeta, p, ell) == 1
            cases += 1
    return cases


def verify_median_bound(p):
    # The common modulus forced on u,v equals the median of the
    # three individual congruence depths, also when some vanish.
    for depths in product(range(3), repeat=3):
        median = sorted(depths)[1]
        admissible = [
            (u, v) for u, v in product(range(p**2), repeat=2)
            if all(x % p**k == 0 for x, k in zip((u, v-u, -v), depths))
        ]
        assert all(u % p**median == v % p**median == 0 for u, v in admissible)
        if median < 2:
            assert any(u % p**(median+1) or v % p**(median+1) for u, v in admissible)


def verify_unramified_root_norms(p):
    # The norm of a p^s-th root of unity has order p^(s-d).
    # Compute the exponent by a geometric sum modulo p^s.
    cases = 0
    for nu in (2, 3, 4):
        ell = find_prime(p, nu)
        for s, b in product(range(1, 6), range(1, nu)):
            d = max(s+b-nu, 0)
            modulus = p**s
            numerator_mod = pow(ell, p**d, (ell-1)*modulus) - 1
            norm_power = (numerator_mod // (ell-1)) % modulus
            assert modulus // gcd(norm_power, modulus) == p**min(s, nu-b)
            cases += 1
    return cases


def exact_rational_example():
    # A two-radical Fermat point with a prescribed tame obstruction.
    # This is a rational parameter example, not a putative FLT triple.
    p = 37
    ell = find_prime(p, 2)
    zeta = root_of_order_p(p, ell)
    k = -zeta * pow(p**3, -1, ell) % ell
    while k % p == 0 or pow(-p**3 * k, p, ell**2) == 1:
        k += ell
    t = -p**3 * k
    assert vp(t, p) == 3
    assert vp(1-t**p, ell) == 1
    assert t % ell == zeta and vp(ell-1, p) == 2
    return p, ell, t


def explicit_norm_examples():
    # In Q[lambda] with lambda^5=152, take the determinant of
    # multiplication by (lambda-c)^25 + 151*lambda on 1,...,lambda^4.
    ell = 151
    residues = []
    for c in (1, 8):
        coeffs = [comb(25, k)*(-c)**(25-k) for k in range(26)]
        coeffs[1] += ell
        matrix = [[0]*5 for _ in range(5)]
        for col in range(5):
            for k, coefficient in enumerate(coeffs):
                quotient, row = divmod(k+col, 5)
                matrix[row][col] += coefficient * 152**quotient
        determinant = 0
        for perm in permutations(range(5)):
            inversions = sum(perm[i] > perm[j] for i in range(5) for j in range(i+1, 5))
            determinant += (-1)**inversions * prod(matrix[i][perm[i]] for i in range(5))
        residues.append(determinant % ell**2)
    assert residues == [ell*118, ell*38]
    assert 38 * pow(118, -1, ell) % ell == 8
    return residues


if __name__ == "__main__":
    primes = (5, 7, 11, 37)
    moments = sum(verify_moments(p) for p in primes)
    filtration = sum(verify_unit_filtration(p) for p in primes)
    roots = sum(verify_unramified_root_norms(p) for p in primes)
    verify_median_bound(5)
    print(f"{moments} branch moments; {filtration} unit tests; 27 congruence triples")
    print(f"{roots} unramified root norm computations")
    print("p, tame prime, rational parameter:", exact_rational_example())
    print("two integral norms modulo 151^2:", explicit_norm_examples())

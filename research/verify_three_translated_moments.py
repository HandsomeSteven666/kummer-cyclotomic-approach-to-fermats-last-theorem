"""Verify the three-centre determinant, the example at 877 and the Bernoulli window.

Run with --bernoulli to recompute the window from exact Bernoulli numerators.
Requires python-flint and SymPy.
"""

import argparse
from itertools import combinations
from math import comb, factorial, lcm, prod

from flint import fmpq, fmpz, nmod_mat
from sympy import Matrix, S, expand, factor, factorint, primerange, symbols


def verify_symbolic_determinant():
    d, u, v = symbols("d u v")

    def choose(n, h):
        # The column h places left of the leading moment has coefficient C(n,h).
        return prod((n - i for i in range(h)), start=S.One) / factorial(h)

    # Coefficients of 1,T,T^2 in the remainder of T^h modulo T^3+u*T-v.
    powers = [(1, 0, 0)]
    for _ in range(5):
        a, b, c = powers[-1]
        powers.append((v * c, a - u * c, b))

    rows = []
    for shift in (2, 4):
        for degree in range(3):
            row = []
            for j in range(-1, 5):
                h = shift - j
                row.append((-1)**h * choose(d + shift, h) * powers[h][degree]
                           if h >= 0 else S.Zero)
            rows.append(row)
    reduced_det = factor(Matrix(rows).det(method="domain-ge"))
    expected = -9 * (d + 2) * (d + 4) * choose(d + 2, 2) * choose(d + 4, 5) * v
    assert expand(reduced_det - expected) == 0
    # Evaluating each reduced cubic remainder at the centres contributes a
    # Vandermonde determinant in each three-row block.
    return reduced_det


def verify_prime_field_determinants():
    count = 0
    for p in primerange(7, 48):
        # Common scaling normalizes the first centre to 1. The other two are
        # ordered, and all triples here have sum zero.
        for r in range(1, p):
            centres = (1, r, (-1-r) % p)
            if 0 in centres or len(set(centres)) < 3:
                continue
            vandermonde = prod(b-a for a, b in combinations(centres, 2))
            for d in range(1, p-4, 2):
                rows = [[comb(n, j) * pow(-x, n-j, p) % p if j <= n else 0
                         for j in range(d-1, d+5)]
                        for n in (d+2, d+4) for x in centres]
                expected = (-9 * (d+2) * (d+4) * comb(d+2, 2) * comb(d+4, 5)
                            * prod(centres) * vandermonde**2) % p
                assert int(nmod_mat(rows, p).det()) == expected != 0
                count += 1
    return count


def verify_residue_example():
    p, q, e, g = 73, 877, 12, 2
    assert fmpz(p).is_prime() and fmpz(q).is_prime() and q == e*p + 1
    assert all(pow(g, (q-1)//divisor, q) != 1 for divisor in (2, 3, p))
    xi, rho = pow(g, e, q), pow(g, (q-1)//3, q)
    assert (xi, rho) == (588, 594)
    log_xi = {pow(xi, j, q): j for j in range(p)}
    factors = [(1 + rho*pow(xi, j, q)) % q for j in range(p)]
    assert prod(factors) % q == (1+pow(rho, p, q)) % q
    logs = [log_xi[pow(a, e, q)] for a in factors]
    moments = [sum(pow(j, k, p)*value for j, value in enumerate(logs)) % p
               for k in range(p-1)]
    assert moments[:3] == [0, 0, 30]
    assert all(sum((s-r)*value for s, value in enumerate(logs)) % p == moments[1]
               for r in range(p))
    k = p-1-2
    unit = prod(pow((2 - pow(xi, i, q) - pow(xi, -i, q)) % q,
                    pow(i, -k, p), q) for i in range(1, (p+1)//2)) % q
    assert unit == 780 and pow(unit, e, q) == 784
    return moments[:3], unit, pow(unit, e, q)


def verify_usable_weights():
    # The bad even weights j=2h, 1 <= h <= 6144, are precisely multiples
    # of ord_p(4) or ord_p(9) in the h variable. Outside this finite list
    # of primes both orders are >=46, giving at most 266 bad weights.
    count, cutoff = 6144, 45
    assert 2 * (count // (cutoff+1)) == 266
    candidates = set()
    for h in range(1, cutoff+1):
        for base in (2, 3):
            for sign in (-1, 1):
                value = base**h + sign
                factors = factorint(value)
                assert prod(q**k for q, k in factors.items()) == value
                assert all(fmpz(int(q)).is_prime() for q in factors)
                candidates.update(int(q) for q in factors if q > 2**31)

    def capped_order(a, p):
        residue = 1
        for h in range(1, count+1):
            residue = residue * a % p
            if residue == 1:
                return h
        return count+1  # contributes no multiples in the stated range

    excluded = {}
    for p in candidates:
        a, b = (capped_order(base, p) for base in (4, 9))
        excluded[p] = count//a + count//b - count//lcm(a, b)
    assert len(candidates) == 20
    worst = 23535794707
    assert sorted(excluded.values())[-2:] == [236, 267] and excluded[worst] == 267
    for base, order in ((4, 175640259), (9, 23)):
        assert pow(base, order, worst) == 1
        assert all(pow(base, order//prime, worst) != 1 for prime in factorint(order))
    return count-excluded[worst], worst


def verify_bernoulli_window():
    lcms, hits = [fmpz(1), fmpz(1)], [0, 0]
    history, exceptional_pairs = [], []
    for k in range(2, 12299, 2):
        numerator = fmpq.bernoulli(k).p
        for i, earlier in enumerate(reversed(history)):
            shared = numerator.gcd(earlier)
            if shared != 1:
                hits[i] += 1
                lcms[i] = lcms[i].lcm(shared)
                if shared % 89417 == 0:
                    exceptional_pairs.append((k-2*(i+1), k))
        history = [*history[-1:], numerator]
    combined = lcms[0].lcm(lcms[1])
    primes = (37, 59, 67, 101, 103, 131, 157, 283, 491, 587, 593, 617, 691, 89417)
    assert hits == [88, 34]
    assert lcms == [645330243155777533342609328441, 200208503843493477827109776041]
    assert exceptional_pairs == [(2730, 2734)]
    assert all(fmpz(prime).is_prime() for prime in primes)
    assert combined == prod(primes) == 57703494352260159698896098321208897
    for gap, value, nontrivial in zip((2, 4), lcms, hits):
        print(f"gap {gap}: LCM {value}, {nontrivial} nontrivial gcds")
    print(f"combined LCM {combined}; prime factors {primes}")
    print(f"pairs sharing its largest prime 89417: {exceptional_pairs}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bernoulli", action="store_true",
                        help="compute the exact even Bernoulli numerators through 12298")
    args = parser.parse_args()
    print(f"reduced determinant = {verify_symbolic_determinant()}")
    print(f"full-rank finite-field matrices checked = {verify_prime_field_determinants()}")
    moments, unit, power = verify_residue_example()
    print(f"(p,q)=(73,877): M[0:3]={moments}, U_70={unit}, U_70^12={power}")
    usable, worst = verify_usable_weights()
    print(f"minimum usable weights = {usable}, attained only at p={worst}")
    if args.bernoulli:
        verify_bernoulli_window()

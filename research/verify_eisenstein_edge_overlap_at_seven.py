"""Check the two different primes above 7 and the rational shallow-prime sieve."""

from functools import cache
from math import prod
from flint import fmpz, fmpz_poly


@cache
def cyclotomic_prime_factors(d, a):
    phi = fmpz_poly.cyclotomic(d)
    value = fmpz(sum(int(c) * a**i * 2**(phi.degree() - i)
                     for i, c in enumerate(phi.coeffs())))
    factors = value.factor()
    assert all(q.is_prime() for q, _ in factors) and prod(q**e for q, e in factors) == value
    return {int(q) for q, _ in factors}


def candidate_set(k):
    candidates = set()
    for a in (7, 21):
        for d in range(1, k + 1):
            if k % d:
                continue
            for q in cyclotomic_prime_factors(d, a):
                p, remainder = divmod(q - 1, k)
                if remainder == 0 and p >= 7 and k % p and fmpz(p).is_prime():
                    assert pow(a, k, q) == pow(2, k, q)
                    assert pow(2, p - 1, p*p) != 1
                    candidates.add(p)
    return candidates


def check_seven():
    for a in range(49):
        for c in range(49):
            if a % 7 == 0 or c % 7 == 0:
                continue
            b = -a - c
            qc = a*a - a*b + b*b
            qa = b*b - b*c + c*c
            assert (qa % 7 == qc % 7 == 0) == ((a - c) % 7 == 0)
            if qa % 7 or qc % 7:
                continue
            assert qa % 49 or qc % 49
            assert (a + 4*b) % 7 == 0 and (b + 2*c) % 7 == 0
            assert (a + 2*b) % 7 and (b + 4*c) % 7


if __name__ == "__main__":
    check_seven()
    sets = [candidate_set(k) for k in range(6, 181, 6)]
    all_candidates = set.union(*sets)
    print("multipliers", len(sets), "distinct exponent candidates", len(all_candidates),
          "maximum", max(all_candidates))

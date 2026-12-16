"""Check the three lines in the weighted Eisenstein descent on integer inputs."""

from collections import Counter
from math import gcd

from verify_first_case_eisenstein_root_descent import multiply, norm, power


def frobenius(pair, p):
    a, b = pair
    return pair if p % 3 == 1 else (a - b, -b)


def lines(pair):
    a, b = pair
    return a, b, a + b


def valuation(n, q):
    assert n
    result = 0
    while n % q == 0:
        result += 1
        n //= q
    return result


def check_step(beta, p, counts):
    lam = (1, -1)
    previous = multiply(lam, power(beta, p))
    successor = multiply(lam, frobenius(beta, p))
    sign = 1 if p % 12 in (1, 11) else -1
    constant = sign * 3 ** ((p - 1) // 2)
    assert power(successor, p) == tuple(constant * t for t in frobenius(previous, p))
    assert norm(previous) == 3 * (norm(successor) // 3) ** p
    assert gcd(*previous) == gcd(*successor) == 1
    for old, new in zip(lines(previous), lines(successor)):
        assert bool(old) == bool(new)
        if not old:
            continue
        quotient, remainder = divmod(old, new)
        assert remainder == 0
        assert gcd(quotient, new) == (p if new % p == 0 else 1)
        assert valuation(old, 3) == valuation(new, 3)
        assert valuation(old, p) == valuation(new, p) + int(new % p == 0)
        for q in (2, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53,
                  59, 61, 67, 71, 73, 79, 83, 89, 97):
            if q == p or quotient % q:
                continue
            assert q % (3 * p) in (1, 3 * p - 1)
            counts["lost prime incidences"] += 1
        counts["nonzero lines"] += 1
        counts["wild lines"] += int(new % p == 0)
    counts["integral steps"] += 1


def main():
    counts = Counter()
    for a in range(-16, 17):
        for b in range(-16, 17):
            beta = a, b
            if gcd(a, b) != 1 or norm(beta) % 3 == 0 or norm(beta) <= 1:
                continue
            for p in (5, 7, 11, 13, 17, 19, 23, 29, 31):
                check_step(beta, p, counts)
                if abs(a) <= 5 and abs(b) <= 5:
                    check_step(frobenius(power(beta, p), p), p, counts)
    for label, count in sorted(counts.items()):
        print(f"{label}: {count}")


if __name__ == "__main__":
    main()

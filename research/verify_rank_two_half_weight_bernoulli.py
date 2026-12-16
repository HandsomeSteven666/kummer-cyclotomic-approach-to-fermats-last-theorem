"""Check prescribed order-two irregular Bernoulli lifts by two integer formulas."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from math import isqrt
from pathlib import Path

from verify_fifth_layer_functions import irregular_indices


def index_at_half(p, r):
    k = r + (p - 1) * ((r - (p + 1) // 2) % p)
    assert 2 * k % p == 1 and k % (p - 1) == r
    return k


def bernoulli_power_sum(p, k):
    assert k >= 4 and k % 2 == 0 and (k - 2) % (p - 1)
    modulus = p**3
    total = sum(pow(i, k, modulus) for i in range(1, p)) % modulus
    assert total % p == 0
    return total // p


def bernoulli_voronoi(p, k, c):
    modulus = p * p
    assert 1 < c < p and pow(c, k, p) != 1
    end_sum = p * (p - 1) // 2
    denominator = c * p
    total = 0
    for i in range(1, p):
        weight0 = 0
        weight1 = 0
        for level in range(1, c):
            cut = (level * modulus - c * i + denominator - 1) // denominator
            assert 0 <= cut <= p
            weight0 += p - cut
            weight1 += end_sum - cut * (cut - 1) // 2
        power = pow(i, k - 2, modulus)
        total += power * (i * weight0 + (k - 1) * p * weight1)
    factor = k * pow(c, k - 1, modulus) * pow(pow(c, k, modulus) - 1, -1, modulus)
    return total * factor % modulus


def check_small():
    from sympy import bernoulli

    for p, k in ((7, 4), (11, 24), (17, 30), (37, index_at_half(37, 32)),
                 (59, index_at_half(59, 44)), (67, index_at_half(67, 58))):
        rational = bernoulli(k)
        expected = int(rational.p) * pow(int(rational.q), -1, p * p) % (p * p)
        assert expected == bernoulli_power_sum(p, k)
        choices = [c for c in range(2, p) if pow(c, k, p) != 1]
        for c in choices[:2]:
            assert expected == bernoulli_voronoi(p, k, c)
        print('exact', p, k, expected, flush=True)


def scan(bound):
    rows = []
    counts = Counter()
    for p in range(41, bound, 6):
        if any(p % d == 0 for d in range(2, isqrt(p) + 1)):
            continue
        indices = irregular_indices(p)
        if len(indices) != 2:
            continue
        nonzero = 0
        for r in indices:
            k = index_at_half(p, r)
            c = next(c for c in range(2, p) if pow(c, r, p) != 1)
            short = bernoulli_voronoi(p, k, c)
            assert short == bernoulli_power_sum(p, k) and short % p == 0
            rows.append((p, r, k, c, short, short // p))
            nonzero += int(short != 0)
        counts[nonzero] += 1
    return rows, counts


def cubic_counts(bound):
    counts = Counter()
    remaining = []
    for p in range(37, bound, 6):
        if any(p % d == 0 for d in range(2, isqrt(p) + 1)):
            continue
        indices = irregular_indices(p)
        if len(indices) != 2:
            continue
        eligible = sum(r % 3 == 1 for r in indices)
        counts[eligible] += 1
        if eligible == 2:
            remaining.append((p, indices))
    return counts, remaining


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--bound', type=int, default=20000)
    parser.add_argument('--emit', action='store_true', help='Print all certificate rows.')
    args = parser.parse_args()
    check_small()
    rows, counts = scan(args.bound)
    body = ''.join(','.join(map(str, row)) + '\n' for row in rows)
    if args.emit:
        print(body, end='')
    print('bound', args.bound, 'rank-two primes', sum(counts.values()), 'pairs', len(rows))
    print('number of nonzero digits per prime', sorted(counts.items()))
    print('zero digits', [(p, r) for p, r, _, _, _, d in rows if not d])
    print('SHA-256', sha256(body.encode('ascii')).hexdigest())
    cube_counts, remaining = cubic_counts(args.bound)
    print('cubic eigenspace counts', sorted(cube_counts.items()))
    print('rank-two cubic eigenspace primes', remaining)
    certificate = Path(__file__).with_name('rank_two_half_weight_bernoulli_below_20000.csv')
    if args.bound == 20000 and not args.emit:
        assert certificate.read_text(encoding='utf-8').split('\n', 1)[1] == body
        assert counts == {2: 97}
        assert cube_counts == {0: 58, 1: 26, 2: 4}
        assert [p for p, _ in remaining] == [1297, 9949, 13411, 14767]


if __name__ == '__main__':
    main()

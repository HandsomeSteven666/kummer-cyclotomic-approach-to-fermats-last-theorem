"""Enumerate first-return prefixes and check the binomial minors in the splitting bound."""

from argparse import ArgumentParser
from itertools import combinations
from math import comb, factorial, prod

from flint import fmpz_mat


def check_size(r, prime):
    positions = range(2 * r)
    pascal = [[comb(n, h) for h in positions] for n in positions]
    count = largest = divisible = 0
    for middle in combinations(range(1, 2 * r - 1), r - 1):
        support = (0, *middle)
        active = set(support)
        blank = [n for n in positions if n not in active]
        # Before the last position there must still be one more support than blank.
        if any(support[i + 1] > blank[i] for i in range(r - 1)):
            continue
        value = int(fmpz_mat([[pascal[n][h] for h in support] for n in blank]).det())
        bound = prod(pascal[n][h] for n, h in zip(blank, support))
        assert 1 <= value <= bound <= 2 ** ((3 * r**2 - r) // 2)
        count += 1
        largest = max(largest, value)
        if prime is not None and value % prime == 0:
            divisible += 1
    assert count == comb(2 * r - 2, r - 1) // r
    return count, largest, divisible


def check_interval(support, length):
    d = len(support)
    blocks = [range(start, start + 2*d) for start in range(0, length - 2*d + 1, 2*d)]
    block = min(blocks, key=lambda rows: sum(n in support for n in rows))
    k = d // len(blocks)
    assert sum(n in support for n in block) <= k
    active = sorted(h for h in support if h < block.start)
    blank = []
    for n in block:
        if n in support:
            active.append(n)
        else:
            blank.append(n)
        if blank and len(blank) == len(active):
            break
    r = len(blank)
    assert len(active) == r and all(h < n for h, n in zip(active, blank))
    b = blank[-1]
    nodes = [b-h for h in active]
    powers = [b-n for n in blank]
    matrix = [[factorial(x) // factorial(x-t) if x >= t else 0 for x in nodes] for t in powers]
    vandermonde = prod(y-x for i, x in enumerate(nodes) for y in nodes[i+1:])
    numerator = int(fmpz_mat(matrix).det())
    quotient, remainder = divmod(numerator, vandermonde)
    expense = sum(powers) - r*(r-1)//2
    assert remainder == 0 and 0 <= expense <= r*k
    assert 1 <= abs(quotient) <= factorial(r) * length**(2*expense)
    local_support = b - block.start + 1 - r
    assert abs(quotient) <= 2**(r * local_support) * length**expense


def check_intervals():
    # Include support past the last available row, as can happen after truncation.
    count = 0
    for d, length in ((2, 8), (3, 16), (4, 24)):
        for tail in combinations(range(1, length + 3), d - 1):
            check_interval({0, *tail}, length)
            count += 1
    return count


def check_overlapping_prefixes():
    count = 0
    for length in range(6, 20):
        for d in range(1, min(6, length // 3) + 1):
            for tail in combinations(range(1, length), d - 1):
                support = {0, *tail}
                rectangles = area = starts = 0
                for a in range(length - 2*d + 1):
                    if a in support:
                        continue
                    starts += 1
                    seen = sum(h < a for h in support)
                    blank = inside = pairs = 0
                    for b in range(a, a + 2*d):
                        if b in support:
                            seen += 1
                            inside += 1
                            pairs += blank
                        else:
                            blank += 1
                        if blank == seen:
                            break
                    assert blank == seen
                    row_sum = sum(b-n for n in range(a, b+1) if n not in support)
                    assert pairs == row_sum - blank*(blank-1)//2
                    rectangles += blank * inside
                    area += pairs
                assert starts >= length - 3*d + 1
                assert rectangles <= d*d*(d-1)//2 and area <= (d**3-d)//6
                count += 1
    return count


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--max-size", type=int, default=10)
    parser.add_argument("--modulus", type=int, help="also count determinants divisible by this integer")
    args = parser.parse_args()
    if args.max_size < 1 or (args.modulus is not None and args.modulus < 2):
        parser.error("use a positive size and a modulus of at least two")
    for r in range(1, args.max_size + 1):
        n, largest, divisible = check_size(r, args.modulus)
        print(r, n, largest, divisible if args.modulus else "")
    print("Moving-interval Vandermonde checks:", check_intervals())
    print("Overlapping-prefix counts:", check_overlapping_prefixes())

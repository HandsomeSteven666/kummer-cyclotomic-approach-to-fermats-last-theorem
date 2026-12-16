"""Check the exact Bernoulli gcd bounds for residue degrees in the Eisenstein angle argument."""
from functools import cache
from math import gcd

from flint import fmpq


@cache
def obstruction(index):
    numerator = abs(int(fmpq.bernoulli(index).p))
    return numerator * ((1 << (index - 1)) + 1)


def main():
    known = {2: 1, 4: -1, 6: 1, 12: -691, 34: 2577687858367}
    for index, numerator in known.items():
        assert int(fmpq.bernoulli(index).p) == numerator
    low = max(abs(int(fmpq.bernoulli(index).p)) for index in range(2, 35, 2))
    assert low < 6_700_000_000_000_000
    maximum = max((gcd(obstruction(d), obstruction(2*d)), d) for d in range(2, 8193, 2))
    assert maximum == (696849, 7874)
    assert sum(1 for j in range(1, 12288, 2) if j % 53 == 0) == 116
    print("Maximum absolute Bernoulli numerator through B_34:", low)
    print("4096 exact gcds: maximum", maximum[0], "at index", maximum[1])


if __name__ == "__main__":
    main()

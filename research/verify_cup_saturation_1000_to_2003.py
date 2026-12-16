"""Verify actual weight-three cup products above Sharifi's p < 1000 range."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from math import isqrt
from pathlib import Path

from verify_fifth_layer_functions import irregular_indices
from verify_restricted_cup_16843 import (
    SingularHeckeLinearization,
    lift_eisenstein_line,
    normalized_candidate,
)


def is_prime(p):
    return p >= 2 and all(p % d for d in range(2, isqrt(p) + 1))


def generalized_bernoulli(p, exponent):
    # omega(a) = a^(p^2) mod p^3. Divide the numerator by p only at the end.
    modulus = p**3
    powers = (exponent % (p - 1)) * p**2
    numerator = sum(a * pow(a, powers, modulus) for a in range(1, p)) % modulus
    assert numerator % p == 0
    return numerator // p


def verify_pair(p, r, two_operators):
    b_plus = generalized_bernoulli(p, r - 1)
    b_minus = generalized_bernoulli(p, 1 - r)
    assert b_plus % p == 0 and b_minus % p != 0
    assert r not in (0, 1, 2) and 2 * (r - 1) % (p - 1)
    operators = []
    eigenvalues = []
    for ell in (2, 3, 5, 7, 11):
        try:
            eigenvalue = lift_eisenstein_line(p, ell, r)
        except SingularHeckeLinearization:
            continue
        eigenvalues.append(eigenvalue)
        operators.append(ell)
        if len(operators) == (2 if two_operators else 1):
            break
    assert len(operators) == (2 if two_operators else 1)
    assert len(set(eigenvalues)) == 1
    a_p = eigenvalues[0]
    assert a_p % p == 1 and a_p != 1
    normalized = normalized_candidate(p, r)
    assert normalized[1] == 1
    return (p, r, b_plus, b_minus, *operators, a_p, normalized[3])


def verify_larger_hecke_witnesses():
    # The second irregular weight fixes rank two (HHO). Only one nonzero
    # component of the pairing with p is required in each case.
    witnesses = (
        (8089, 44, 3906, 28562259, 23187719, 61710982),
        (9949, 4810, 9112, 55326389, 48189624, 19151826),
        (13411, 5974, 7450, 98906125, 122375853, 27546195),
        (14767, 238, 8494, 30744894, 211777329, 170071540),
        (43867, 18, 26158, 676780076, 1224745625, 1251744846),
        (58741, 52, 37480, 1065561740, 3269991698, 397147902),
    )
    for p, r, other, b_plus, b_minus, a_p in witnesses:
        assert is_prime(p) and irregular_indices(p) == [r, other]
        assert generalized_bernoulli(p, r - 1) == b_plus
        assert generalized_bernoulli(p, 1 - r) == b_minus
        assert b_plus % p == 0 and b_minus % p != 0
        assert r not in (0, 1, 2) and 2 * (r - 1) % (p - 1)
        assert a_p % p == 1 and a_p != 1
        for ell in (2, 3):
            assert lift_eisenstein_line(p, ell, r) == a_p
        print('HECKE WITNESS', p, (r, other), b_plus, b_minus, a_p, flush=True)


def verify_higher_ranks():
    targets = []
    rank_four_or_more = []
    for p in range(37, 12614, 2):
        if not is_prime(p):
            continue
        indices = irregular_indices(p)
        if len(indices) >= 4:
            rank_four_or_more.append(p)
        if (2003 < p < 5000 and len(indices) >= 3) or p == 12613:
            targets.append((p, indices))
    assert rank_four_or_more == [12613]
    assert [p for p, _ in targets] == [2939, 3833, 4003, 4657, 4951, 12613]
    rows = []
    for p, indices in targets:
        for r in indices:
            row = verify_pair(p, r, True)
            assert row[-1] != 0
            rows.append(row)
            print('HIGH RANK', *row, flush=True)
    body = ''.join(','.join(map(str, row)) + '\n' for row in rows)
    saved = Path(__file__).with_name('cup_saturation_rank_three_and_four.csv')
    assert saved.read_text(encoding='utf-8').split('\n', 1)[1] == body
    print('SHA-256', sha256(body.encode('ascii')).hexdigest())


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=('range', 'examples', 'hecke-witnesses', 'higher-ranks'))
    mode = parser.parse_args().mode
    if mode == 'hecke-witnesses':
        verify_larger_hecke_witnesses()
        return
    if mode == 'higher-ranks':
        verify_higher_ranks()
        return
    primes = ([p for p in range(1000, 2004) if is_prime(p)]
              if mode == 'range' else [2003, 3617])
    counts = Counter()
    rows = []
    for p in primes:
        assert is_prime(p)
        indices = irregular_indices(p)
        counts[len(indices)] += 1
        for r in indices:
            row = verify_pair(p, r, mode == 'examples')
            rows.append(row)
            print('CERT', *row, flush=True)
    body = ''.join(','.join(map(str, row)) + '\n' for row in rows)
    digest = sha256(body.encode('ascii')).hexdigest()
    if mode == 'range':
        assert counts == {0: 78, 1: 44, 2: 10, 3: 4}
        saved = Path(__file__).with_name('cup_saturation_1000_to_2003.csv')
        assert saved.read_text(encoding='utf-8').split('\n', 1)[1] == body
        assert digest == '765f4badea003aa11eb2bbf3bc79985d48eb25e19465352addd4d4b4290f04e9'
    else:
        assert counts == {2: 2}
        assert digest == '42b9737d0f4f79b2e1e451009aa6d299c18dcab1cbe897c14586837c1c9ca4b9'
    assert all(row[-1] != 0 for row in rows)
    print('indices histogram', sorted(counts.items()))
    print('primes', len(primes), 'pairs', len(rows))
    print('zero x3', [(row[0], row[1]) for row in rows if row[-1] == 0])
    print('SHA-256', digest)


if __name__ == '__main__':
    main()

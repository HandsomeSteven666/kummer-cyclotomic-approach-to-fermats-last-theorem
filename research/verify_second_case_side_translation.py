from fractions import Fraction
from math import comb, gcd, isqrt


def binomial(degree, index):
    return comb(degree, index) if index <= degree else 0


def rank(rows, prime):
    pivots = {}
    for row in rows:
        row = [value % prime for value in row]
        for column, value in enumerate(row):
            if not value:
                continue
            if column in pivots:
                row = [(entry - value * pivot) % prime
                       for entry, pivot in zip(row, pivots[column])]
            else:
                inverse = pow(value, -1, prime)
                pivots[column] = [entry * inverse % prime for entry in row]
                break
    return len(pivots)


def kernel_dimensions(prime, irregular):
    support = sorted(set(irregular) | {prime - degree for degree in irregular})
    reflected = [[binomial(degree, index) for degree in support]
                 for index in range(1, prime - 2, 2)]
    joint = [[binomial(degree, index) for degree in irregular]
             for index in range(prime - 2) if index not in support]
    return len(support) - rank(reflected, prime), len(irregular) - rank(joint, prime)


def bernoulli_numbers(bound):
    values = [Fraction(1), Fraction(-1, 2)]
    for degree in range(2, bound + 1):
        if degree % 2:
            values.append(Fraction(0))
        else:
            weighted = sum(comb(degree + 1, index) * values[index]
                           for index in range(0, degree, 2))
            values.append(-weighted / (degree + 1) - values[1])
    return values


def main():
    index_limit = 30
    bound = index_limit * (2 * index_limit + 1) - 1
    values = bernoulli_numbers(bound - bound % 2)
    common_divisors = []
    for degree in range(6, bound + 1, 2):
        common = gcd(values[degree].numerator, values[degree - 2].numerator)
        if common > 1:
            common_divisors.append((degree, common))
    assert common_divisors == [
        (92, 587), (338, 491), (678, 587), (828, 491), (1112, 37),
        (1258, 37), (1264, 587), (1318, 491), (1808, 491),
    ]
    complement_checks = []
    for degree, prime in common_divisors:
        assert all(prime % divisor for divisor in range(2, isqrt(prime) + 1))
        if prime < degree + 3:
            continue
        complement = prime + 1 - degree
        value = values[complement]
        numerator_residue = value.numerator % prime
        residue = numerator_residue * pow(value.denominator, -1, prime) % prime
        power_sum = sum(pow(base, complement, prime**2)
                        for base in range(1, prime)) % prime**2
        assert power_sum == prime * residue != 0
        complement_checks.append((prime, degree, complement, numerator_residue))
    assert complement_checks == [(587, 92, 496, 390), (491, 338, 154, 451)]
    assert kernel_dimensions(13, (6, 8, 10)) == (1, 0)
    assert kernel_dimensions(29, tuple(range(6, 27, 2))) == (9, 6)
    print(f'Even Bernoulli indices checked through {bound - bound % 2}.')
    print(f'Nontrivial adjacent numerator gcds: {common_divisors}')
    print(f'Complement checks by rational values and power sums: {complement_checks}')
    print('Both formal translation-kernel examples verified.')


if __name__ == '__main__':
    main()

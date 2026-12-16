"""Certify the rank of the power-residue tests on the first possible conductors."""

from math import gcd, isqrt

from flint import nmod_mat
from sympy import isprime

from verify_individual_fermat_quotient_division_primes import certified_prime


P = 16843


def splitting_primes():
    primes = []
    for depth in range(2, 6):
        limit = P-1 if depth == 2 else (3*P-5)//8
        for cofactor in range(2, limit+1, 2):
            q = cofactor*P**depth - 1
            if certified_prime(q, P):
                primes.append(q)
    assert len(primes) == len(set(primes)) == 998
    return sorted(primes)


def conductor_primes(count):
    result = []
    k = 0
    while len(result) < count:
        k += 2
        s = k*P**2+1
        assert s < P**4 and s < 2**64
        # SymPy employs deterministic Miller–Rabin bases in this range.
        if isprime(s):
            result.append(s)
    return result


def residue_column(s, primes):
    exponent = (s-1)//P
    for base in range(2, s):
        root = pow(base, exponent, s)
        if gcd(root-1, s) == 1 and pow(root, P, s) == 1:
            break
    else:
        raise AssertionError(("no group-order witness", s))
    # Since P² | s−1, every prime factor of s has a unit of order divisible
    # by P², and s < P⁴. This independently proves primality.
    value = 1
    logarithms = {}
    for i in range(P):
        logarithms[value] = i
        value = value*root % s
    assert len(logarithms) == P and value == 1
    return [logarithms[pow(q, exponent, s)] for q in primes]


def main():
    assert all(P % d for d in range(2, isqrt(P)+1))
    primes = splitting_primes()
    size = len(primes)
    extra = 45
    conductors = conductor_primes(size+extra)
    rows = [residue_column(s, primes) for s in conductors]
    matrix = nmod_mat(rows[:size], P)
    determinant = int(matrix.det())
    assert determinant != 0
    # The determinant uses the ascending conductor and splitting-prime orders.
    assert determinant == 14186
    extras = nmod_mat(rows[size:], P).transpose()
    leading = matrix.transpose().solve(-extras)
    assert matrix.transpose()*leading == -extras
    support = 1 + sum(int(leading[i, 0]) != 0 for i in range(size))
    assert support == size+1
    print(f"rows={size}, last independent conductor={conductors[size-1]}, "
          f"first dependence={conductors[size]}, det={determinant}, support={support}")
    # The kernel basis has top block 'leading' and bottom block the identity.
    # Test injectivity of coordinatewise multiplication on its symmetric square.
    generators = [[int(leading[i, j]) for j in range(extra)] for i in range(size)]
    generators += [[int(i == j) for j in range(extra)] for i in range(extra)]
    products = [[row[i]*row[j] % P for i in range(extra) for j in range(i, extra)]
                for row in generators]
    rank = nmod_mat(products, P).rank()
    assert rank == extra*(extra+1)//2
    print(f"kernel dimension={extra}, symmetric-square rank={rank}, "
          f"last permitted prime={conductors[-1]}")


if __name__ == "__main__":
    main()

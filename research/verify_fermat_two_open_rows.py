"""Exact small-prime tests for the first derivative of a component with at most four labels."""

from itertools import combinations

from flint import fmpz_poly
from sympy import primerange


def signatures(p, row):
    t = fmpz_poly([0, 1])
    phi = fmpz_poly([1]*p)

    def quotient(b):
        # (1-zeta)/(1-zeta^b), by the geometric series up to b^{-1} mod p.
        return sum(t**(a*b % p) for a in range(pow(b, -1, p))) % phi

    common = -4*(1+t**row)**2 * quotient(row)**2 % phi
    result = []
    for b in range(1, p):
        representative = common*t**b*quotient(b)**2 % phi
        # Linear probes suffice for rejection. A collision is checked in all coordinates.
        result.append((tuple(int(representative(a)) % (p*p) for a in (0, 1, -1, 2)),
                       tuple(int(representative[a]) % (p*p) for a in range(p-1))))
    return result


def tuple_sum(entries, indices, modulus, width):
    return tuple(sum(entries[i][a] for i in indices) % modulus for a in range(width))


def sums(side, size, modulus):
    probes = [entry[0] for entry in side]
    lookup = {}
    for indices in combinations(range(len(side)), size):
        key = tuple_sum(probes, indices, modulus, 4)
        lookup.setdefault(key, []).append(indices)
    return lookup


def check_small_prime(p):
    sizes = [(1, 0), (0, 1), (1, 1), (2, 1), (1, 2), (3, 1), (1, 3), (2, 2)]
    modulus = p*p
    first = signatures(p, 1)
    full_left = [item[1] for item in first]
    left_sums = [sums(first, n, modulus) for n in range(4)]
    for j in range(2, (p+1)//2):
        other = signatures(p, j)
        full_right = [item[1] for item in other]
        right_sums = [sums(other, n, modulus) for n in range(4)]
        for nleft, nright in sizes:
            left_map, right_map = left_sums[nleft], right_sums[nright]
            for key in left_map.keys() & right_map.keys():
                for left in left_map[key]:
                    for right in right_map[key]:
                        left_coefficients = tuple_sum(full_left, left, modulus, p-1)
                        right_coefficients = tuple_sum(full_right, right, modulus, p-1)
                        if left_coefficients == right_coefficients:
                            raise AssertionError(f"p={p}, j={j}, zero-based labels {left}, {right}")
    return len(sizes)*((p-1)//2-1)


def binary_test(p):
    # In characteristic two (1-T^b)^(-1) is the sum of T^(jb) over odd j.
    # Squaring and multiplying by T^b gives T^b/(1-T^b)^2.
    full = (1 << p)-1
    entries = []
    for b in range(1, (p+1)//2):
        value = sum(1 << ((2*j+1)*b % p) for j in range(1, p, 2))
        if value >> (p-1):
            value ^= full
        # Multiply by (1+T^b)^2 in F_2[T]/(T^p-1) and then reduce by Phi_p.
        shift = (2*b) % p
        rotated = ((value << shift) & full) | (value >> (p-shift))
        product = value ^ rotated
        if product >> (p-1):
            product ^= full
        assert product == (1 << b)
        entries.append(value)
    if p == 7:
        assert entries[0] ^ entries[1] ^ entries[2] == 0
    probes = [0]+entries+[first ^ second for first, second in combinations(entries, 2)]
    return len(probes) == len(set(probes))


if __name__ == "__main__":
    primes = list(primerange(5, 65))
    print(f"{sum(check_small_prime(p) for p in primes)} component-size cases "
          f"verified over {len(primes)} primes, {primes[0]} through {primes[-1]}.")
    failures = [p for p in primerange(5, 257) if not binary_test(p)]
    assert failures == [7]
    print("Binary short-sum check through 256: only p=7 fails, covered by the p^2 test.")

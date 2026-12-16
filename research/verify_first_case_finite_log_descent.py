"""Test the local descent by multiplying in O_{Q(zeta_(p^2))}/p^2."""

from collections import defaultdict
from math import comb

from flint import nmod_poly


def projected_exponents(p):
    # Take the Delta norm followed by exponent -1, the inverse of p-1 mod p.
    delta = [pow(a, p, p*p) for a in range(1, p)]
    weights = {}
    for u in delta:
        if u not in weights:
            weights[u] = pow((p-1)*u, -1, p*p)
            weights[-u % (p*p)] = -weights[u]
    terms = defaultdict(int)
    for v in delta:
        for u in delta:
            for i in range(p-1):
                weight = -weights[u]*(-1)**(p-2-i)*comb(p-2, i)
                terms[v*(u+p*i) % (p*p)] += weight
                terms[v*(-u+p*i) % (p*p)] -= weight
    assert sum(terms.values()) == 0
    return terms


def leading_term(value, p):
    # Input reduced in the xi basis. The powers (xi-1)^i, 0<=i<E,
    # have distinct valuations mod E and p/(xi-1)^E has residue -1.
    e = p*(p-1)
    coefficients = value.compose(nmod_poly([1, 1], p*p))
    initial = []
    for i, coeff in enumerate(coefficients):
        c = int(coeff)
        if c % p:
            initial.append((i, c % p))
        elif c:
            initial.append((e+i, -c//p % p))
    return min(initial, default=(2*e, 0))


def local_test(p, slopes=None):
    modulus = p*p
    x = nmod_poly([0, 1], modulus)
    phi = sum((x**(p*i) for i in range(p)), nmod_poly([], modulus))
    terms = projected_exponents(p)
    by_weight = defaultdict(list)
    for i, weight in terms.items():
        power = weight % p**3
        if power:
            by_weight[power].append(nmod_poly([0]*i+[1], modulus) % phi)
    zeros, extracted, nonzero = [], 0, 0
    n = (p-1)**2
    for y in (range(2, p) if slopes is None else slopes):
        eta = pow(y, p, modulus)
        z = nmod_poly([1], modulus)
        inv = pow(1-eta, -1, modulus)
        for weight, powers in by_weight.items():
            unit = nmod_poly([1], modulus)
            for power in powers:
                unit = unit*((1-eta*power)*inv) % phi
            # Each factor belongs to 1+(xi-1). Its p^3 power is 1 mod p^2.
            z = z*unit.pow_mod(weight, phi) % phi
        depth, coeff = leading_term(z-1, p)
        finite_log = sum(pow(i, -1, p)*pow(y, i, p) for i in range(1, p)) % p
        expected = -2*finite_log*pow(1-y, -1, p) % p
        assert depth >= n and (coeff if depth == n else 0) == expected

        # Independently lift an actual p-th root through the last Kummer level.
        root = nmod_poly([1], modulus)
        while True:
            depth, coeff = leading_term(z-root.pow_mod(p, phi), p)
            if depth >= p*p or depth % p:
                break
            root = root*(1 + coeff*(x-1).pow_mod(depth//p, phi)) % phi
            extracted += 1
        has_root = depth > p*p
        assert has_root == (finite_log == 0)
        if has_root:
            zeros.append(y)
        else:
            nonzero += 1
    return zeros, extracted, nonzero


def determinant_checks(p):
    count = 0
    for a in range(1, p):
        for b in range(1, p):
            c = (-a-b) % p
            if not c:
                continue
            a1, b1 = [-2*v*pow(a+b, -1, p) for v in (a,b)]
            b2, c2 = [-2*v*pow(b+c, -1, p) for v in (b,c)]
            c3, a3 = [-2*v*pow(c+a, -1, p) for v in (c,a)]
            assert (a1*b2*c3+b1*c2*a3) % p == 16 % p
            count += 1
    return count


if __name__ == "__main__":
    primes = (5, 7, 11, 13, 17, 19, 23, 29, 31)
    for p in primes:
        zeros, steps, nonzero = local_test(p)
        print("p, actual p-th powers, root-lift steps, nonpowers:",
              p, zeros, steps, nonzero, flush=True)
    print("three-edge determinants:", sum(determinant_checks(p) for p in primes))
    zeros, steps, nonzero = local_test(59, (2, 4))
    assert zeros == [4] and (4*4-4+1) % 59 != 0
    print("p=59 selected slopes, actual roots, steps, nonpowers:", zeros, steps, nonzero)

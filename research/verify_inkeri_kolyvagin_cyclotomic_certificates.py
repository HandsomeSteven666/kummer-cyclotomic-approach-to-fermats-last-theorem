"""Check the unstarred cyclotomic-field criteria in Kolyvagin (1995), pp. 167–169."""

from collections import Counter
from math import prod

from flint import fmpq, fmpz
from sympy import factorint, isprime, primerange, primitive_root


def irregular_spectrum(limit):
    primes = list(primerange(5, limit))
    primorial = fmpz(prod(primes))
    spectrum = {p: [] for p in primes}
    for k in range(2, limit - 2, 2):
        numerator = fmpq.bernoulli(k).numerator
        common = numerator.gcd(primorial)
        for prime, _ in common.factor():
            p = int(prime)
            if k <= p - 3:
                spectrum[p].append(k)
    return spectrum


def real_symbols(p, q, zeta, indices):
    e = (q - 1) // p
    powers = [1]
    for _ in range(1, p):
        powers.append(powers[-1] * zeta % q)
    assert len(set(powers)) == p and powers[-1] * zeta % q == 1
    logarithms = {value: j for j, value in enumerate(powers)}
    real_values = [logarithms[pow((2 - powers[a] - powers[-a]) % q, e, q)]
                   for a in range(1, (p + 1) // 2)]
    return {k: powers[sum(pow(a, -k, p) * value
                          for a, value in enumerate(real_values, start=1)) % p]
            for k in indices}


def find_field_witness(p, indices):
    for e in range(2, 2002, 2):
        q = 1 + e * p
        if e % 3 == 0 or e % p == 0 or not isprime(q):
            continue
        g = int(primitive_root(q))
        assert all(pow(g, (q - 1) // r, q) != 1 for r in factorint(q - 1))
        subgroup_generator = pow(g, p, q)
        subgroup = {pow(subgroup_generator, a, q) for a in range(e)}
        assert len(subgroup) == e
        if any((1 - v) % q in subgroup for v in subgroup):
            continue
        zeta = pow(g, e, q)
        symbols = real_symbols(p, q, zeta, sorted(set(indices) | {p - 3}))
        if all(value != 1 for value in symbols.values()):
            return q, e, g, symbols
    return None


def split_witness_examples():
    expected = {(673, 64609): {408: 48488, 502: 1},
                (673, 103643): {408: 1, 502: 62021},
                (37, 1481): {32: 28}}
    for (p, q), values in expected.items():
        assert isprime(p) and isprime(q) and (q - 1) % p == 0
        assert 2 * q < 3 * p * (p - 1)
        indices = [k for k in range(2, p - 1, 2) if fmpq.bernoulli(k).numerator % p == 0]
        e = (q - 1) // p
        zeta = pow(2, e, q)
        assert sorted(values) == indices and real_symbols(p, q, zeta, indices) == values
        # Independent full product for the eigenspace projection of 1-zeta.
        for k in indices:
            product = 1
            for a in range(1, p):
                product = product * pow((1 - pow(zeta, a, q)) % q, pow(a, -k, p), q) % q
            assert pow(product, e, q) == values[k]
        print('Split-witness example:', p, q, e, zeta, values)


def field_census(limit):
    spectrum = irregular_spectrum(limit)
    ranks = Counter()
    failures = []
    max_witness = (0, 0, 0)
    selected = {}
    for p, indices in spectrum.items():
        if not indices:
            continue
        ranks[len(indices)] += 1
        use_published_example = p == 37 and indices == [32]
        if not use_published_example and (p - 3 in indices or p - 5 in indices or any(
                (i - 2 - j - k) % (p - 1) == 0
                for i in indices for j in indices for k in indices)):
            failures.append((p, 'Bernoulli conditions', indices))
            continue
        witness = find_field_witness(p, indices)
        if witness is None:
            failures.append((p, 'local witness', indices))
            continue
        q, e, g, symbols = witness
        if use_published_example:
            assert q == 149 and all(symbols[k] != 1 for k in (32, 34))
        max_witness = max(max_witness, (e, p, q))
        if p in (37, 157, 491, 8089, 9857) or len(indices) >= 4:
            selected[p] = (indices, q, e, g, symbols)
    print('All primes >=5:', len(spectrum), 'irregular rank counts:', sorted(ranks.items()))
    print('Failures:', failures, 'largest (e,p,q):', max_witness)
    print('Selected witnesses:', selected)
    assert limit != 10000 or (len(spectrum) == 1227 and ranks == {1: 379, 2: 102, 3: 16}
                              and not failures and max_witness == (152, 9533, 1449017))


if __name__ == '__main__':
    split_witness_examples()
    field_census(10000)

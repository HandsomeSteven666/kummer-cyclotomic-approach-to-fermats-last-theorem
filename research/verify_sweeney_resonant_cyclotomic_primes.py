"""Check Sweeney's four resonant exponents and the irregular primes just past 2**31."""

import json
from math import isqrt
from pathlib import Path
from tempfile import TemporaryDirectory

from flint import nmod_mat
from sympy import factorint, isprime, primerange, primitive_root

from verify_inkeri_kolyvagin_cyclotomic_certificates import real_symbols
from verify_third_prime_hho_unit import build, native_product, small


def hankel_determinant(p, q, g, zeta, order):
    e = (q - 1) // p
    step = isqrt(p) + 1
    baby = {pow(zeta, i, q): i for i in range(step)}
    giant = pow(zeta, -step, q)
    values = []
    a = 1
    for _ in range(2 * order):
        root = pow(zeta, a, q)
        residue = pow((2 - root - pow(root, -1, q)) % q, e, q)
        lookup = residue
        for index in range(step + 1):
            if lookup in baby:
                logarithm = (index * step + baby[lookup]) % p
                assert pow(zeta, logarithm, q) == residue
                values.append(logarithm)
                break
            lookup = lookup * giant % q
        else:
            raise ArithmeticError('No logarithm to the chosen root of unity')
        a = a * g % p
    differences = [(x - y) % p for x, y in zip(values, values[1:])]
    return int(nmod_mat([[differences[i + j] for j in range(order)]
                         for i in range(order)], p).det())


# p, exponent multiplier e, complete irregular weights from HHO, target rank
DATA = [(16843, 22, [16840], 2),
        (2124679, 64, [701898, 2124676], 16),
        (8175347, 50, [5209956, 5303556, 7181444, 8081744], 288),
        (157528237, 16, [60493922, 109011078], 16)]


def certificates():
    for p, e, weights, h in DATA:
        yield p, e, weights, h, int(primitive_root(p)), int(primitive_root(e * p + 1))
    for ordinal, e in [('third', 94), ('fourth', 10), ('fifth', 44), ('eighth', 10)]:
        path = Path(__file__).with_name(f'{ordinal}_prime_hho_bernoulli_certificate.json')
        sieve = json.loads(path.read_text(encoding='utf-8'))
        p, g, weights = sieve['p'], sieve['g'], sieve['irregular']
        assert sieve['tested'] == (p - 3) // 2 and len(weights) in (1, 2)
        yield p, e, weights, {1: 2, 2: 16}[len(weights)], g, 2


EXPECTED = {
    16843: (729, [168587]),
    2124679: (2083124, [8387334, 108227086]),
    8175347: (4923862, [50407262, 277159751, 23715339, 109704356]),
    157528237: (110671754, [580875575, 390307929]),
    2147483713: (45546968, [195108551207]),
    2147483743: (1362655784, [21025374484, 1734084217]),
    2147483777: (1904780438, [47185683613]),
    2147483857: (896877352, [12264123438]),
}


def run():
    regular_primes = {2147483659, 2147483693, 2147483783, 2147483813}
    large_irregular = {p for p in EXPECTED if p > 2**31}
    assert set(primerange(2**31, 2147483867)) == regular_primes | large_irregular
    with TemporaryDirectory() as directory:
        exe, _, _ = build(Path(directory), 'g++')
        small(exe)
        for p, e, weights, h, g, base in certificates():
            q = e * p + 1
            assert isprime(p) and isprime(q) and (len(weights) + 2)**2 < p
            assert pow(2, p - 1, p * p) != 1
            if p < 2**31:
                assert any((i - 2 - j - k) % (p - 1) == 0
                           for i in weights for j in weights for k in weights)
            root = int(primitive_root(q))
            for prime, generator in ((p, g), (q, root)):
                assert all(pow(generator, (prime - 1) // r, prime) != 1 for r in factorint(prime - 1))
            zeta = pow(base, e, q)
            assert zeta != 1 and pow(zeta, p, q) == 1
            subgroup = {pow(root, p * j, q) for j in range(e)}
            assert len(subgroup) == e and not any((1 - v) % q in subgroup for v in subgroup)
            determinant = hankel_determinant(p, q, g, zeta, h)
            symbols = [pow(native_product(exe, p, q, zeta, k, g, 8)[0], e, q) for k in weights]
            assert determinant != 0 and all(value != 1 and pow(value, p, q) == 1 for value in symbols)
            if p == 16843:
                assert symbols == list(real_symbols(p, q, zeta, weights).values())
            assert (determinant, symbols) == EXPECTED[p]
            print(p, q, g, base, zeta, h, determinant, symbols, flush=True)


if __name__ == '__main__':
    run()

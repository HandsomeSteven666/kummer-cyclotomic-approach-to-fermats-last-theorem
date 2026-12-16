"""Exact mixed-minor certificates for new prime denominators above 99."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from math import gcd, prod
from time import monotonic

from flint import ctx, fmpz_poly

from verify_common_factors_of_the_two_pollaczek_minors import exponent_blocks, polynomial_determinant
from verify_first_case_pollaczek_large_prime_denominators import certify_prime, reciprocal_trace


CERTIFICATES = {
    101: ((1423, 1438, 1500), (438706, 452421), {
        2: 28, 3: 2, 5: 228, 7: 1, 13: 1, 19: 2, 61: 2, 101: 8, 601: 4, 1201: 2, 5701: 2, 6701: 2,
        18701: 4, 52951: 2, 54371: 2, 599491: 2, 1493651: 2, 12355051: 2, 1255817401: 2,
        709068505801: 2, 58884077243434864347851: 2,
    }),
    103: ((1487, 1510, 1549), (473769, 483029), {
        2: 36, 3: 18, 5: 11, 7: 9, 13: 2, 17: 55, 23: 1, 103: 12, 239: 2, 613: 2, 1021: 4,
        3299: 2, 233683: 2, 7707223: 2, 17247691: 4, 100458793666879: 2, 123953701101455911613: 2,
        60417254667158883466061055469: 2,
    }),
    107: ((1608, 1625, 1685), (540248, 554087), {
        2: 4, 3: 16, 5: 2, 23: 1, 53: 50, 109: 4, 743: 4, 3181: 1, 9859: 4, 304009: 2, 1598587: 2,
        2886593: 4, 10109009: 2, 7762787405087851: 2, 64868018727424243: 2,
        1827219997313025527: 2, 340411510885100431606787699221: 2,
    }),
    109: ((1677, 1696, 1747), (578976, 592298), {
        2: 56, 3: 221, 5: 3, 7: 1, 13: 3, 17: 4, 19: 2, 37: 10, 103: 2, 109: 4, 127: 8, 379: 2,
        1009: 4, 2377: 2, 3187: 2, 22483: 2, 47629: 2, 129763: 2, 2230759: 2, 34465933: 2,
        9431866153: 4, 144218626120352809: 2, 7225241488211218811391927451: 2,
    }),
    113: ((1807, 1842, 1861), (660947, 666867), {
        2: 711, 3: 18, 5: 8, 7: 40, 11: 1, 13: 11, 17: 4, 41: 2, 71: 2, 113: 2, 127: 2, 281: 2,
        1597: 2, 2137: 2, 2689: 2, 5419: 2, 7393: 2, 14449: 2, 33181: 2, 47609: 2, 99709: 2,
        83685281: 2, 1338273009109: 2, 11853470598257: 4, 3747533743340403014797054313: 2,
    }),
    127: ((2291, 2338, 2381), (988812, 1003245), {
        2: 164, 3: 85, 5: 15, 7: 72, 13: 10, 19: 11, 37: 2, 43: 20, 113: 2, 181: 2, 197: 2,
        547: 4, 631: 2, 673: 2, 883: 7, 1303: 2, 2647: 2, 3079: 4, 6007: 2, 8461: 2, 36037: 2,
        62497: 2, 626599: 4, 2185471: 2, 310631203: 2, 1126755757: 2, 10360369321: 2,
        404502990175243: 2, 1383982596554597891267948732467: 2,
    }),
}


def stripped(rows, max_order, determinant=polynomial_determinant):
    f = determinant(rows)
    assert f and f.leading_coefficient() == 1 and abs(f[0]) == 1
    for q in range(1,max_order+1):
        phi = fmpz_poly.cyclotomic(q)
        while True:
            quotient, remainder = divmod(f,phi)
            if remainder:
                break
            f = quotient
    return reciprocal_trace(f)


def threaded_resultant(left, right):
    ctx.threads = 4
    return abs(int(fmpz_poly(left).resultant(fmpz_poly(right))))


def verify(n, use_crt=False):
    assert n in CERTIFICATES
    start = monotonic()
    head, tail = exponent_blocks(n)
    max_order = max(55, (n-1)//2)
    determinant = polynomial_determinant
    if use_crt:
        from pollaczek_polynomial_determinant_crt import polynomial_determinant_crt
        determinant = polynomial_determinant_crt
    a = stripped(head, max_order, determinant)
    print(f'n={n}, head degree {a.degree()}, elapsed {monotonic()-start:.1f}s', flush=True)
    divisors, degrees = [], [a.degree()]
    futures = []
    with ProcessPoolExecutor(max_workers=2) as pool:
        for i in (0, -1):
            rows = head.copy()
            rows[i] = tail[i]
            b = stripped(rows, max_order, determinant)
            degrees.append(b.degree())
            print(f'n={n}, mixed row {i}, degree {b.degree()}, elapsed {monotonic()-start:.1f}s', flush=True)
            futures.append(pool.submit(threaded_resultant,list(map(int,a)),list(map(int,b))))
        for future in futures:
            value = future.result()
            assert value > 0
            divisors.append(value)
            print(f'n={n}, resultant bits {value.bit_length()}, elapsed {monotonic()-start:.1f}s', flush=True)
    common = gcd(*divisors)
    print(f'n={n}, gcd = {common}', flush=True)
    expected_degrees, expected_bits, prescribed = CERTIFICATES[n]
    assert tuple(degrees) == expected_degrees
    assert tuple(value.bit_length() for value in divisors) == expected_bits
    factors = prescribed.items()
    print(f'n={n}, factors = {factors}', flush=True)
    assert all(e > 0 for _, e in factors) and prod(int(p)**e for p,e in factors) == common
    for p, _ in factors:
        p = int(p)
        certify_prime(p)
        assert p <= 23508619214686598823745906014 or pow(2,p-1,p*p) != 1
    print(f'n={n}: all possible first-case exceptional primes eliminated, elapsed {monotonic()-start:.1f}s', flush=True)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('n', type=int, nargs='+')
    parser.add_argument('--crt', action='store_true', help='independent fast modular polynomial determinants (64-bit FLINT 3.6.0)')
    args = parser.parse_args()
    for n in args.n:
        verify(n,args.crt)

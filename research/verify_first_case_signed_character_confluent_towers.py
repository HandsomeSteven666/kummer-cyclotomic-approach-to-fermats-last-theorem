"""Exact checks of the signed moments and of every low 5-power conductor at 7."""

from math import gcd

from flint import fmpq, fmpz_poly, nmod_mat, nmod_poly


def check_prime_formula():
    for prime in range(5, 180, 2):
        if any(prime % j == 0 for j in range(2, int(prime**0.5)+1)):
            continue
        for k in range(1, prime-1, 2):
            actual = sum((-1)**s*pow(s, k, prime) for s in range(1, prime)) % prime
            if k < prime-2:
                b = fmpq.bernoulli(k+1)
                expected = 2*(1-pow(2, k+1, prime))*int(b.p)
                expected *= pow(int(b.q)*(k+1), -1, prime)
            else:
                expected = -2*((pow(2, prime-1, prime**2)-1)//prime)
            assert actual == expected % prime


def check_induction():
    for p in (5, 7, 11, 13):
        for k in range(1, p-1, 2):
            base = sum((-1)**s*pow(s, k, p) for s in range(1, p))
            for cofactor in (1, 3, 9, 15, 21, 35, 45, 75):
                n = cofactor*p
                expected = base
                for divisor in (3, 5, 7):
                    if divisor != p and n % divisor == 0:
                        expected *= 1-pow(divisor, k, p)
                actual = sum((-1)**s*pow(s, k, p) for s in range(1, n) if gcd(s, n) == 1)
                assert (actual-expected) % p == 0


def check_two_prime_tower():
    x = nmod_poly([0, 1], 7)
    assert all(sum((-1)**r*pow(r, k, 7) for r in range(1, 7)) % 7 for k in (1, 3, 5))
    n, count = 5, 0
    while n <= 392*25**3:
        order = 4*n//5
        assert pow(2, order, n) == 1 and pow(2, order//2, n) != 1
        if n > 5:
            assert pow(2, order//5, n) != 1
        coefficient_tables = [
            [sum((-1)**t*pow(r+t*n, k or 6, 7) for t in range(7)) % 7 for r in range(7)]
            for k in range(6)
        ]
        rows = [bytearray(order) for _ in range(6)]
        r = 1
        for j in range(order):
            sign = -1 if r % 2 else 1
            for k, table in enumerate(coefficient_tables):
                rows[k][j] = sign*table[r % 7] % 7
            r = r*2 % n
        assert r == 1
        for k, row in enumerate(rows):
            sign = -1 if k % 2 else 1
            modulus = x**(order//2)+sign
            if n > 5:
                modulus //= x**(order//10)+sign
            assert nmod_poly(list(row), 7).gcd(modulus).degree() == 0
            count += 1
        print(f"5-part {n}: all six signed-character polynomials are coprime.", flush=True)
        n *= 5
    assert count == 54


def check_cubic_derivative():
    data = (
        (7, 2, [5, 6, 2, 3, 3], [6, 41, 293]),
        (31, 5, [22, 29, 9, 6, 23, 20, 28, 2, 6, 16, 18, 15, 17, 4, 24, 17,
                 18, 1, 30, 28, 26, 4, 27, 26, 20, 12, 6, 3, 3], [30, 929]),
    )
    x = fmpz_poly([0, 1])
    quartic = x**4-3*x**3+5*x**2-3*x+1
    assert quartic(4) % 7 == quartic(1-4) % 7 == 0
    assert fmpz_poly.cyclotomic(10)(1-5) % 31 == 0
    for prime, eta, expected, ordinary_ranks in data:
        moments = [sum(pow(s, k, prime)*pow(eta, s, prime) for s in range(1, prime)) % prime
                   for k in range(1, prime-1)]
        assert moments == expected and all(moments)
        assert moments[0] == -eta*pow(eta-1, -1, prime) % prime
        for a, ordinary_rank in enumerate(ordinary_ranks, start=1):
            n = prime**a
            units = [s for s in range(1, n) if s % prime]
            for r in range(1, prime):
                positive = sum(pow(eta, s, prime) for s in range(r, n, prime)) % prime
                weighted = sum(s*pow(eta, s, prime) for s in range(r, n, prime)) % prime
                assert positive == pow(eta, r, prime) and weighted == r*positive % prime
            h = len(units)
            rows, derivative = [[1]*h], []
            for b in units:
                inverse = pow(b, -1, n)
                indices = [j*inverse % n for j in units]
                for k in (1, 2):
                    rows.append([pow(eta, k*s % 3, prime) for s in indices])
                derivative.append([s*pow(eta, (b+n)*s % 3, prime) % prime for s in indices])
            assert nmod_mat(rows, prime).rank() == ordinary_rank
            assert nmod_mat(rows+derivative, prime).rank() == h
            print(f"Cubic reduction at {n}: ordinary rank {ordinary_rank}, confluent rank {h}.")


if __name__ == "__main__":
    check_prime_formula()
    check_induction()
    check_two_prime_tower()
    check_cubic_derivative()

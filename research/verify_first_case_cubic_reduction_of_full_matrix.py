"""Exact small-conductor checks for cubic reductions of the full row matrix."""

from math import gcd

from flint import fmpz_poly, nmod_mat, nmod_poly

from verify_common_factors_of_the_two_pollaczek_minors import exponent_blocks


def check_dyadic_low_conductors(prime, xi, s):
    x = nmod_poly([0, 1], prime)
    assert pow(xi, 3, prime) == 1 and xi != 1
    assert (prime**2 - 1) % 2**s == 0 and (prime**2 - 1) % 2**(s+1) != 0
    assert pow(-pow(2, -1, prime), 2**s, prime) != 1
    count = 0
    for exponent in range(2, 2*s):
        n = 2**exponent
        order = n//4
        modulus = x-1 if order == 1 else x**(order//2)+1
        units = [pow(5, k, n) for k in range(order)]
        assert len(set(units)) == order and all(u % 4 == 1 for u in units)
        for sign in (1, -1):
            coefficients = [(pow(xi, u, prime)+sign*pow(xi, n-u, prime)) % prime
                            for u in units]
            assert nmod_poly(coefficients, prime).gcd(modulus).degree() == 0
            count += 1
    return count


def check_fourier_rows(prime, xi, d=3):
    count = 0
    for n in range(4, 66):
        if gcd(n, d) > 1:
            continue
        units = [j for j in range(1, n) if gcd(j, n) == 1]
        head, tail = exponent_blocks(n)
        t = pow(xi, n, prime)
        actual = []
        for offset, norm, rows in ((0, 1, head), (n, 2, tail)):
            for b, row in zip(units, rows):
                m = b+offset
                values = []
                for j, e in zip(units, row):
                    r = -j*pow(b, -1, n) % n
                    assert n*(e+norm)-j == m*r
                    coordinate = pow(t, e+norm, prime)*pow(xi, -j, prime) % prime
                    assert coordinate == pow(xi, m*r, prime)
                    values.append(coordinate)
                actual.append(values)
        translated = []
        for b in units:
            inverse = pow(b, -1, n)
            indices = [-j*inverse % n for j in units]
            translated.extend([[int(r%d == c) for r in indices] for c in range(d)])
        rank = nmod_mat(translated, prime).rank()
        assert nmod_mat(actual, prime).rank() == rank
        assert nmod_mat(actual+translated, prime).rank() == rank
        if d == 3 and n & (n-1) == 0:
            assert rank == len(units)
        count += 1
    return count


def check_fifth_power_conductors(prime, eta, field_degree, s):
    x = nmod_poly([0, 1], prime)
    cardinality = prime**field_degree
    Q = 5**s
    assert (cardinality-1) % (4*Q) == 0 and (cardinality-1) % (5*Q) != 0
    n, count = 5, 0
    while n <= 18*Q**3:
        order = 4*n//5
        residue, values, seen = 1, [], set()
        for _ in range(order):
            seen.add(residue)
            values.append(pow(eta, residue, prime))
            residue = residue*2 % n
        assert residue == 1 and len(seen) == order
        modulus = x**order-1
        if n > 5:
            modulus //= x**(order//5)-1
        assert nmod_poly(values, prime).gcd(modulus).degree() == 0
        n *= 5
        count += 1
    return count


def check_seventh_power_conductors(prime, d, Q):
    x = nmod_poly([0, 1], prime)
    assert (prime**6-1) % Q == 0 and (prime**6-1) % (7*Q) != 0
    n, count = 7, 0
    while n <= 4*d*d*Q**3:
        order = 6*n//7
        assert all(pow(3, order//p, n) != 1 for p in (2, 3, 7) if order % p == 0)
        residue = 1
        real = bytearray(order)
        imag = bytearray(order)
        for j in range(order):
            if prime == 31:
                real[j] = pow(5, residue, prime)
            else:
                real[j] = (1, 0, 2, 0)[residue % 4]
                imag[j] = (0, 1, 0, 2)[residue % 4]
            residue = residue*3 % n
        assert residue == 1
        separable_order = order//3 if prime == 3 else order
        modulus = x**separable_order-1
        if n > 7:
            modulus //= x**(separable_order//7)-1
        elif prime == 31:
            modulus //= x-1
        polynomial = nmod_poly(list(real), prime)
        if prime == 3:
            polynomial = polynomial**2+nmod_poly(list(imag), prime)**2
        assert polynomial.gcd(modulus).degree() == 0
        n *= 7
        count += 1
    return count


def check_cyclotomic_lattice():
    x = fmpz_poly([0, 1])
    for q in (3, 5, 7, 11, 13, 17, 19, 23, 29):
        m, n = q-1, q**3
        generator = next(i for i in range(1, q) if len({pow(i, j, q) for j in range(m)}) == m)
        root = pow(generator, q**2, n)
        polynomial = fmpz_poly.cyclotomic(m)
        k = polynomial.degree()
        assert polynomial(root) % n == 0
        coordinates = [tuple(int((x**t % polynomial)[j]) for j in range(k)) for t in range(m)]
        for d in (3, 4):
            assert len({tuple(v % d for v in row) for row in coordinates}) == m
        B = max(sum(abs(v) for v in row) for row in coordinates)
        point = [(2*B+1)**j for j in range(k)]
        assert all(sum(a*b for a, b in zip(row, point)) for row in coordinates)
        powers = [pow(root, j, n) for j in range(k)]
        for j, row in enumerate(coordinates):
            assert sum(a*b for a, b in zip(row, powers)) % n == pow(root, j, n)


def check_fixed_cofactor_operator():
    prime, eta, Q, w, M = 31, 5, 5, 2, 125
    assert pow(w, Q, prime) == 1 and w != 1
    for u in (1, 2, 4, 7, 11, 31):
        z = w*pow(eta, M, prime) % prime
        coeff = (1-pow(eta, u*Q*M, prime)) % prime
        assert coeff
        for b in range(u):
            values = [0]*u
            for j in range(u*Q):
                values[(b+j*M) % u] += pow(z, j, prime)
            for index in range(u):
                difference = values[index]-z*values[(index-M) % u]
                assert difference % prime == (coeff if index == b else 0)


if __name__ == "__main__":
    x = fmpz_poly([0, 1])
    quartic = x**4-3*x**3+5*x**2-3*x+1
    tenth = fmpz_poly.cyclotomic(10)(1-x)
    assert quartic(4) % 7 == quartic(1-4) % 7 == 0
    assert tenth(5) % 31 == 0
    assert all(int(c) % 3 == 0 for c in quartic-(x*x+1)**2)
    for prime, xi, s in ((7, 2, 4), (31, 5, 6)):
        count = check_dyadic_low_conductors(prime, xi, s)
        cases = check_fourier_rows(prime, xi)
        print(f"Characteristic {prime}: {count} coprime character polynomials and {cases} original row spaces.")
    assert pow(5, 2, 13) == 12
    cases = check_fourier_rows(13, 5, d=4)
    print(f"Checked all four bins against the two original row blocks at {cases} odd denominators.")
    for prime, eta, d, s in ((7, 2, 4, 2), (31, 5, 2, 1)):
        count = check_fifth_power_conductors(prime, eta, d, s)
        print(f"Characteristic {prime}: all {count} small powers of five passed the exact polynomial check.")
    for prime, d, Q in ((31, 3, 49), (3, 4, 7)):
        count = check_seventh_power_conductors(prime, d, Q)
        print(f"Characteristic {prime}: all {count} small powers of seven passed the exact polynomial check.")
    check_cyclotomic_lattice()
    check_fixed_cofactor_operator()
    print("Checked the cyclotomic lattice coordinates and distinct characters at nine odd primes.")
    print("Checked the geometric-sum operator at six fixed cofactors, including the residue characteristic.")

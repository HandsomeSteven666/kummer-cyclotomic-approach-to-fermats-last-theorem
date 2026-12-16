"""Local checks of the conditional descent and the central prime splitting criterion."""

from math import gcd
from flint import fmpz


def phi_layer(u, v, p, i):
    power = p ** (i - 1)
    x, y = u**power, v**power
    return sum(x**r * y ** (p - 1 - r) for r in range(p))


def valuation(n, p):
    assert n
    r = 0
    while n % p == 0:
        n //= p
        r += 1
    return r


def product_and_support():
    count = 0
    for p in (5, 7, 11):
        for k in (1, 2, 3):
            for x, y in ((p-1, 1), (p+1, -1), (p-2, 2)):
                values = [phi_layer(-x, y, p, i) for i in range(1, k+1)]
                total = x+y
                prime_to_p = [(x+y)//p**valuation(x+y, p)]
                for val in values:
                    assert val > p and valuation(val, p) == 1
                    prime_to_p.append(val//p)
                    total *= val
                assert total == x**(p**k)+y**(p**k)
                assert valuation(total, p) == valuation(x+y, p)+k
                assert all(gcd(abs(u), abs(v)) == 1 for n, u in enumerate(prime_to_p)
                           for v in prime_to_p[:n])
                for d in range(k):
                    low = x**(p**(k-d))+y**(p**(k-d))
                    for val in values[k-d:]:
                        low *= val
                    assert low == total
                count += 1
    return count


def kth_root_of_unity(q, p, k):
    exponent = (q-1)//p**k
    for g in range(2, q):
        u = pow(g, exponent, q)
        if pow(u, p**(k-1), q) != 1:
            return u
    raise AssertionError("No primitive root in residue field")


def prescribed_lifts(p, k, q, z, marked_layer=None):
    if marked_layer is None:
        marked_layer = k
    checks = 0
    for d in (1, 2, p):
        y, c, x, modulus = 1, q**d, -z % q, q
        for _ in range(p*d+1):
            precision = modulus*q
            error = (pow(x, p**k, precision)+1+pow(c, p, precision)) % precision
            derivative = p**k*pow(x, p**k-1, q)
            x += modulus*((-error//modulus)*pow(derivative, -1, q) % q)
            modulus = precision
        assert (pow(x, p**k, modulus)+1+pow(c, p, modulus)) % modulus == 0
        a = pow(x, p**(k-1), modulus)
        e = (modulus//q)*(q-1)
        assert pow(a+c, e//p**k, modulus) == pow(1+c, e//p**k, modulus) == 1
        central = p*(a+1) % modulus
        assert pow(p**k*(x+y), e//p, modulus) == 1
        if marked_layer == k:
            assert pow(central, e//p, modulus) == 1
        else:
            assert valuation(central, q) == p*d
            assert pow(central//q**(p*d), (q-1)//p, q) == 1
        for i in range(1, k+1):
            xi = pow(-x, p**(i-1), modulus)
            phi_over_p = sum(pow(xi, j, modulus) for j in range(p)) * pow(p, -1, modulus)
            if i != marked_layer:
                assert pow(phi_over_p, e//p, modulus) == 1
            else:
                value = phi_over_p % modulus
                assert valuation(value, q) == p*d
                assert pow(value//(q**(p*d)), (q-1)//p, q) == 1
        checks += 1
    return checks


def find_oriented_examples(p, k):
    for cofactor in range(1, 100000):
        q = p**(k+1) * cofactor+1
        if not fmpz(q).is_prime():
            continue
        generator = kth_root_of_unity(q, p, k)
        for j in range(1, p**k):
            if j % p == 0:
                continue
            z = pow(generator, j, q)
            units = [p*(1-pow(z, p**(k-1), q))]
            for s in range(2, k+1):
                xi = pow(z, p**(k-s), q)
                units.append(sum(pow(xi, t, q) for t in range(p)) * pow(p, -1, q))
            if all(pow(unit, (q-1)//p, q) == 1 for unit in units):
                return q, z, prescribed_lifts(p, k, q, z)
    raise AssertionError("No example found")


def marked_nonzero_reading(p, k, i):
    for cofactor in range(1, 100000):
        q = p**(k+1)*cofactor+1
        if cofactor % p == 0 or not fmpz(q).is_prime() or pow(p, (q-1)//p, q) == 1:
            continue
        generator = kth_root_of_unity(q, p, i)
        for j in range(1, p**i):
            if j % p == 0:
                continue
            z = pow(generator, j, q)
            units = [p**k*(1-z)]
            for ell in range(1, i):
                xi = pow(z, p**(ell-1), q)
                units.append(sum(pow(xi, r, q) for r in range(p))*pow(p, -1, q))
            if any(pow(unit, (q-1)//p, q) != 1 for unit in units):
                continue
            base = pow(z, p**(i-1), q)
            powers = [pow(base, r, q) for r in range(p)]
            A = powers.index(pow(p, (q-1)//p, q))
            B = powers.index(pow(1-base, (q-1)//p, q))
            assert A and (B+(k+1-i)*A) % p == 0
            return q, z, A, B, prescribed_lifts(p, k, q, z, i)
    raise AssertionError("No marked prime with nonzero reading found")


def global_reciprocity_tests():
    p, i = 5, 2
    n = p**i
    count = 0
    for x in (1, 61, 62, 63, 124):
        y = 125-x
        factors = fmpz(phi_layer(-x, y, p, i)//p).factor()
        all_units = pow(y, p-1, p**(i+1)) == 1
        exponents = [0]*(7 if all_units else 5)
        for prime, multiplicity in factors:
            q = int(prime)
            z = -x*pow(y, -1, q) % q
            formal_roots = [pow(z, r, q) for r in range(n)]
            assert len(set(formal_roots)) == n
            tests = [p, (1-z)*(1-pow(z, -1, q))]
            for a in (2, 3, 7):
                weight = ((1-a)*pow(2, -1, n)) % n
                tests.append(pow(z, weight, q)*(1-pow(z, a, q))*pow(1-z, -1, q))
            if all_units:
                tests.extend((z, 1-z))
            for pos, u in enumerate(tests):
                log = formal_roots.index(pow(u, (q-1)//n, q))
                exponents[pos] += log*int(multiplicity)
        assert all(e % n == 0 for e in exponents)
        count += len(exponents)
    return count


def simultaneous_congruences():
    count = 0
    for p in (5, 7, 11):
        for k in (1, 2, 3):
            y = 1+p**(k+1)
            x = -y+p**(k+3)
            for i in range(1, k+1):
                assert (phi_layer(-x, y, p, i)//p-1) % p**(k+i) == 0
                count += 1
    return count


if __name__ == "__main__":
    print("integer factorization and support checks:", product_and_support())
    for p, k in ((5, 1), (5, 2), (5, 3), (7, 1), (7, 2), (11, 1)):
        print("p,k; q, oriented root, checked lifts:", p, k, find_oriented_examples(p, k))
    for i in (2, 3):
        print("p,k,i; q, oriented root, A, B, checked lifts:", 5, 3, i,
              marked_nonzero_reading(5, 3, i))
    print("order-25 aggregate reciprocity checks:", global_reciprocity_tests())
    print("simultaneous cyclotomic congruences:", simultaneous_congruences())

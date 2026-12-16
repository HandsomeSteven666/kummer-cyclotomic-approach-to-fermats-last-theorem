"""Local cyclotomic computations and a non-Fermat number field example."""

from itertools import combinations
from math import comb, gcd
from flint import fmpz_mat
from sympy import isprime, primerange

from verify_fermat_linear_root_sum import power_root


class CyclotomicRing:
    """Z[zeta_p]/(modulus), with the last cyclic coefficient normalized to zero."""

    def __init__(self, p, modulus):
        self.p, self.modulus = p, modulus
        self.one = self.monomial(0)

    def monomial(self, i):
        a = [0] * self.p
        a[i % self.p] = 1
        return self.reduce(a)

    def reduce(self, a):
        return tuple((v - a[-1]) % self.modulus for v in a)

    def add(self, a, b, scale=1):
        return self.reduce([x + scale * y for x, y in zip(a, b)])

    def mul(self, a, b):
        coeffs = [0] * self.p
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                coeffs[(i + j) % self.p] += x * y
        return self.reduce(coeffs)

    def power(self, a, exponent):
        result = self.one
        while exponent:
            if exponent % 2:
                result = self.mul(result, a)
            a = self.mul(a, a)
            exponent //= 2
        return result

    def sigma(self, a, k):
        return self.reduce([a[i * pow(k, -1, self.p) % self.p] for i in range(self.p)])

    def pi_valuation(self, a):
        bounds = []
        for j in range(self.p - 1):
            coefficient = sum(comb(i, j) * a[i] for i in range(j, self.p - 1))
            coefficient %= self.modulus
            if coefficient:
                v = 0
                while coefficient % self.p == 0:
                    coefficient //= self.p
                    v += 1
                bounds.append((self.p - 1) * v + j)
        return min(bounds, default=float("inf"))


def projected_log(ring, t, digits):
    p, e = ring.p, ring.p - 1
    modulus = p**digits
    product = ring.one
    for i in range(1, p):
        factor = ring.add(ring.one, ring.monomial(i), t)
        product = ring.mul(product, ring.power(factor, i))
    difference = ring.add(product, ring.one, -1)
    term = ring.one
    result = (0,) * p
    for j in range(1, 2 * digits + 1):
        term = ring.mul(term, difference)
        unit, part = j, 1
        while unit % p == 0:
            unit //= p
            part *= p
        assert all(x % part == 0 for x in term)
        summand = tuple(x // part for x in term)
        result = ring.add(result, summand, (-1)**(j+1) * pow(unit, -1, modulus))
    projection = (0,) * p
    for i in range(1, p):
        teich = pow(i, p**digits, modulus)
        projection = ring.add(projection, ring.sigma(result, i), teich * pow(e, -1, modulus))
    return tuple(x % modulus for x in projection)


def wild_checks():
    count = 0
    for p in (5, 7, 11, 13):
        digits = 15
        modulus = p**digits
        ring = CyclotomicRing(p, p ** (digits + 3))
        for h in (2, 3, 4):
            for unit in (1, -2, 3):
                x = unit * p**h
                z = power_root(1 + x**p, p, digits + 3)
                y = -x * pow(z, -1, ring.modulus) % ring.modulus
                left, right = (projected_log(ring, t, digits) for t in (x, y))
                small_ring = CyclotomicRing(p, modulus)
                total = small_ring.add(left, right)
                assert small_ring.pi_valuation(left) == (h + 1) * (p - 1) - 1
                assert small_ring.pi_valuation(total) == (2*h + 1) * (p - 1) - 1
                omega_two = pow(2, p**digits, modulus)
                slope = 1 + x * pow(omega_two, -1, modulus)
                remaining = small_ring.add(right, left, slope)
                assert small_ring.pi_valuation(remaining) >= (3*h + 1) * (p - 1) - 1
                count += 1
    return count


def gaussian_checks():
    count = 0
    for p, q in ((5, 101), (7, 197), (11, 727)):
        for h in (1, 2, 3):
            modulus = q ** (2*h+2)
            # A Teichmuller lift of a primitive pth root.
            root = next(i for i in range(2, q) if pow(i, p, q) == 1)
            xi = pow(root, q ** (2*h+1), modulus)
            x = q**h
            # 1+x^p is already 1 at this precision.
            assert x**p % modulus == 0
            for d in range(p):
                z = pow(xi, d, modulus)
                G0 = sum(pow(xi, i*(i+1)//2, modulus) for i in range(p))
                acc, term = 0, 1
                for i in range(p-1, -1, -1):
                    acc += pow(z, i, modulus) * term
                    term = term * (x + pow(xi, -i, modulus)) % modulus
                K = acc * pow(G0, -1, modulus) * pow(z, -(p-1)//2, modulus) % modulus
                phase = pow(xi, -d*d*pow(2, -1, p), modulus)
                if d == 0:
                    assert (K - 1 - x*x*pow(1 - xi**2, -1, modulus)) % (q ** (2*h+1)) == 0
                else:
                    slope = -(1 - pow(z, -1, modulus)) * pow(1 - xi, -1, modulus)
                    assert (K - phase*(1 + slope*x)) % (q ** (h+1)) == 0
                count += 1
    return count


def class_field_example():
    p = 5
    ring = CyclotomicRing(p, p**4)
    radicals = []
    for sign in (1, -1):
        product = ring.one
        for i in range(1, p):
            base = ring.add(tuple(2*x for x in ring.one), ring.monomial(i), sign)
            product = ring.mul(product, ring.power(base, i))
        radicals.append(product)
    kernel = []
    for b in range(p):
        rad = ring.mul(radicals[0], ring.power(radicals[1], b))
        depth = ring.pi_valuation(ring.add(ring.power(rad, 4), ring.one, -1))
        if depth >= 6:
            kernel.append((b, depth))
    assert len(kernel) == 1
    b, depth = kernel[0]
    for q in primerange(11, 5000):
        if (q - 1) % p or pow(341, (q-1)//p, q) != 1:
            continue
        xi = next(i for i in range(2, q) if pow(i, p, q) == 1)
        rad = 1
        for i in range(1, p):
            z = pow(xi, i, q)
            rad *= pow(2+z, i, q)*pow(2-z, i*b, q)
            rad %= q
        symbol = pow(rad, (q-1)//p, q)
        if symbol not in (0, 1):
            print(f"Q(zeta5, 341^(1/5)): exponent={b}, pi-depth={depth}, "
                  f"q={q}, zeta={xi}, radical={rad}, symbol={symbol}")
            return
    raise AssertionError("No witness found")


def layer_checks():
    count = 0
    for p in (5, 7, 11):
        for d in (1, 2, 3):
            start = p**d
            q = next(q for q in primerange(start + 1, 500 * start)
                     if (q-1) % start == 0 and (q-1) % (p*start))
            for D in range(1, d+4):
                residue_degree = p**max(D-d, 0)
                digit = (pow(q, residue_degree, p**(D+1)) - 1) // p**D
                assert digit % p == ((q-1)//start % p if D >= d else 0)
                count += 1
    return count


def logarithm_rank_example():
    p = 17
    ring = CyclotomicRing(p, p**4)
    columns, norms = [], []
    zero = (0,) * p
    for d in (2, 3, 5):
        norm = (d**p - 1) // (d - 1)
        assert norm % p and all(gcd(norm, old) == 1 for old in norms)
        norms.append(norm)
        a = ring.add(tuple(d*x for x in ring.one), ring.monomial(1), -1)
        term = ring.one
        log = zero
        delta = ring.add(ring.power(a, p*(p-1)), ring.one, -1)
        assert all(x % p == 0 for x in delta)
        for j in range(1, 4):
            term = ring.mul(term, delta)
            log = ring.add(log, term, (-1)**(j+1)*pow(j, -1, ring.modulus))
        anti = ring.add(log, ring.sigma(log, p-1), -1)
        columns.append([x // p % p for x in anti[:-1]])
    for rows in combinations(range(p-1), 3):
        a, b, c = [[col[i] for col in columns] for i in rows]
        det = (a[0]*(b[1]*c[2]-b[2]*c[1]) - a[1]*(b[0]*c[2]-b[2]*c[0])
               + a[2]*(b[0]*c[1]-b[1]*c[0])) % p
        if det:
            print(f"p=17 odd logarithms: rows={rows}, unit minor={det}")
            return
    raise AssertionError("The selected normalized matrix has no unit minor")


def finite_ray_bound():
    p = 5
    ring = CyclotomicRing(p, p**8)
    choices, columns = [], []
    for size in range(2, 25):
        for d in (-size, size):
            norm = (d**p-1)//(d-1)
            if norm == p or not isprime(norm):
                continue
            a = ring.add(tuple(d*x for x in ring.one), ring.monomial(1), -1)
            delta = ring.add(ring.power(a, 20), ring.one, -1)
            assert all(x % p == 0 for x in delta)
            term, log = ring.one, (0,) * p
            for j in range(1, 10):
                term = ring.mul(term, delta)
                part = p if j % p == 0 else 1
                term_divided = tuple(x // part for x in term)
                log = ring.add(log, term_divided, (-1)**(j+1)*pow(j//part, -1, p**7))
            assert all(x % p == 0 for x in log)
            columns.append([x//p * pow(4, -1, p**5) % p**5 for x in log[:-1]])
            choices.append((d, norm))
            for others in combinations(range(len(columns)-1), 3):
                indices = (*others, len(columns)-1)
                det = int(fmpz_mat([columns[i] for i in indices]).det())
                if det % 125 and det % 25 == 0:
                    print("Q(zeta5) full local unit lattice:", [choices[i] for i in indices],
                          "determinant modulo 125:", det % 125)
                    return
    raise AssertionError("No full generating lattice found")


if __name__ == "__main__":
    print("p-adic projected-log models:", wild_checks())
    print("Gaussian-polynomial local branches:", gaussian_checks())
    class_field_example()
    print("common cyclotomic layer checks:", layer_checks())
    logarithm_rank_example()
    finite_ray_bound()

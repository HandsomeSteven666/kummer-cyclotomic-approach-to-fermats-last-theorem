"""Check the marked endpoint, a third-layer Frobenius, and four local ideal columns."""

from itertools import product
from math import comb, prod

from sympy import Matrix, isprime, n_order

from verify_fermat_linear_root_sum import power_root
from verify_fermat_ordinary_coordinate_characters import CyclotomicRing
from verify_marked_norm_fibers import circular_units, residue_symbol, root_mod_prime


def teich(a, p, modulus):
    return pow(a, modulus//p, modulus)


def endpoint(root, order, p, modulus, q):
    units = circular_units(p, root, q)
    result = 1
    for j in range(2, p):
        a = j - 1
        phase = ((1 - a) * pow(2, -1, order)) % order
        real = units[a] * pow(root, phase, q) % q
        omega = teich(j, p, modulus)
        result = result * pow(real, (pow(omega, -1, modulus) - omega) % modulus, q) % q
    return result


def endpoint_checks():
    checks = 0
    for p, depth in product((5, 7, 11, 13), (1, 2, 3)):
        n = p**depth
        q = next(k*n + 1 for k in range(2, 1000, 2) if isprime(k*n + 1))
        for mark in range(1, p):
            xi = pow(root_mod_prime(p, q), mark, q)
            units = circular_units(p, xi, q)
            W = endpoint(xi, p, p, n, q)
            sign = -((p-1) * pow(2, -1, p)) % p
            for z in (1, 2, 3):
                y = -xi*z
                comparison = 1
                for j in range(2, p):
                    omega = teich(j, p, n)
                    comparison *= pow(y + pow(xi, j, q)*z, (pow(omega, -1, n)-omega) % n, q)
                assert residue_symbol(W, n, q) == residue_symbol(comparison * pow(xi, sign, q), n, q)
                checks += 1
            fourier = prod(pow(units[a], (l+1)*pow(a, l, p), q)
                           for a in range(1, p) for l in range(2, p-2, 2)) % q
            assert residue_symbol(W, p, q) == residue_symbol(fourier, p, q)
            # Impose M^p = c*(1-xi) at a side mark and cancel the common
            # vanishing factor of T_{-1}^p and N^p before reduction.
            M = 2
            c = pow(M, p, q)*pow(1-xi, -1, q) % q
            epsilon = pow(1-xi, p-1, q)*pow(p, -1, q) % q
            quotient = pow(M, (p-1)*p, q)
            for j in range(2, p):
                omega = teich(j, p, n)
                quotient = quotient*pow(c*(pow(xi, j, q)-xi), omega-1, q) % q
                epsilon = epsilon*pow(units[j-1], omega, q) % q
            assert residue_symbol(quotient, n, q) == residue_symbol(-epsilon, n, q)
    return checks


def check_37():
    p = 37
    q, xi = 5477, 4191
    units = circular_units(p, xi, q)
    symbol = residue_symbol(prod(pow(v, pow(a, 34, p), q) for a, v in units.items()), p, q)
    assert symbol == pow(xi, 34, q) == 4680
    line = {(a, b, c) for a, b, c in product(range(p), repeat=3)
            if (comb(33, 3)*a + 33*b) % p == 0 and (31*a + 33*b + 35*c) % p == 0}
    assert line == {(k, 32*k % p, 7*k % p) for k in range(p)}
    conjugates = {tuple(v*pow(j, weight, p) % p for v, weight in zip(row, (30, 32, 34)))
                  for row in line for j in range(1, p)}
    assert len(conjugates) == 649
    return len(conjugates)


def third_layer_example():
    p, a, b = 5, -24, 25
    q = (a**5+b**5)//(a+b)
    assert isprime(q) and (q-1) % 125 == 0
    target = -a*pow(b, -1, q) % q
    generator = root_mod_prime(125, q)
    eta = next(pow(generator, i, q) for i in range(1, 125)
               if pow(generator, i*25, q) == target)
    symbols = []
    for depth in (1, 2, 3):
        n = p**depth
        root = pow(eta, 125//n, q)

        def projected(unit_root):
            values = [endpoint(pow(unit_root, teich(j, p, n), q), n, p, n, q) for j in range(1, p)]
            return values[0] * pow(prod(values) % q, -pow(p-1, -1, n), q) % q

        weighted = prod(pow(projected(pow(root, pow(1+p, j, n), q)),
                            pow(1+p, -j, n), q) for j in range(n//p)) % q
        symbols.append(residue_symbol(weighted, n, q))
    assert [n_order(value, q) for value in symbols] == [1, 1, 5]
    return q, eta, symbols


def local_log(ring, unit, digits):
    p = ring.p
    delta = ring.add(unit, ring.one, -1)
    assert all(x % p == 0 for x in delta)
    term = ring.one
    answer = (0,)*p
    for j in range(1, 2*digits + 1):
        term = ring.mul(term, delta)
        if not any(term):
            break
        denominator = j
        while denominator % p == 0:
            denominator //= p
        part = j//denominator
        assert all(x % part == 0 for x in term)
        answer = ring.add(answer, tuple(x//part for x in term),
                          (-1)**(j+1)*pow(denominator, -1, ring.modulus))
    return answer


def check_columns(p, h, multiplier):
    digits = (p+2)*h + 5
    mod = p**digits
    ring = CyclotomicRing(p, mod*p**4)
    c = multiplier*p**h
    b = -power_root(1+c**p, p, digits+4)
    s = 1+b
    pole = (0,)*p
    for j in range(1, p):
        pole = ring.add(pole, ring.monomial(j+1), -j)
    # pole equals p*zeta/(1-zeta).
    assert ring.mul(pole, ring.add(ring.one, ring.monomial(1), -1)) == ring.add((0,)*p, ring.monomial(1), p)
    beta = ring.add(ring.one, pole, s//p)
    complement = ring.add(ring.add(beta, ring.one, c), pole, 2*c//p)
    units = [ring.add(ring.one, ring.monomial(1), c*pow(b, -1, ring.modulus)),
             ring.add(ring.one, ring.monomial(-1), c), beta, complement]
    logarithms = [local_log(ring, unit, digits) for unit in units]
    theta = (s//p**(h+1))*pow((2*c+s)//p**h, -1, mod) % mod
    depths = (h-1, h-1, 2*h-1, (p+2)*h-3)
    rows = []
    for t in (-1, -3, -5, -7):
        coefficients = [pow(teich(j, p, mod), t, mod) for j in range(1, p)]
        side_a, side_b, central, extra = [sum(x*y for x, y in zip(v[1:], coefficients)) % mod
                                         for v in logarithms]
        columns = (side_a//p, extra, (side_b-side_a)//p, central//p-theta*extra)
        assert all(x % p == 0 for x in (side_a, side_b, central))
        assert all(x % p**depth == 0 for x, depth in zip(columns, depths))
        rows.append([x//p**depth % p for x, depth in zip(columns, depths)])
    assert rows[0][1] and all(row[1] == 0 for row in rows[1:])
    assert rows[1][3] and rows[2][3] == rows[3][3] == 0
    determinant = int(Matrix(rows).det()) % p
    assert determinant
    return determinant


if __name__ == "__main__":
    print("Marked endpoint residue comparisons:", endpoint_checks())
    print("Favorable rational Frobenius vectors at p=37:", check_37())
    print("Third-layer example (q, root, symbols):", third_layer_example())
    for p in (11, 13, 17):
        print("Four-column determinants modulo", p,
              [check_columns(p, h, multiplier) for h in (2, 3, 4) for multiplier in (1, -2)])

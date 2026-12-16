"""Check marked collisions, signed orbit ranks and explicit locally split examples."""
from itertools import combinations, product
from math import gcd

from flint import fmpz_poly, fmpz_mod_poly_ctx
from sympy import isprime, primerange

from verify_fermat_coordinate_sum_and_exterior_factors import forms, hensel
from verify_original_exterior_ray_lattices import smith_mod


def marked_collisions():
    points = overlaps = equal = 0
    for p in (11, 13, 17, 19, 37):
        for q in primerange(p + 1, 2000):
            if (q - 1) % p:
                continue
            powers = [pow(x, p, q) for x in range(q)]
            by_value = {}
            for x in range(1, q):
                by_value.setdefault(powers[x], []).append(x)
            for a in range(1, q):
                for c in by_value.get((-1 - powers[a]) % q, ()):
                    s = (a + 1 + c) % q
                    if not s:
                        continue
                    points += 1
                    rows = []
                    for i, j, l in ((a, 1, c), (1, c, a), (c, a, 1)):
                        z = (1 - s * pow(i, -1, q)) % q
                        if powers[z] == 1:
                            rows.append((i, z, (j*j + j*l + l*l) % q == 0))
                    for (i,z,cubic), (j,w,other_cubic) in combinations(rows, 2):
                        overlaps += 1
                        assert z*w % q != 1
                        assert (z == w) == (i == j)
                        assert not (cubic and other_cubic)
                        if z == w:
                            equal += 1
                            assert not (cubic or other_cubic)
    assert overlaps and equal
    return points, overlaps, equal


def signed_shifts():
    count = 0
    for m in range(3, 19):
        modulus = fmpz_poly([1] + [0]*(m-1) + [1])
        for width in (1, 2, 3):
            for support in combinations(range(1, m), width-1):
                for tail in product((-2, -1, 1, 2), repeat=width-1):
                    coeffs = [1] + [0]*(m-1)
                    for index, value in zip(support, tail):
                        coeffs[index] = value
                    rank = m - modulus.gcd(fmpz_poly(coeffs)).degree()
                    assert rank * width >= m
                    count += 1
        if m % 3 == 0:
            coeffs = [1] + [0]*(m-1)
            coeffs[m//3], coeffs[2*m//3] = -1, 1
            assert modulus.gcd(fmpz_poly(coeffs)).degree() == 2*m//3
    assert [next(p for p in primerange(17, 200) if (p-1)//2 > n*(n-1))
            for n in range(6, 10)] == [67, 89, 127, 149]
    return count


def first_layer_selection():
    def span(vectors):
        space = {0}
        for v in vectors:
            space |= {x ^ v for x in space}
        return space
    rows = [(), (1,), (2,), (3,), (4,), (1, 2), (3, 4),
            (1, 2, 3), (2, 4, 6), (1, 4, 5), (1, 2, 4, 7)]
    for family in product(rows, repeat=3):
        conditions = all(len(span(v for row in subset for v in row)) >= 2**len(subset)
                         for n in (1, 2, 3) for subset in combinations(family, n))
        selected = next((v for v in product(*family) if len(span(v)) == 8), None)
        assert conditions == (selected is not None)
        if selected and all(not sum_xor(row) for row in family):
            remaining = [tuple(x for x in row if x != chosen)
                         for row, chosen in zip(family, selected)]
            assert any(len(span(v)) == 8 for v in product(*remaining))
    return len(rows)**3


def sum_xor(values):
    total = 0
    for value in values:
        total ^= value
    return total


def actual_ray_example():
    # Six principal ideals with coprime norms. The final three reuse norms
    # in another row with a different marking over every underlying prime.
    p = 149
    bases = [2, 3, 4, 5, 6, 7]
    norms = [(x**p + 1)//(x+1) for x in bases]
    assert all(gcd(a, b) == 1 for a, b in combinations(norms, 2))
    assert all(a % p for a in norms)
    lattice = fmpz_mod_poly_ctx(p**3)
    cyclotomic = lattice([1]*p)
    zeta = lattice([0, 1])
    exponents = list(range(1, p-1, 2))
    columns = []
    for x, power in [(x, 1) for x in bases] + [(x, 2) for x in [6, 7, 5]]:
        f = lattice([x]) + zeta**power
        log_approx = f.pow_mod((p-1)*p, cyclotomic) - lattice([1])
        assert all(int(c) % p == 0 for c in log_approx)
        coeffs = [int(log_approx[i])//p for i in range(1, p-1)]
        columns.append([sum(c*pow(i, k, p) for i, c in enumerate(coeffs, 1)) % p
                        for k in exponents])
    return smith_mod([list(row) for row in zip(*columns)], p, 1)


def locally_split(p, q, w, c, z, witness, residue):
    assert isprime(q) and isprime(witness) and (q-1) % (p*p) == 0
    assert pow(z, p, q) == 1 and z != 1
    exponent = (q-1)//p
    v = forms(p)[1]
    assert int(v.eval(w)) % q == 0 and int(v.diff().eval(w)) % q
    assert (pow(w, p, q) + 1 + pow(c, p, q)) % q == 0
    assert (1 + w + z*c) % q == 0 and (w+1+c) % q
    assert all(pow(x, exponent, q) == 1 for x in
               (1+w, 1+c, w+c, (1+z)*(1+pow(z,-1,q))))
    assert residue != 1 and pow(residue, p, witness) == 1
    eta = (1+residue)*(1+pow(residue,-1,witness))
    assert pow(eta, (witness-1)//p, witness) != 1
    for t in (1, 2, 4):
        lifted = hensel(w, q, t+1, lambda x: int(v.eval(x)), lambda x: int(v.diff().eval(x)))
        a = lifted + q**t
        c_lift = hensel(c, q, t+1, lambda x: a**p+1+x**p, lambda x: p*x**(p-1))
        assert (a**p+1+c_lift**p) % q**(t+1) == 0
        value = int(v.eval(a))
        assert value % q**t == 0 and value % q**(t+1)


if __name__ == '__main__':
    print('local points, shared rational primes by row pairs, equal markings:', marked_collisions())
    print('signed convolution rank checks:', signed_shifts())
    print('first-layer selection and row cancellation checks:', first_layer_selection())
    ranks = actual_ray_example()
    assert ranks == [0]*9
    print('p=149 actual cyclotomic example, nine elementary exponents modulo p:', ranks)
    locally_split(17, 1655393, 1157455, 639593, 1624118, 103, 64)
    locally_split(37, 267513553, 186759452, 131104723, 225398035, 149, 16)
    print('p=17 and 37: noncubic split primes and exact depths 1, 2, 4 checked')

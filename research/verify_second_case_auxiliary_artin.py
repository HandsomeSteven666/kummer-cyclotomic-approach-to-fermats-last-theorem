"""Finite-field certificates for the auxiliary Fermat point and its three sets of characters."""

from math import comb, prod

from flint import nmod_mat, nmod_poly
from sympy import bernoulli, isprime, primitive_root


def gamma_polynomial(p, q):
    coefficients = [0] * p
    for j in range(0, p, 2):
        coefficients[p-1-j] = 2 * comb(p, j)
    coefficients[-1] -= 1
    return nmod_poly(coefficients, q)


def residue_rows(p, q, gamma):
    polynomial = gamma_polynomial(p, q)
    assert isprime(q) and (q-1) % p == 0
    assert polynomial(gamma) == 0 and polynomial.derivative()(gamma) != 0
    exponent = (q-1) // p
    assert pow(2*p*gamma, exponent, q) == 1
    zeta = pow(int(primitive_root(q)), exponent, q)
    index = {pow(zeta, i, q): i for i in range(p)}
    assert len(index) == p
    assert (pow(1+gamma, p, q)-pow(1-gamma, p, q)-pow(gamma, p, q)) % q == 0
    families = [[], [], []]
    for i in range(1, p):
        z = pow(zeta, i, q)
        values = (1+gamma*(1-z), 1-gamma*(1-z), 1+gamma*(1+z)*pow(1-z, -1, q))
        for family, value in zip(families, values):
            assert value % q
            family.append(value % q)
    products = [prod(family) % q for family in families]
    assert products == [pow(1-gamma, p, q), pow(1+gamma, p, q),
                        pow(gamma, p-1, q)*pow(2*p, -1, q) % q]
    logs = [[index[pow(val, exponent, q)] for val in family] for family in families]
    assert all(sum(family) % p == 0 for family in logs)
    return logs


def ranks(p, pairs):
    # Every choice zeta -> zeta^j and gamma -> -gamma gives a place of L.
    # Multiplicative Fourier projection splits the row span into (p-1) blocks.
    blocks = [[] for _ in range(p-1)]
    for q, gamma in pairs:
        for root in (gamma, -gamma % q):
            logs = residue_rows(p, q, root)
            for degree, block in enumerate(blocks):
                weights = [pow(i, degree, p) for i in range(1, p)]
                block.append([sum(t*v for t, v in zip(weights, family)) % p
                              for family in logs])
    return [nmod_mat(block, p).rank() for block in blocks]


CERTIFICATES = {
    37: ([(29009,8156), (48619,23457), (73483,14952)], 149, [32]),
    59: ([(4957,1080), (82483,36449)], 709, [44]),
    67: ([(75577,14686), (196043,56511)], 269, [58]),
    101: ([(6263,1318), (78781,32887)], 809, [68]),
    103: ([(619,137), (282221,92716), (291491,72788)], 619, [24]),
    131: ([(9433,4321), (58427,13731), (580331,38350)], 1049, [22]),
    149: ([(2683,1038), (218137,48633), (1368119,570427)], 1193, [130]),
    157: ([(701791,12151), (963667,346645)], 7537, [62,110]),
}


def verify_real_units(p, q):
    assert isprime(q) and (q-1) % p == 0
    g = (p-1) // 2
    exponent = (q-1) // p
    z = pow(int(primitive_root(q)), exponent, q)
    indices = {pow(z, i, q): i for i in range(p)}
    matrix = []
    for j in range(1, g+1):
        w = pow(z, j, q)
        row = []
        for a in range(2, g+1):
            real_factor = pow(w, (1-a)*pow(2, -1, p) % p, q)
            unit = real_factor*(1-pow(w, a, q))*pow(1-w, -1, q) % q
            row.append(indices[pow(unit, exponent, q)])
        matrix.append(row)
    assert nmod_mat(matrix, p).rank() == g-1


def verify_full_matrix():
    p = 37
    rows = []
    for q, root in CERTIFICATES[p][0]:
        for gamma in (root, -root % q):
            logs = residue_rows(p, q, gamma)
            for j in range(1, p):
                rows.append([family[(i*j % p)-1] for family in logs for i in range(1, p)])
    assert nmod_mat(rows, p).rank() == 102


def verify_excluded_prime():
    p, q = 37, 29009
    f = gamma_polynomial(p, q)
    x = nmod_poly([0,1], q)
    exponent = (q-1) // p
    coset = f.gcd(x.pow_mod(exponent, f)-pow(2*p, -exponent, q))
    assert coset == x*x-8156**2
    logs = residue_rows(p, q, 8156)
    assert [sum(pow(i, -1, p)*v for i, v in enumerate(row, 1)) % p
            for row in logs] == [14, 34, 30]

    # Independently lift the canonical point, then move it in the local Fermat curve.
    def hensel(value, derivative, initial, precision):
        root = initial % q
        assert value(root) % q == 0 and derivative(root) % q
        for depth in range(1, precision):
            modulus = q**(depth+1)
            root = (root-value(root)*pow(derivative(root), -1, modulus)) % modulus
        return root

    # Use the actual integer coefficients at higher precision, not their mod-q residues.
    poly = [2*comb(p,p-1-i) if i % 2 == 0 else 0 for i in range(p)]
    poly[-1] -= 1
    evaluate = lambda y: sum(c*y**i for i, c in enumerate(poly))
    derivative = lambda y: sum(i*c*y**(i-1) for i, c in enumerate(poly) if i)
    precision = 5
    modulus = q**precision
    gamma = hensel(evaluate, derivative, 8156, precision)
    z = pow(int(primitive_root(q)), exponent, q)
    t0 = next(y for y in range(1, q) if pow(y, p, q) == 2*p*gamma % q)
    for w in (1,2,3):
        c = -gamma+q**w
        a = 1-c
        b = hensel(lambda y: y**p+a**p+c**p, lambda y: p*y**(p-1),
                   gamma-1, precision)
        n = hensel(lambda y: y**p-p*(a+b), lambda y: p*y**(p-1), t0, precision)
        assert (a**p+b**p+c**p) % modulus == 0 and (n**p-p*(a+b)) % modulus == 0
        for phase in (1,z):
            v = hensel(lambda y: y**p-b-c, lambda y: p*y**(p-1),
                       -pow(phase, -1, q), precision)
            lifted_phase = hensel(lambda y: y**p-1, lambda y: p*y**(p-1), phase, precision)
            for value in (a+b+2*c, 1+lifted_phase*v):
                assert value % (q**w) == 0 and value % (q**(w+1)) != 0


def verify_small_split_primes():
    # Check the coefficient obstruction independently, including x=+/-1.
    checks = 0
    for p in (5,7,11,13,17,19,23,29,31,37):
        for t in range(2, p+(p-1)//2, 2):
            q = p*t+1
            if not isprime(q):
                continue
            z = pow(int(primitive_root(q)), t, q)
            for x in range(1, q):
                def has_asymmetry(s):
                    return any(pow(1+s*x*(1-pow(z,i,q)), t, q)
                               != pow(1+s*x*(1-pow(z,-i,q)), t, q)
                               for i in range(1, (p+1)//2))
                assert has_asymmetry(1) or has_asymmetry(-1)
                checks += 1
    return checks


if __name__ == "__main__":
    for p, (pairs, q, indices) in CERTIFICATES.items():
        assert isprime(p)
        dimensions = ranks(p, pairs)
        assert dimensions == [0,1,2]+[3]*(p-4)
        verify_real_units(p, q)
        assert [m for m in range(2, p-2, 2) if int(bernoulli(m).p) % p == 0] == indices
        print(f"p={p}: joint rank {sum(dimensions)}, real unit rank {(p-3)//2}, weights {indices}")
    verify_full_matrix()
    verify_excluded_prime()
    print("Verified the full matrix at p=37 and both local branches through precision ell^5.")
    print(f"Checked the small split-prime obstruction on {verify_small_split_primes()} residues.")

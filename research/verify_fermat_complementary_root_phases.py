"""Exact checks of the complementary-root identity, its deck action and contact."""

from itertools import product
from math import prod

from flint import nmod_mat, nmod_poly
from sympy import primitive_root


def check_curve(p, ell):
    xi = pow(int(primitive_root(ell)), (ell - 1) // p, ell)
    m = (p - 1) // 2
    roots = [pow(xi, i, ell) for i in range(p)]

    def div(a, b):
        return a * pow(b % ell, -1, ell) % ell

    def D(x):
        return prod(pow((1 - roots[i] * x) % ell, i, ell)
                    for i in range(1, p)) % ell

    def h(x, y):
        term = total = 1
        for k in range(p - 1):
            term = div(term * (1 - roots[k] * x), y)
            total += term
        return div(pow(x, p, ell), (1 - y) * total)

    def K(t, z):
        I = div((-1)**m * (1 - pow(z, p, ell)), pow(z, m, ell) * (1 - z))
        return div((-1)**m * p * h(-t, z) * h(div(t, z), div(1, z)), I)

    G = div(D(1), pow((-1)**m * p, m, ell))
    gauss = sum(roots[i*(i+1)//2 % p] for i in range(p)) % ell
    assert gauss
    assert G * G % ell == (-1)**m * p % ell
    assert pow(G, p, ell) == D(1)
    fibers = {}
    for z in range(1, ell):
        fibers.setdefault(pow(z, p, ell), []).append(z)
    count = 0
    for t in range(1, ell):
        for z in fibers.get((1 + pow(t, p, ell)) % ell, []):
            assert pow(h(-t, z), p, ell) == div(D(-t) * D(z), D(1))
            product = K(t, z)
            assert pow(product, p, ell) == D(-t) * D(div(t, z)) % ell
            polynomial = 0
            tail = 1
            for i in range(p-1, -1, -1):
                polynomial += pow(z, i, ell)*tail
                tail = tail*(t+roots[-i % p]) % ell
            assert (gauss * pow(z, m, ell) * product - polynomial) % ell == 0
            shift = div(pow(xi, m, ell), z * (1 - div(t, xi*z)))
            assert K(t, xi * z % ell) == product * shift % ell
            count += 1
    assert count > 0
    phase = 1
    for d in range(p):
        assert phase == roots[-d*d*pow(2, -1, p) % p]
        phase = phase * roots[(m-d) % p] % ell
    return count


def check_contact():
    # Here ell exceeds the truncation order, so 1/p modulo ell is a
    # legitimate ordinary integer exponent for all required coefficients.
    p, ell, L = 5, 631, 12
    m = (p-1)//2
    xi = pow(int(primitive_root(ell)), (ell-1)//p, ell)
    labels = [(a, b, c) for a in range(p) for b in range(p)
              for c in range(L-m*a-b+1)]
    r = len(labels)-1
    assert r+2 < ell
    one = nmod_poly([1], ell)
    T = nmod_poly([0, 1], ell)
    modulus = T**(r+2)
    D = one
    for i in range(1, p):
        D = D * (one + pow(xi, i, ell)*T)**i % modulus
    inv_p = pow(p, -1, ell)
    A = D.pow_mod(inv_p, modulus)
    B = (one + T**p).pow_mod(inv_p, modulus)
    assert A.pow_mod(p, modulus) == D
    assert B.pow_mod(p, modulus) == one + T**p
    ranks = []
    for j, d in [(0, 0), (1, 0), (0, 1), (2, 3)]:
        columns = []
        for a, b, c in labels:
            phase = pow(xi, (a*j+b*d) % p, ell)
            columns.append(((A**a * B**b % modulus) * T**c * phase) % modulus)
        matrix = nmod_mat([[int(column[h]) for column in columns]
                           for h in range(r)], ell)
        kernel, dim = matrix.nullspace()
        assert dim > 0
        coeff = [int(kernel[i, 0]) for i in range(r+1)]
        assert any(coeff)
        value = sum((a*f for a, f in zip(coeff, columns)), nmod_poly([], ell))
        assert value % T**r == 0
        ranks.append(r+1-dim)
    return r, ranks


def check_cusps(p, ell):
    # Clear the two h denominators at the cusps. Their product with I
    # starts in degree 2p, leaving twelve further degrees to compare.
    order = 2*p + 13
    xi = pow(int(primitive_root(ell)), (ell-1)//p, ell)
    m = (p-1)//2
    one, T = nmod_poly([1], ell), nmod_poly([0, 1], ell)
    modulus = T**order
    assert order < ell
    exponent = pow(p, -1, ell)
    B = (one + T**p).pow_mod(exponent, modulus)

    def A(t):
        D = one
        for i in range(1, p):
            D = D*(one + pow(xi, i, ell)*t).pow_mod(i, modulus) % modulus
        return D.pow_mod(exponent, modulus)

    def fourier_sum(x, inv_y):
        total = term = one
        for k in range(p-1):
            term = term*inv_y*(one - pow(xi, k, ell)*x) % modulus
            total += term
        return total

    first_root = A(T)
    for d in range(p):
        z = B*pow(xi, d, ell)
        iz = z.inverse_series_trunc(order)
        x = T*iz % modulus
        S1 = fourier_sum(-T, iz)
        S2 = fourier_sum(x, z)
        geometric = one
        for _ in range(p-1):
            geometric = (z*geometric + one) % modulus
        I = (-1)**m * iz.pow_mod(m, modulus) * geometric % modulus
        numerator = (-1)**m * p * (-T)**p * x.pow_mod(p, modulus) % modulus
        phase = pow(xi, -d*d*pow(2, -1, p) % p, ell)
        rhs = phase * first_root * A(-x) % modulus
        for factor in (one-z, S1, one-iz, S2, I):
            rhs = rhs*factor % modulus
        assert numerator == rhs and numerator[2*p] != 0


def check_orbits(p):
    e = p-1
    m = e//2
    unseen = {(j, d) for j in range(p) for d in range(p)}
    sizes = []
    while unseen:
        j, d = next(iter(unseen))
        orbit = {(j*a*a % p, d*a % p) for a in range(1, p)}
        unseen.difference_update(orbit)
        sizes.append(len(orbit))
        if d:
            kappa = j*pow(d*d, -1, p) % p
            assert all(k*pow(c*c, -1, p) % p == kappa for k, c in orbit)
    assert sorted(sizes) == [1, m, m] + [e]*p
    L = p**5
    r = p*p*(L+1-(p*p-1)//4)-1
    assert r < p**7 and (L+1)*p**5 <= r*(p**3+1)


def check_joint_orbits(p, indices):
    # The Kummer degree follows from this valuation matrix over F_p.
    s = len(indices)
    values = [[1] + [pow(i, k-1, p) for k in indices] for i in range(p)]
    assert nmod_mat(values, p).rank() == s+1
    nonzero_d = {}
    for d in range(1, p):
        for labels in product(range(p), repeat=s):
            vector = tuple(j*pow(d, -k, p) % p for j, k in zip(labels, indices))
            nonzero_d[vector] = nonzero_d.get(vector, 0) + 1
    assert len(nonzero_d) == p**s and set(nonzero_d.values()) == {p-1}


def check_joint_bounds(p):
    # Compute the floor defining s(p) with integers, including the threshold.
    target = 5**(p-1)
    s = 0
    while p**(5*(s+1)+20)*2**(p-1) <= target:
        s += 1
    assert s >= 4 and 4*(s+1) < p-1
    assert p**(5*s+19)*2**(p-1) < target
    n, L = p**(s+1), p**(s+5)
    r = n*(L+1-(s*((p-1)//2)+1)*((p-1)//2))-1
    assert n*(L+1)*p**(s+2) <= r*(p**(s+2)+1)
    return s


if __name__ == "__main__":
    for pair in [(5, 151), (7, 631), (11, 331), (37, 1777)]:
        print(pair, "affine torus points", check_curve(*pair))
        check_cusps(*pair)
    print("contact order and ranks", check_contact())
    for exponent in [5, 7, 37, 257]:
        check_orbits(exponent)
    for exponent, indices in [(7, (2, 4)), (11, (2, 4, 6)), (37, (2, 6))]:
        check_joint_orbits(exponent, indices)
    for exponent in [257, 691, 1093, 3511]:
        print("multiweight dimension", exponent, check_joint_bounds(exponent))
    print("orbit counts and interpolation bounds verified")

"""Check the six weighted rows over finite local rings and over projective directions."""
from math import comb
from sympy import Matrix, isprime, primitive_root


def forms(u, v):
    return v, -u, u - v, v - 2 * u, u - 2 * v, u + v


def check_local_rows(p, w):
    step = 3 * p**2
    ell = next(step * j + 1 for j in range(1, 1000) if isprime(step * j + 1))
    uniformizer_power = ell**w
    modulus = ell * uniformizer_power
    generator = int(primitive_root(ell))
    root = pow(generator, (ell - 1) // p, ell)
    cube_root = pow(generator, (ell - 1) // 3, ell)
    z = pow(root, uniformizer_power, modulus)
    rho = pow(cube_root, uniformizer_power, modulus)
    powers = [pow(z, j, modulus) for j in range(p)]
    logs = {power % ell: j for j, power in enumerate(powers)}

    def local_class(value):
        value %= modulus
        assert value, "insufficient precision for a singular factor"
        valuation = 0
        while value % ell == 0:
            value //= ell
            valuation += 1
        return (valuation % p, logs[pow(value, (ell - 1) // p, ell)])

    def weighted(factors, degree):
        return tuple(sum(pow(j, degree, p) * pair[i] for j, pair in enumerate(factors)) % p
                     for i in range(2))

    def shifted(base_rows, degree, r, constant):
        return tuple((r**degree * constant[i] + sum(
            comb(degree, h) * r**(degree-h) * base_rows[h][i]
            for h in range(1, degree + 1))) % p for i in range(2))

    tau = rho * rho % modulus
    # The j=0 singular factor is removed before taking residues.
    def base(f):
        values = [(0, 0)] + [local_class(f(x)) for x in powers[1:]]
        return {m: weighted(values, m) for m in range(1, 10)}

    plus = base(lambda x: tau + x)
    edge = base(lambda x: tau*tau + tau*x + x*x)
    vertex = base(lambda x: 1 - x)
    twisted = base(lambda x: 1 - tau*x)
    for m in range(1, 10):
        assert plus[m][1] == (pow(2, -m, p) - (-1)**m) * twisted[m][1] % p
        assert edge[m][1] == (vertex[m][1] + twisted[m][1]) % p
        if m % 2:
            assert vertex[m] == (0, 0)
        else:
            assert (2*twisted[m][1] - (pow(3, -m, p)-1)*vertex[m][1]) % p == 0

    for u, v in [(0, 0), (0, 1), (1, 2), (4, 9)]:
        a0 = rho * powers[u] % modulus
        b0 = tau * powers[v] % modulus
        a = (a0 + uniformizer_power) % modulus
        delta_b = -pow(a0 * pow(b0, -1, ell), p-1, ell)
        b = (b0 + uniformizer_power * delta_b) % modulus
        assert (pow(a, p, modulus) + pow(b, p, modulus) + 1) % modulus == 0
        radicand = local_class(1 - pow(a*b, p, modulus))
        assert radicand[0] == w % p
        ai, bi = pow(a, -1, modulus), pow(b, -1, modulus)
        ratios = [b, ai, a*bi, b*ai**2, a*bi**2, a*b]
        for index, (s, r) in enumerate(zip(ratios, forms(u, v))):
            s %= modulus
            if index < 3:
                values = [local_class(s*s + s*x + x*x) for x in powers]
                auxiliary = [local_class(s+x) for x in powers]
                for m in range(1, 10):
                    assert weighted(auxiliary, m) == shifted(plus, m, r, (0, 0))
                rows = edge
            else:
                values = [local_class(s-x) for x in powers]
                rows = vertex
            for m in range(1, 10):
                assert weighted(values, m) == shifted(rows, m, r, radicand)


def check_projective_relations():
    special = [(0, 1), (1, 0), (1, 1), (1, 2), (2, 1), (1, -1)]
    for m, factors in [(7, 2**12 * 3**8 * 5**2 * 7**4),
                       (9, 2**8 * 3**14 * 5**4 * 7**2 * 17**2)]:
        matrix = Matrix([[value**m for value in forms(*point)] for point in special])
        assert abs(matrix.det()) == factors
    p = 37
    coefficients = [20, 15, 29, 22, 0, 1]
    for x in range(p):
        left = sum(c * value**7 for c, value in zip(coefficients, forms(1, x)))
        right = 14*(x+1)*(x-13)*(x-10)*(x-9)*(x-1)*(x-6)**2
        assert (left-right) % p == 0
    assert sum(c*v**7 for c, v in zip(coefficients, forms(0, 1))) % p == 14
    for m in (1, 3, 5):
        matrix = Matrix([[value**m for value in forms(*point)[:m+1]]
                         for point in special[:m+1]])
        assert matrix.det() % p != 0


if __name__ == "__main__":
    for prime in (37, 41, 59):
        for multiplicity in (1, 2, prime):
            check_local_rows(prime, multiplicity)
    check_projective_relations()
    print("Verified six local rows for 36 lifted points, nine weights and both multiplicity cases.")
    print("Verified the projective rank checks, the six-point example and two integer determinants.")

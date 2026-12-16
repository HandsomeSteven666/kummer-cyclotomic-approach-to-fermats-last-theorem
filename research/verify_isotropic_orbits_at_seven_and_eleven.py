"""Integral rank, finite-residue and projective certificates at seven and eleven."""

from itertools import combinations
from math import gcd

from flint import fmpz_mod_poly_ctx
from sympy import Matrix, S, cancel, n_order

from verify_reciprocal_phase_rows_and_the_third_digit import F, local_difference, t
from verify_six_weight_one_directions import exceptional, forms


U = Matrix([[3, 0], [-3, 3], [0, -3], [1, 1], [-2, 1], [1, -2]])
B = Matrix([0, -2, 2, -1, -1, 1])


def minor_gcd(matrix):
    return gcd(*(int(matrix[rs, :].det())
                 for rs in combinations(range(matrix.rows), matrix.cols)))


def tame_matrix(q, powers):
    g = 3 if q == 7 else 2
    n = q-1
    logs = {pow(g, k, q): k for k in range(n)}
    exponents = [logs[c] for c in powers]
    side = [(exponents[i] - exponents[(i+1) % 3]) % n for i in range(3)]
    mid = [(3*k - sum(exponents)) % n for k in exponents]
    if q == 7:
        f = [Matrix([x]) for x in [0, 3, 1, 0, -1, -3]]
    else:
        f = list(map(Matrix, [[0,0], [2,1], [1,0], [1,-2], [0,1], [0,0],
                              [0,-1], [-1,2], [-1,0], [-2,-1]]))
    return Matrix.vstack(*[(3*f[3*k % n] - f[k]).T for k in side],
                         *[f[k].T for k in mid])


def certify():
    assert all((row.T * (local_difference(False) - F*B))[0].expand() == 0
               for row in U.T.nullspace())
    tables = {}
    for q in (7, 11):
        tables[q] = []
        for k in range(1, q-1):
            powers = (1, k, (-1-k) % q)
            a = U.row_join(tame_matrix(q, powers))
            result = minor_gcd(a), minor_gcd(a.row_join(B))
            tables[q].append(result)
            if q == 7:
                assert result == ((3, 21) if len(set(powers)) == 2 else (3, 3))
            else:
                assert result == ((30, 0) if len(set(powers)) == 2 else (3, 33))

    a = Matrix([0,-1,1,1,1,0])
    c = Matrix([0,-3,3,0,0,-1])
    assert U.row_join(a).row_join(c)*Matrix([0,-3,-2,1]) == 5*B
    ordinary = Matrix([S.One/f for f in forms(1, t)])
    seven = Matrix([[2,-1,-1,-3,3,0], [1,1,-2,-3,0,3]])
    assert seven*U.row_join(tame_matrix(7, (1,2,4))).row_join(B) == Matrix.zeros(2,4)
    r = (seven * ordinary).applyfunc(cancel)
    assert cancel(r[0] - 2*F**2/(t*(t-1)*(t+1)*(t+2))) == 0
    assert cancel(r[1] - 2*F**2/(t*(t+1)*(t+2)*(2*t+1))) == 0
    assert 2*seven*exceptional == Matrix([[-3,0,-3,1,1,2],[-3,-3,0,-1,2,1]])
    eleven = Matrix([[-2, 5, 3, 5, -7, 2]])
    assert eleven * U.row_join(tame_matrix(11, (1,2,8))).row_join(B) == Matrix.zeros(1,5)
    assert cancel((eleven*ordinary)[0] +
                  2*F*(2*t**3+4*t**2+10*t+5)/(t*(t-1)*(t+1)*(t+2)*(2*t+1))) == 0
    assert 2*eleven*exceptional == Matrix([[5,-2,7,3,5,-10]])
    return tables


def check_residue_identities():
    count = 0
    for q in (7, 11):
        ring = fmpz_mod_poly_ctx(q)
        z = ring.gen()
        for p in (61, 67, 73, 79):
            poly = ring([1]*p)
            iz = pow(z, p-1, poly)
            centered = {r: ((r-z)*(r*z-1).inverse_mod(poly)) % poly
                        for r in range(1, q)}
            for r in range(1, q):
                val = centered[r]
                assert (val*centered[pow(r, -1, q)]) % poly == 1
                assert (val*centered[-r % q]) % poly == centered[r*r % q].compose_mod(z*z, poly)
                quad = ((r*r+r*z+z*z)*(r*r+r*iz+iz*iz).inverse_mod(poly)
                        * iz*iz*val) % poly
                assert quad == centered[pow(r, 3, q)].compose_mod(z**3, poly)
                count += 1
    return count


def fixed_eleventh_prime_classes(p):
    """Read the obstruction pair at D=1 directly in the cyclotomic quotient."""
    ring = fmpz_mod_poly_ctx(11)
    z = ring.gen()
    poly = ring([1]*p)
    f = int(n_order(11, p))
    ratio = pow(5, pow(p, -1, 10), 11)
    log = {tuple(pow(z, j, poly)): j for j in range(p)}
    values = []
    for r, phase in [(ratio, 2), (ratio*ratio % 11, -1)]:
        v = ring.one()
        for j in range(1, p):
            zj = pow(z, j, poly)
            unit = ((r-zj)*(r*zj-1).inverse_mod(poly)) % poly
            v = (v*pow(unit, pow((p-1)*j, -1, p), poly)) % poly
        val = (pow(v, 5, poly)*pow(z, phase % p, poly)) % poly
        read = pow(val, (11**f-1)//p, poly)
        values.append(log[tuple(read)])
    return f, ratio, values


if __name__ == "__main__":
    print("Rank gcds by normalized Fermat residue:", certify())
    print("Residue inputs checking inversion, doubling and the cubic factor:",
          check_residue_identities())
    for p, expected in [(61, (4, 5, [30, 37])), (67, (66, 4, [62, 35])),
                        (73, (72, 3, [69, 70])), (79, (39, 9, [45, 31]))]:
        assert fixed_eleventh_prime_classes(p) == expected
        print("p, residue degree, fifth root, modulus-p obstruction pair:", p, *expected)

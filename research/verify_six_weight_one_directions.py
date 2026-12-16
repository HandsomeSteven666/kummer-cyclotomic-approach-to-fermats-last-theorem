"""Exact eliminations for the six rows, including the higher antisymmetric digit."""

from itertools import combinations

from sympy import Matrix, Poly, Rational, symbols, cancel, prod, ilcm, gcdex, factorint


t = symbols("t")


def forms(x, y):
    return [x, y, -x-y, 2*x+y, y-x, -x-2*y]


def special_column(x, y):
    return Matrix([Rational(1, a) if a else 0 for a in forms(x, y)])


representatives = [(1, 0), (0, 1), (1, -1), (1, -2), (1, 1), (2, -1)]
exceptional = Matrix.hstack(*(special_column(*point) for point in representatives))
wild = Matrix([0, 1, 1, -1, 1, 0])
denominator = prod(forms(1, t))
polynomials = [Poly(cancel(denominator/L), t) for L in forms(1, t)]
basis = Matrix([[P.nth(i) for i in range(6)] for P in polynomials])
moment = basis.inv()*wild
special = basis.inv()*exceptional
ordinary = Matrix([t**i for i in range(6)])


def integral_certificate(expressions):
    # Every update is an integral polynomial combination of the supplied rows
    # after clearing denominators, so its reduction works at every good prime.
    polys = []
    for expr in expressions:
        q = Poly(expr, t, domain="QQ")
        if not q.is_zero:
            den, cleared = q.clear_denoms(convert=True)
            assert set(factorint(den)) <= {2, 3, 5}
            polys.append(cleared)
    g = polys[0]
    for q in polys[1:]:
        a, b, result = gcdex(g.to_field(), q.to_field())
        n = ilcm(a.clear_denoms()[0], b.clear_denoms()[0], result.clear_denoms()[0])
        assert (a*g+b*q)*n == result*n
        assert all((z*n).clear_denoms()[0] == 1 for z in (a, b, result))
        g = (result*n).to_ring()
        if not g.degree():
            break
    assert max(factorint(abs(int(g.content()))), default=1) <= 29
    return g.as_expr()


def check_triples():
    assert basis.det() == 216 and exceptional.det() == Rational(225,64)
    assert list(45*exceptional.inv()*wild) == [-42, 0, -42, 38, 38, 16]
    assert list(3*moment) == [0, -1, 1, 0, -1, 4]
    hankel = Matrix([[moment[i+j] for j in range(4)] for i in range(3)])
    assert hankel.rank() == 3 and hankel.nullspace() == [Matrix([1,1,1,0])]
    assert (3*hankel[:, (0,1,3)]).det() == -3
    cases_one = []
    for i in range(6):
        residual = moment-t*special[:,i]
        M = Matrix([[residual[row+col] for col in range(4)] for row in range(3)])
        cases_one.append(integral_certificate([M[:,cols].det() for cols in combinations(range(4),3)]))
    assert cases_one == [10, 4, 20, 63, 252, 9*(13*t+12)]
    residual = 13*moment+12*special[:,5]
    assert list(residual) == [0, 1, -1, 4, -7, 19]
    recurrence = Matrix([[residual[i+j] for j in range(3)] for i in range(4)])
    assert recurrence.nullspace() == [Matrix([-3,1,1])]
    assert abs(recurrence[:2,:2].det()) == 1
    for i, j in combinations(range(6), 2):
        M = Matrix.hstack(special[:,i], special[:,j], moment, ordinary)
        g = integral_certificate([M[rows,:].det() for rows in combinations(range(6),4)])
        assert not g.has(t)
    # Three exceptional columns cannot contain an ordinary column in their span.
    coordinates = special.inv()*ordinary
    for rows in combinations(range(6),3):
        g = integral_certificate([coordinates[i] for i in rows])
        assert not g.has(t)
    return cases_one


def mod_column(x, y, p):
    return tuple(pow(a, -1, p) if a % p else 0 for a in forms(x,y))


def check_exception(p):
    roots = [i for i in range(p) if (i*i+i-3) % p == 0]
    if not roots:
        return False
    assert len(roots) == 2
    A, B = (mod_column(1, r, p) for r in roots)
    edge = mod_column(2, -1, p)
    assert all((3*(a+b)-12*c-13*w) % p == 0 for a,b,c,w in zip(A,B,edge,wild))
    higher = (0,-1,1,1,1,1)
    diff = [(a-b) % p for a,b in zip(A,B)]
    assert (diff[1]*higher[3]-diff[3]*higher[1]) % p != 0
    return True


def projected_logs(p, H):
    from flint import fmpz_mod_poly_ctx, fmpz_poly

    modulus = p**(2*H+1)
    ring = fmpz_mod_poly_ctx(modulus)
    cyclo = ring(list(fmpz_poly.cyclotomic(p)))
    z = ring.gen()
    iz = pow(z, p-1, cyclo)
    r = 2*p**H
    inv2 = pow(2, -1, modulus)

    def log_of_one_plus(v):
        # v is divisible by p^H. Higher terms vanish at the chosen precision.
        return (v - inv2*v*v) % cyclo

    def log_of_quadratic(v):
        return log_of_one_plus((v + v*v) % cyclo)

    def log_side(v):
        return log_of_quadratic(iz*v) - log_of_quadratic(z*v)

    def log_difference(v):
        return log_of_one_plus(-iz*v) - log_of_one_plus(-z*v)

    # b=-a makes the first row exactly one, preserving all required digits.
    logs = [ring(0), log_side(-r), -log_side(r), log_difference(-r),
            log_difference(r), -log_difference(-r*r)]
    for k in [1, p-4]:
        # -e_k log/G_k from polynomials in z; rational terms are killed.
        weights = [0] + [pow(j, k*p**(2*H), modulus) for j in range(1,p)]
        local = [sum(int(c)*weights[j] for j,c in enumerate(poly)) % modulus for poly in logs]
        second = [0, -weights[2], weights[2], weights[2], weights[2], 2]
        assert local == [(2*r*int(a)+r*r*int(b)) % modulus for a,b in zip(wild,second)]
    return len(logs)*2


def cubic_and_other_weights():
    from sympy import binomial

    L = forms(1, t)
    U = Matrix([[Poly(f**3, t).nth(i) for i in range(4)] for f in L])
    row = Matrix([[6, -3, -3, -1, 1, 0]])
    assert U[:4,:].det() == 18 and row*U == Matrix.zeros(1,4)
    assert (row*wild)[0] == -4
    for d in range(1,6):
        coeff = Matrix([[Poly(f**d,t).nth(i)/binomial(d,i) for i in range(d+1)] for f in L])
        determinants = [coeff[list(rows),:].det() for rows in combinations(range(6),d+1)]
        assert any(det and set(factorint(abs(det))) <= {2,3,5} for det in determinants)


if __name__ == "__main__":
    print("One exceptional direction, integral minor certificates:", check_triples())
    from sympy import primerange
    primes = list(primerange(37, 600))
    print("Three-direction configurations modulo primes:", sum(map(check_exception, primes)), "/", len(primes))
    cubic_and_other_weights()
    print("Cyclotomic local log projections:", sum(projected_logs(p,H) for p in (37,59,101) for H in (3,4)))

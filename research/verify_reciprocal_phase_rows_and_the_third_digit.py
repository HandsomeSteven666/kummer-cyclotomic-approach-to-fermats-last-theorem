"""Integral certificates separating two reciprocal phase columns from the local digit."""

from itertools import combinations
from sympy import Matrix, Poly, QQ, Rational, cancel, discriminant, factorint, ilcm, isprime, symbols

from verify_six_weight_one_directions import basis, exceptional, representatives


t = symbols("t")
F = t**2 + t + 1
coordinates = (t, 1, -1 - t)
cyclic_pairs = tuple((coordinates[i], coordinates[(i + 1) % 3]) for i in range(3))
wild = Matrix([2*y*(x+2*y) for x,y in cyclic_pairs]
              + [-2*coordinates[(i+1) % 3]*coordinates[(i+2) % 3] for i in range(3)])


def local_difference(cusp):
    tame = Matrix([2, 0, 4, 0, 0, 2] if cusp else [2, 2, 2, 1, 1, 1])
    return (wild - F*tame).applyfunc(lambda x: x.expand())


def potential_residual_primes(expressions, removed):
    """Return primes that a rational Bezout identity cannot exclude, with the rows."""
    rows = [Poly(cancel(x / removed), t, domain=QQ) for x in expressions if x != 0]
    assert rows
    integer_rows = []
    for row in rows:
        denominator, cleared = row.clear_denoms(convert=True)
        assert all(q in (2,3,5) for q in factorint(denominator))
        integer_rows.append(cleared)
    g = integer_rows[0]
    multipliers = [Poly(1, t, domain=QQ)]
    for row in integer_rows[1:]:
        if g.degree() == 0:
            break
        a, b, new_g = g.to_field().gcdex(row.to_field())
        assert a*g + b*row == new_g
        multipliers = [a*m for m in multipliers] + [b]
        g = new_g
    assert g.degree() == 0
    multipliers = [m / g.LC() for m in multipliers]
    den = ilcm(1, *(Poly(m, t, domain=QQ).clear_denoms()[0] for m in multipliers))
    assert sum(Poly(m * den, t, domain=QQ) * row for m,row in zip(multipliers,integer_rows)) == Poly(den, t, domain=QQ)
    candidates = set(factorint(den))
    assert candidates <= {2, 3, 5, 7, 11, 17}
    return candidates


def three_minors(row):
    return [row[i]*row[j+1] - row[j]*row[i+1] for i,j in combinations(range(3),2)]


def ordinary_triple_cubic(matrix):
    s = symbols("s")
    cubic = (2*(t**2 - t - 1) + (t**2 - 7*t - 3)*s
             - (t**2 + 9*t + 5)*s**2 - 2*(t**2 + 3*t + 1)*s**3)
    coefficients = Matrix([Poly(cubic, s).nth(i) for i in range(4)])
    assert all(value.expand() == 0 for value in matrix * coefficients)
    j_invariant = F**3 / (t**2 * (t+1)**2)
    assert cancel(discriminant(cubic, s) - F**4 * (2304 / j_invariant - 343)) == 0
    assert (cubic.subs(t, -1) - (2*s+1)*(s**2+s+2)).expand() == 0


def verify_coordinate_sum_vectors():
    plane = Matrix([[1,0],[-1,-1],[0,1],
                    [Rational(1,3),-Rational(1,3)],[-Rational(2,3),-Rational(1,3)],
                    [Rational(1,3),Rational(2,3)]])
    shifts = []
    for rows in [(4,2,0,2,0,0), (0,4,2,0,2,0), (2,0,4,0,0,2)]:
        vector = wild - F*Matrix(rows)
        coordinates = Matrix([vector[0], vector[2]])
        assert all(value.expand() == 0 for value in vector - plane * coordinates)
        shifts.append(coordinates)
    expected = [12*t*F, 12*t*(t+1)*F, -12*(t+1)*F]
    for (i,j), value in zip(combinations(range(3),2), expected):
        assert (Matrix.hstack(shifts[i], shifts[j]).det() - value).expand() == 0
    fixed = local_difference(False).subs(t,-1)
    assert all(value.expand() == 0 for value in local_difference(False)-local_difference(True)-F*fixed)


def verify_local_example():
    p, ell = 59, 54163
    assert isprime(ell) and (ell-1) // p == 918
    a, b, c = 40296, 39262, 1
    powers = [pow(q, p, ell) for q in (a,b,c)]
    assert sum(powers) % ell == 0
    assert (powers[1]**2 + powers[1] + 1) % ell == 0
    assert (p * pow(b,p-1,ell) * (2*powers[1]+1)) % ell != 0
    assert [pow(q,918,ell) for q in (3,2,a+b,b+c,c+a)] == [1,16860,16860,16860,16860]


def certify():
    verify_coordinate_sum_vectors()
    verify_local_example()
    assert basis.det() == 216 and abs(exceptional.det()) == Rational(225,64)
    common_primes = set()
    number = 0
    for cusp in (False, True):
        w = local_difference(cusp)
        m = (basis.inv()*w).applyfunc(lambda x: x.expand())
        if cusp:
            assert all((m[i]+m[i+1]+m[i+2]).expand() == 0 for i in range(4))
            assert cancel((m[0]*m[2]-m[1]**2)/((t+1)**2*F)) == -Rational(4,9)
        else:
            matrix = Matrix(3,4,lambda i,j:m[i+j])
            ordinary_triple_cubic(matrix)
            minors = [matrix[:,cols].det() for cols in combinations(range(4),3)]
            common_primes |= potential_residual_primes(minors,F**2)
            number += 1
        for x,y in representatives:
            # (xT-y)^2 kills the exceptional column, including the point at infinity.
            special_moment = basis.inv()*exceptional[:,representatives.index((x,y))]
            assert all(x*x*special_moment[i+2]-2*x*y*special_moment[i+1]+y*y*special_moment[i] == 0 for i in range(4))
            transformed = [x*x*m[i+2]-2*x*y*m[i+1]+y*y*m[i] for i in range(4)]
            common_primes |= potential_residual_primes(three_minors(transformed), F*(t+1)**(2 if cusp else 0))
            number += 1
        weights = exceptional.inv()*w
        for i,j in combinations(range(6),2):
            entries = [weights[k] for k in range(6) if k not in (i,j)]
            common_primes |= potential_residual_primes(entries,t+1 if cusp else 1)
            number += 1
    return number, sorted(common_primes)


if __name__ == "__main__":
    total, divisors = certify()
    print("Secant cases with rational polynomial certificates:", total)
    print("Prime divisors of Bezout certificate denominators:", divisors)
    print("Ordinary triple cubic, discriminant and second-case factorization verified.")

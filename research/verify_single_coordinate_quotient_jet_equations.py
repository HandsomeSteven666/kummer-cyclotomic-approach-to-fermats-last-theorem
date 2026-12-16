"""Integer elimination of the endpoint jet equations for one coordinate quotient."""

from functools import reduce
from math import comb

from flint import fmpz, fmpz_poly, fmpz_mod_poly_ctx


X = fmpz_poly([0, 1])
ONE = fmpz_poly([1])


def cumulants(limit):
    values = [X, X]
    for _ in range(2, limit + 1):
        values.append(X*(1+X)*values[-1].derivative())
    return values


def determinant(matrix):
    """Fraction-free elimination over Z[X]."""
    mat = [list(row) for row in matrix]
    n = len(mat)
    denominator = ONE
    for k in range(n-1):
        if not mat[k][k]:
            pivot = next((i for i in range(k+1, n) if mat[i][k]), None)
            if pivot is None:
                return 0 * X
            mat[k], mat[pivot] = mat[pivot], mat[k]
            mat[k] = [-v for v in mat[k]]
        for i in range(k+1, n):
            for j in range(k+1, n):
                value = mat[k][k]*mat[i][j]-mat[i][k]*mat[k][j]
                mat[i][j] = value//denominator
        denominator = mat[k][k]
    return mat[-1][-1]


def endpoint_system(d, cs):
    """Columns are X^i X^2 (1+X)^2, i=0,...,d-4 in the reading variable."""
    rows = []
    for m in range(2, d+1):
        rev = fmpz_poly([cs[m][m-j] for j in range(m+1)])
        direct = X**m * cs[m]
        row = []
        for i in range(d-3):
            j = i+2
            at_zero = {j: 1, j+1: 2, j+2: 1}.get(m, 0)
            # At -1 put T = -1 + H, so the column is (H-1)^j H^2.
            at_minus_one = (-1)**(j-(m-2))*comb(j, m-2) if m<=j+2 else 0
            row.append(rev*at_minus_one-direct*at_zero)
        rows.append(row)
    equation = rows[-1][-1]
    for removed in (X-1, X+1, X*X+X+1):
        while equation % removed == 0:
            equation = equation//removed
    return equation//equation.content(), rows[:-1]


def check(limit):
    cs = cumulants(limit)
    for d in range(4, limit+1):
        top, rows = endpoint_system(d, cs)
        g = fmpz(0)
        # With the top equation imposed there are exactly d-2 lower rows.
        # Omit one at a time to obtain all maximal minors.
        minors = []
        for omit in range(len(rows)):
            minor = determinant(rows[:omit]+rows[omit+1:])
            minors.append(minor)
            g = g.gcd(top.resultant(minor))
        assert g, (d, 'unremoved common complex root')
        # Extract prime divisors > d.  Removing the small factors first avoids
        # asking a large-integer factorer to split their high multiplicities.
        clean = g
        for i in range(2, d+1):
            while clean % i == 0:
                clean //= i
        factors = clean.factor()
        assert reduce(lambda a, pair: a*pair[0]**pair[1], factors, fmpz(1)) == clean
        assert all(q.is_prime() for q, _ in factors)
        possible = []
        for q, _ in factors:
            ctx = fmpz_mod_poly_ctx(q)
            x = ctx.gen()
            common = ctx(list(top))
            for minor in minors:
                common = common.gcd(ctx(list(minor)))
            if common.degree()<=0:
                continue
            common = common.gcd(x.pow_mod(q, common)-x)
            common = common // common.gcd(x*(x-1)*(x+1)*(x*x+x+1))
            if common.degree()>0:
                possible.append((int(q), str(common)))
        print(d, 'prime divisors > d:', [int(q) for q, _ in factors],
              'rational slopes after screening:', possible, flush=True)
        assert not possible


if __name__ == '__main__':
    check(24)

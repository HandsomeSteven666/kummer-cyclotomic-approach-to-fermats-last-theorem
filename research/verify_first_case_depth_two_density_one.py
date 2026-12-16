"""Exact checks for the depth-two moment identities and their nonzero blocks."""

from functools import cache
from itertools import combinations
from math import comb, factorial, isqrt, prod

from flint import fmpq, fmpq_mat, fmpq_poly, nmod_mat, nmod_poly


X = fmpq_poly([0, 1])


@cache
def binomial_poly(i):
    return prod((X-j for j in range(i)), start=fmpq_poly([1])) / factorial(i)


def discrete_sum(poly):
    """Polynomial Q with Q(0)=0 and Q(n+1)-Q(n)=poly(n)."""
    values = [poly(j) for j in range(poly.degree()+1)]
    result = fmpq_poly([])
    for j in range(len(values)):
        result += values[0] * binomial_poly(j+1)
        values = [b-a for a, b in zip(values, values[1:])]
    return result


def divide_at_zero(poly, s):
    q = discrete_sum(poly)
    return fmpq_poly(q.coeffs()[s:]), [q[j] for j in range(1, s)]


def rational_moment(poly, r, s=None):
    if s is None:
        return divide_at_zero(poly, r)[0][0]
    quotient, _ = divide_at_zero(poly, s)
    return -rational_moment(quotient(X+1), r)


@cache
def dual_moment(l, r, s=None):
    exponents = (1,)*r if s is None else (1,)*(r-1) + (2,) + (1,)*(s-1)
    total = fmpq(0)
    for start in combinations(range(1, l+1), len(exponents)-1):
        denominator = prod(n**k for n, k in zip((*start, l+1), exponents))
        total += fmpq(1, denominator)
    return (-1)**(l+sum(exponents)-1) * total


@cache
def paired_moment(i, r, j, s):
    return sum(comb(l, i)*comb(i, i+j-l) *
               (dual_moment(l, r, s)+dual_moment(l, s, r)+dual_moment(l, r+s))
               for l in range(max(i, j), i+j+1))


def modq(value, p):
    value = fmpq(value)
    return int(value.numerator) * pow(int(value.denominator), -1, p) % p


def direct_prefix(p, *index):
    prefix = [1]*(p+1)
    for k in index:
        updated = [0]*(p+1)
        for a in range(1, p):
            updated[a+1] = (updated[a]+prefix[a]*pow(a, -k, p)) % p
        prefix = updated
    return prefix


def check_moments():
    for i in range(9):
        for r in range(1, 6):
            assert rational_moment(binomial_poly(i), r) == dual_moment(i, r)
            for s in range(1, 6):
                assert rational_moment(binomial_poly(i), r, s) == dual_moment(i, r, s)
    for p in (13, 17, 19, 23, 31):
        for r in range(1, 6):
            for s in range(1, 6):
                prefix = direct_prefix(p, r, s)
                for h in range(1, s):
                    t = s-h
                    closed = ((-1)**t * fmpq(comb(r+t, r), r+t) *
                              fmpq.bernoulli(p-r-t))
                    assert direct_prefix(p, r, t)[p] == modq(closed, p)
                for i in (0, 1, 4, 9, p-2):
                    poly = binomial_poly(i)
                    evaluated = sum(comb(n-1, i)*prefix[n] for n in range(1, p+1))
                    _, low = divide_at_zero(poly, s)
                    correction = sum(modq(c, p)*direct_prefix(p, r, s-h)[p]
                                     for h, c in enumerate(low, start=1))
                    assert (evaluated+correction) % p == modq(rational_moment(poly, r, s), p)
    p, r, s = 13, 1, 3
    a, b = direct_prefix(p, r), direct_prefix(p, s)
    assert paired_moment(0, r, 0, s) == 0
    assert sum(a[n]*b[n] for n in range(1, p+1)) % p == 8


def check_blocks():
    for d in range(2, 8):
        indices = [(i, r) for i in range(d) for r in range(1, d+1)]
        mat = fmpq_mat([[paired_moment(i, r, j, s) for j, s in indices]
                        for i, r in indices])
        product_blocks = fmpq(1)
        for u in range(1-d, d):
            row = [(i, r) for i, r in indices if i-r+1 == u]
            col = [(j, s) for j, s in indices if j-s+1 == -u]
            n = d-abs(u)
            cauchy = fmpq_mat([[fmpq(1, r+s-1) for j, s in col] for i, r in row])
            block = fmpq_mat([[paired_moment(i, r, j, s) for j, s in col] for i, r in row])
            for i, r in row:
                for j, s in indices:
                    if i+j < r+s-2:
                        assert paired_moment(i, r, j, s) == 0
                for j, s in col:
                    assert paired_moment(i, r, j, s) == -(1+fmpq(1, r+s-1)) / (
                        r*s*factorial(i)*factorial(j))
            remove_scale = prod(r*factorial(i) for i, r in row)
            remove_scale *= prod(s*factorial(j) for j, s in col)
            assert abs(block.det())*remove_scale == (1+d*n)*cauchy.det()
            product_blocks *= block.det()
        assert abs(mat.det()) == abs(product_blocks) and product_blocks != 0
        if d == 5:
            exceptional = nmod_mat([[modq(mat[i, j], 13) for j in range(d*d)]
                                    for i in range(d*d)], 13)
            assert exceptional.rank() == 24
        for p in (17, 19, 23, 29, 31, 37, 41, 43):
            finite = nmod_mat([[modq(mat[i, j], p) for j in range(d*d)]
                               for i in range(d*d)], p)
            assert finite.rank() >= d*d-2
            if p > d*d+1:
                assert finite.rank() == d*d


def check_shifted_windows():
    for h in (1, 2, 3):
        for d in (2, 3, 4):
            indices = [(i, r) for i in range(h, h+d) for r in range(h+1, h+d+1)]
            for u in range(1-d, d):
                rows = [(i, r) for i, r in indices if i-r+1 == u]
                cols = [(j, s) for j, s in indices if j-s+1 == -u]
                cauchy = fmpq_mat([[fmpq(1, r+s-1) for _, s in cols] for _, r in rows])
                augmented = fmpq_mat([[-r*s*factorial(i)*factorial(j)*paired_moment(i,r,j,s)
                                       for j, s in cols] for i, r in rows])
                assert augmented.det() == (1+(d-abs(u))*(2*h+d))*cauchy.det()
    for p in (11, 13, 17, 19, 23, 31, 37, 47, 73, 101, 137, 211):
        d = isqrt(p+2)+1
        nonzero = {k for k in range(3, p-1, 2) if modq(fmpq.bernoulli(p-k), p)}
        for h in range((p-1)//2-d+1):
            assert any(h+2 <= k <= 2*h+2*d-1 for k in nonzero)


def check_common_parameter():
    p = 1669
    x = nmod_poly([0, 1], p)
    factor = x*(1-x)
    reduced = 1-2*x
    found = {}
    for k in range(3, 242, 2):
        reciprocal = nmod_poly(list(reversed(reduced.coeffs())), p)
        common = reduced.gcd(reciprocal)
        if common.degree() > 0:
            roots = {int(root) for root, multiplicity in common.roots()}
            assert len(roots) == common.degree()
            for root in roots:
                orbit = {root, (1-root) % p, pow(root, -1, p), pow(1-root, -1, p),
                         root*pow(root-1, -1, p) % p, (root-1)*pow(root, -1, p) % p}
                assert roots == orbit
            found[k] = roots
        reduced = (factor*reduced).derivative()
        reduced = (factor*reduced).derivative()
    assert found == {59: {2, 835, 1668}, 183: {249, 1421}}


@cache
def product_primitive(i, j):
    return discrete_sum(binomial_poly(i)*binomial_poly(j))


def weight_error(i, r, j, s, k, p):
    def g(r):
        return (-1)**(k-r)*comb(k, r)*pow(k, -1, p) if r < k else 0
    h = r+s-k
    return ((g(r)+g(s))*modq(product_primitive(i, j)[h], p)) % p if h > 0 else 0


def check_weight_blocks():
    for d, m, p in ((5, 5, 23), (7, 7, 31)):
        indices = [(i, r) for i in range(m) for r in range(1, d+1)]
        prefixes = {r: direct_prefix(p, r) for r in range(1, d+1)}
        bernoulli = {k: modq(fmpq.bernoulli(p-k), p) for k in range(3, 2*d, 2)}
        for k in range(3, d+1, 2):
            e = min(k-1, d-k+1, m)
            selected = [(i, r) for i, r in indices if i < e and (r <= e or k <= r < k+e)]
            submatrix = nmod_mat([[weight_error(i, r, j, s, k, p) for j, s in selected]
                                  for i, r in selected], p)
            assert submatrix.rank() == 2*e**2
        for i, r in indices:
            for j, s in indices:
                observed = sum(comb(n-1, i)*comb(n-1, j)*prefixes[r][n]*prefixes[s][n]
                               for n in range(1, p+1))
                predicted = sum(val * weight_error(i, r, j, s, k, p)
                                for k, val in bernoulli.items())
                assert (modq(paired_moment(i, r, j, s), p)-observed-predicted) % p == 0
    d, m, p = 6, 7, 101
    indices = [(i, r) for i in range(m) for r in range(1, d+1)]
    entries = []
    for i, r in indices:
        for j, s in indices:
            n = i+j
            difference = (X+1)**n-X**n
            value = (rational_moment(difference, r, s) + rational_moment(difference, s, r)
                     + rational_moment(difference, r+s))
            t = n-r-s+1
            expected = fmpq(0)
            if t >= 0:
                bernoulli_at_one = fmpq(1, 2) if t == 1 else fmpq.bernoulli(t)
                expected = -bernoulli_at_one/factorial(t)*(
                    fmpq(factorial(r+t-1), factorial(r)) +
                    fmpq(factorial(s+t-1), factorial(s))) + (t == 1)
            assert value == expected
            mask = pow((i-r+d)*(j-s+d)+2, 5, p)
            entries.append(mask*modq(value, p) % p)
    assert nmod_mat(m*d, m*d, entries, p).rank() <= 2*(m+d-1)


if __name__ == "__main__":
    check_moments()
    check_blocks()
    check_shifted_windows()
    check_common_parameter()
    check_weight_blocks()
    print("Exact discrete and dual moments agree; finite depth-two corrections checked.")
    print("Ranks, anti-diagonal blocks and the factors 1+d*n checked for d=2,...,7.")
    print("Shifted Cauchy factors and the Bernoulli windows checked.")
    print("Common orbits, exact single-weight error ranks and masked moments checked.")

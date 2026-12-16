"""Exact small certificates for full Pollaczek specialization and orbit boundaries."""

from fractions import Fraction
from functools import reduce
from itertools import combinations, permutations
from math import comb, gcd

from flint import fmpz, fmpz_mat, fmpz_poly, nmod_mat, nmod_poly


T = fmpz_poly([0, 1])
PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 43, 47, 199)


def mod_poly(f, p):
    return nmod_poly([int(c) % p for c in f.coeffs()], p)


def gcd_family(polynomials):
    return reduce(lambda f, g: f.gcd(g), polynomials)


def shift_columns(polys, monic):
    s = monic.degree()
    degree = max(f.degree() for f in polys)

    def shifted(f, k):
        coeffs = [int(c) for c in f.coeffs()]
        return [0]*k + coeffs + [0]*(degree+s-k-len(coeffs))

    for k in range(degree):
        yield shifted(monic, k)
    for poly in polys:
        for k in range(s):
            yield shifted(poly, k)


def integer_certificate(polys, monic, common):
    """Choose independent columns mod 1009, then take their actual integer minor."""
    s = monic.degree()
    degree = max(f.degree() for f in polys)
    rank = degree+s-common.degree()
    basis, chosen, pivot_rows = {}, [], []
    p = 1009
    for col in shift_columns(polys, monic):
        v = [c % p for c in col]
        for row in sorted(basis):
            c = v[row]
            if c:
                v = [(a-c*b) % p for a, b in zip(v, basis[row])]
        row = next((i for i, c in enumerate(v) if c), None)
        if row is None:
            continue
        inv = pow(v[row], -1, p)
        basis[row] = [c*inv % p for c in v]
        chosen.append(col)
        pivot_rows.append(row)
        if len(chosen) == rank:
            break
    assert len(chosen) == rank
    submatrix = fmpz_mat([[col[row] for col in chosen] for row in pivot_rows])
    certificate = abs(int(submatrix.det()))
    norm_squared = max(sum(int(c)**2 for c in f.coeffs()) for f in polys)
    assert certificate % p and certificate**2 <= norm_squared**rank
    return rank, certificate


def check_generators():
    # At 13 the quadratic acquires 3 as a common root. At 5 only multiplicity grows.
    for F, f, bad, factor in (
            ((T-2)*(T*T+T+1), (T-2)*(T-3), 13, T-3),
            ((T-1)**2, (T-1)*(T+4), 5, T-1)):
        polys = [F, f]
        G = gcd_family(polys)
        rank, J = integer_certificate(polys, F, G)
        for p in PRIMES:
            reduced = gcd_family([mod_poly(v, p) for v in polys])
            expected = mod_poly(G*factor if p==bad else G, p)
            assert reduced == expected
            cols = list(shift_columns(polys, F))
            actual_rank = nmod_mat([[a % p for a in col] for col in cols], p).rank()
            assert actual_rank == rank - (p==bad)
        assert J % bad == 0
        print(f"toy p={bad}: selected determinant {J}, rank {rank} -> {rank-1}")


def exponents(n):
    cols = [j for j in range(1, n) if gcd(n,j)==1]
    return [[(j*pow(n,-1,m)-1) % m - m//n for j in cols]
            for m in range(1,2*n) if gcd(n,m)==1]


def minor_from_permutations(rows):
    h = len(rows)
    coefficients = [0]*(1+sum(max(row) for row in rows))
    for perm in permutations(range(h)):
        degree = sum(row[i] for row,i in zip(rows, perm))
        inversions = sum(perm[i]>perm[j] for i,j in combinations(range(h),2))
        coefficients[degree] += (-1)**inversions
    return fmpz_poly(coefficients)


def check_pollaczek(n):
    rows = exponents(n)
    h = len(rows[0])
    polys = [minor_from_permutations(subset) for subset in combinations(rows,h)]
    assert len(polys)==comb(2*h,h)
    F = polys[-1]
    assert F[F.degree()] == 1 and abs(F[0]) == 1
    assert all(sum(int(c)**2 for c in f.coeffs()) <= h**h for f in polys)
    G = gcd_family(polys)
    rank, J = integer_certificate(polys, F, G)
    assert all(int(q) in PRIMES for q, _ in fmpz(J).factor())
    bad = []
    for p in PRIMES:
        reduced = gcd_family([mod_poly(f,p) for f in polys])
        if reduced != mod_poly(G,p):
            bad.append(p)
            assert J % p == 0 and reduced.degree() > G.degree()
            extra, remainder = divmod(reduced, mod_poly(G,p))
            assert not remainder and extra == mod_poly(
                {(5,2): T+1, (8,5): (T+1)**2}[n,p], p)
        for t in range(p):
            actual = nmod_mat([[pow(t,e,p) for e in row] for row in rows],p)
            assert (actual.rank() < h) == (reduced(t) == 0)
    assert bad == {4:[], 5:[2], 6:[], 8:[5]}[n]
    print(f"n={n}: {len(polys)} minors, gcd degree {G.degree()}, "
          f"rank {rank}, J={J}, all gcd exceptions {bad}")


def check_orbits():
    limit = 8
    c = fmpz_poly([1])
    for k in range(1,limit+1):
        if k!=6:
            c *= fmpz_poly.cyclotomic(k)
    reflected = c(1-T)
    resultant = abs(int(c.resultant(reflected)))
    assert resultant > 0
    with_six = c*fmpz_poly.cyclotomic(6)
    assert with_six.resultant(with_six(1-T)) == 0
    primes_checked = 0
    for p in PRIMES:
        if p <= limit or resultant % p == 0:
            continue
        primes_checked += 1
        for t in range(2,p):
            if (t*t-t+1) % p == 0:
                continue
            inv = lambda z: pow(z % p,-1,p)
            pairs = [(t,inv(t)), ((1-t) % p,inv(1-t)),
                     ((t-1)*inv(t) % p,t*inv(t-1) % p)]
            low = [c(pair[0]) % p == 0 for pair in pairs]
            assert sum(low) <= 1
            assert all((c(a) % p == 0) == (c(b) % p == 0) for a,b in pairs)
            if t==2:
                assert pairs[0][0]==2 and set(pairs[0])==set(pairs[2])
                assert pairs[1]==(p-1,p-1)
    assert primes_checked
    # The norm bound for the rational orbit invariant on the circle of radius two.
    a, b = 13-20*T+16*T*T, 5-4*T
    assert 3*a.derivative()*b-2*b.derivative()*a == -4*(64*T*T-140*T+49)
    assert 64*T*T-140*T+49 == (16*T-7)*(4*T-7)
    def square_norm(u):
        return (13-20*u+16*u*u)**3/(16*(5-4*u)**2)
    minimum = square_norm(Fraction(7,16))
    assert minimum == Fraction(27**2*13,64**2) > 1
    assert min(square_norm(Fraction(-1)),square_norm(Fraction(1))) > minimum
    print(f"L={limit}: reflection resultant {resultant}; {primes_checked} good primes; "
          f"orbit-boundary minimum squared {minimum}")


if __name__ == "__main__":
    check_generators()
    for denominator in (4,5,6,8):
        check_pollaczek(denominator)
    check_orbits()

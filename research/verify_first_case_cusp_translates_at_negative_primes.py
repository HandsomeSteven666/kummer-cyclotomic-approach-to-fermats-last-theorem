"""Test the cusp translates by jets of functions, independently of the norm gap."""

from math import comb


def value_matrix(p, ell, m, r, w0, y0):
    # Coordinates at the smooth non-Weierstrass point in powers of w-w0.
    y = [y0]
    for i in range(1, m):
        rhs = -4 * comb(p, i) * pow(w0, p-i, ell)
        interior = sum(y[j] * y[i-j] for j in range(1, i))
        y.append((rhs-interior) * pow(2*y0, -1, ell) % ell)
    y[0] = (y[0]-1) % ell
    w_powers = [[1] + [0]*(m-1)]
    for _ in range((m+r)//2):
        last = w_powers[-1]
        w_powers.append([(w0*a + b) % ell for a, b in zip(last, [0]+last[:-1])])
    columns = w_powers[r:(m+r)//2 + 1]
    for j in range((m+r-p)//2 + 1):
        column = [sum(y[k] * w_powers[j][i-k] for k in range(i+1)) % ell for i in range(m)]
        columns.append(column)
    return columns


def has_kernel(columns, ell):
    # These are column vectors. Row-reducing the transpose computes column rank.
    if not columns:
        return False
    rows = [col.copy() for col in columns]
    rank = 0
    for i in range(len(rows[0])):
        pivot = next((j for j in range(rank, len(rows)) if rows[j][i]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        inverse = pow(rows[rank][i], -1, ell)
        for j in range(rank+1, len(rows)):
            multiplier = rows[j][i] * inverse % ell
            if multiplier:
                rows[j] = [(a-multiplier*b) % ell for a, b in zip(rows[j], rows[rank])]
        rank += 1
        if rank == len(rows):
            return False
    return True


def check(p, ell, d, m):
    assert ell**(d//2)+1 == m*p
    g = (p-1)//2
    tested = gap_tests = allowed = actual = 0
    for y in range(2, ell-1):
        w0 = pow((1-y*y)*pow(4, -1, ell), pow(p, -1, ell-1), ell)
        for r in range(g+1):
            # Varying y through both signs also tests the other cusp sign.
            can_divide = has_kernel(value_matrix(p, ell, m, r, w0, y), ell)
            gap = m+r >= p and r > m-g and comb(m, m-g) % ell != 0
            excluded = m+r < p or gap
            assert not (excluded and can_divide), (p, ell, w0, y, r)
            tested += 1
            gap_tests += int(gap)
            allowed += int(not excluded)
            actual += int(can_divide)
    print(f"p={p} ell={ell} m={m} jet tests={tested}, norm-gap tests={gap_tests}, "
          f"outside proved exclusions={allowed}, actual principal divisors={actual}")


def check_wild_moments(p):
    g = (p-1)//2
    coefficient_degrees = {g+k*(p-1) for k in range(g+1)}
    assert all(p*i-j not in coefficient_degrees for i in range(1,g+1) for j in range(1,g+1))
    tested = 0
    for a in range(1,p-1):
        b,c = (-1-a) % p,1
        coords = (a,b,c)
        if len(set(coords)) < 3:
            continue
        ys, ws = [], []
        for i,j,l in ((a,b,c),(b,c,a),(c,a,b)):
            ys.append((j-l)*pow(i,-1,p) % p)
            ws.append(j*l*pow(i,-2,p) % p)
        inv_y = [pow(y,-1,p) for y in ys]
        for x,y,inv in zip(ws,ys,inv_y):
            assert (y*y-1+4*x) % p == 0
            ratio = y*pow(-1,g+1,p)*pow((4*x-1)%p,-(g+1),p) % p
            assert ratio == inv
        expected = 9*a*b*c*pow((a-b)*(a+2*b)*(2*a+b),-1,p) % p
        assert expected == sum(inv_y)%p != 0
        if len(set(ws)) == 3:
            matrix = [[pow(node,k,p) for k in (1,3,5,7)] for node in [1,*inv_y]]
            assert not has_kernel(matrix,p)
            tested += 1
    print(f"p={p}, full four-column wild moment matrices={tested}")


def check_diagonal_disk(p):
    # Both tested Wieferich primes admit actual local p-th roots of 4 and -2.
    assert pow(2, p-1, p*p) == 1
    for h in (1, 2, 3):
        modulus = p**(2*h+4)
        a, b = 1, 1+p**h
        ap, bp = pow(a, p, modulus), pow(b, p, modulus)
        cp = (-ap-bp) % modulus
        assert pow(cp, p-1, p*p) == 1
        y = (ap-bp)*pow(cp, -1, modulus) % modulus
        assert y % p**(h+1) == 0 and y % p**(h+2) != 0
        xp = 4*ap*bp*pow(cp, -2, modulus) % modulus
        assert (1-xp-y*y) % modulus == 0
        assert (xp-1) % p**(2*h+2) == 0 and (xp-1) % p**(2*h+3) != 0
    print(f"p={p}, diagonal chart checked for h=1,2,3")


if __name__ == "__main__":
    for parameters in [(11, 43, 2, 4), (13, 103, 2, 8), (11, 109, 2, 10), (37, 11, 6, 36)]:
        check(*parameters)
    for p in (11,13,37,59,1093):
        check_wild_moments(p)
    for p in (1093, 3511):
        check_diagonal_disk(p)

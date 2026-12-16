"""Test the line sums, perturbed moment ranks and rational-prime capacity."""

from fractions import Fraction
from math import isqrt

from flint import fmpz_mod_ctx, fmpz_mod_mat, fmpz_mod_poly_ctx
from sympy import primitive_root


def check_local_grid(p, a, b, c):
    assert (a+b+c) % p == 0 and a*b*c % p
    modulus = p**3
    ring = fmpz_mod_poly_ctx(modulus)
    phi = ring([1]*p)
    roots = [pow(ring.gen(), k, phi) for k in range(p)]
    weights = [pow(k, p*p, modulus) for k in range(p)]
    rho = -b*pow(a, -1, p) % p
    grid = {}
    for r in range(p):
        for j in range(p):
            i = (j-r) % p
            linear = a*roots[-j] + b*roots[-i] + c*(roots[-1]-1)
            unit = linear*pow(a+b, -1, modulus) % phi
            # The p-th power removes mu_p. Its weight-one logarithm
            # modulo p^3 equals the projection of unit^p-1 there:
            # unit^p-1 is in lambda^(p+1), so its square has
            # weight-one projection in lambda^(3p-2).
            delta = pow(unit, p, phi)-1
            numer = sum(int(v)*w for v, w in zip(delta.coeffs(), weights))
            assert numer % (p*p) == 0
            grid[r, j] = numer//(p*p) % p
    for t in range(p):
        assert sum(grid[t, j] for j in range(p)) % p == p-1
        for k in range(p):
            assert sum(grid[r, (t-k*r) % p] for r in range(p)) % p == (pow(rho, k, p)-1) % p
    print("cyclotomic grid", p, (a, b, c), "verified lines", p*(p+1))


def check_ranks(p):
    e = p-1
    m = e//2
    ctx = fmpz_mod_ctx(p)
    cases = 0
    for rho in range(2, p):
        base = [sum(pow(rho, t, p)*pow(t, d, p) for t in range(p)) % p for d in range(p)]
        shifts = range(p) if p <= 11 else (0, 1, p//2, p-1)
        for a in shifts:
            for b in shifts:
                moments = [(v+(a if d == 0 else 0)+b*(-1)**d) % p for d, v in enumerate(base)]
                for k in range(m+1):
                    block = fmpz_mod_mat([moments[r:r+e-k+1] for r in range(k+1)], ctx)
                    loss = k+1-block.rank()
                    assert loss == 0 or (loss == 1 and k == m and (a or b))
                cases += 1
    print("all degree blocks", p, "weight and perturbation choices", cases)


def check_fixed_factor_branch():
    p, ell, digits = 37, 223, 6
    modulus = ell**digits
    xi = pow(60, ell**(digits-1), modulus)
    eta = pow(xi, -1, modulus)-1
    d = 38
    assert pow(xi, p, modulus) == 1 and xi % ell != 1
    assert p*(pow(d+eta, p-1, ell)-pow(d, p-1, ell)) % ell == 191
    for _ in range(digits.bit_length()):
        error = pow(d+eta, p, modulus)-pow(d, p, modulus)-1
        derivative = p*(pow(d+eta, p-1, modulus)-pow(d, p-1, modulus))
        d = (d-error*pow(derivative, -1, modulus)) % modulus
    e = (d+eta) % modulus
    t = pow(d, p, modulus)
    assert (pow(e, p, modulus)-t-1) % modulus == 0
    assert (xi % ell**2, d % ell**2, e % ell**2) == (3182, 39063, 26325)
    assert (t*t+t+1) % ell**2 == ell*95 and pow(p, 6, ell) == 132
    for r in range(1, digits):
        b, a = d+ell**r, -e
        bp = pow(b, p, modulus)
        for _ in range(digits.bit_length()):
            error = pow(a, p, modulus)+bp+1
            a = (a-error*pow(p*pow(a, p-1, modulus), -1, modulus)) % modulus
        assert (pow(a, p, modulus)+bp+1) % modulus == 0
        assert (bp-t) % ell**r == 0 and (bp-t) % ell**(r+1) != 0
    print("fixed Q factor", ell, "verified multiplicities", list(range(1, digits)))


def check_capacity(p, ell, model=None):
    n = (ell-1)//p
    assert n*p == ell-1 and n % 6 == 0
    g = int(primitive_root(ell))
    a, b = pow(g, n//3, ell), pow(g, 2*n//3, ell)
    if model is not None:
        xi, d = model
        e = (d+pow(xi, -1, ell)-1) % ell
        assert (pow(e, p, ell)-pow(d, p, ell)) % ell == 1
        a, b = -e, d
    assert (pow(a, p, ell)+pow(b, p, ell)+1) % ell == 0
    z = pow(g, n, ell)
    logs = {pow(z, i, ell): i for i in range(p)}
    cells = set()
    triples = 0
    for t, exponent in logs.items():
        if t == 1:
            continue
        count = 0
        for x, j0 in logs.items():
            y = (1-t-a*x)*pow(b, -1, ell) % ell
            if y in logs:
                i = logs[y]*pow(exponent, -1, p) % p
                j = j0*pow(exponent, -1, p) % p
                assert (a*pow(t, j, ell)+b*pow(t, i, ell)+t-1) % ell == 0
                cells.add((i, j))
                count += 1
        excess = max(0, n*n*count-ell-1)
        assert excess <= isqrt((n-1)**2*(n-2)**2*ell)
        if n**3 >= 4*p:
            assert 4*count**3 < 27*p*p
        triples += count
    assert 0 < len(cells) <= triples
    print("residual Fermat point", p, ell, "occupied cells", len(cells), "triples", triples)


if __name__ == "__main__":
    for prime in (5, 7, 11, 17, 37):
        check_local_grid(prime, 1, 2, -3)
        check_local_grid(prime, 2, -1, prime-1)
        check_ranks(prime)
    for prime, ell in ((5, 31), (7, 43), (11, 67), (17, 103), (37, 223)):
        check_capacity(prime, ell)
    check_capacity(37, 673549, (339583, 195928))
    check_fixed_factor_branch()
    allowed = [j for j in range(1, 749) if j % 5 != 4]
    assert len(allowed) == 599 and allowed[-2:] == [747, 748]
    partial = sum(Fraction(1, j) for j in allowed[:-1])
    assert partial < 6 <= partial+Fraction(1, allowed[-1])
    print("598-term sieve gap", float(6-partial))

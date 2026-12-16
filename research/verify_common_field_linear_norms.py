"""Check common-field lines and tame norm orders on finite Fermat fibres."""

from math import gcd, lcm, prod

from flint import fmpz

from verify_marked_layer_reciprocity import primitive_root_of_order, valuation, weights


def fibres(p, j, target):
    found = 0
    for k in range(2, 130, 2):
        ell = 1 + k*p**j
        if not fmpz(ell).is_prime():
            continue
        roots = {pow(c, p, ell): c for c in range(1, ell)}
        generator = primitive_root_of_order(ell, p**j, p)
        for e in range(1, p**j):
            if e % p == 0:
                continue
            xi = pow(generator, e, ell)
            c = roots.get((pow(xi, p, ell) - 1) % ell)
            if c is None:
                continue
            yield ell, xi, c
            found += 1
            break
        if found == target:
            return
    raise AssertionError((p, j, found))


def lifted_origin(p, ell, xi, original_c, m):
    ring = ell**(m+1)
    marked = pow(xi, ell**m, ring)
    b = -marked+ell**m
    def lift_pth_root(value):
        x, modulus = original_c, ell
        while modulus < ring:
            correction = ((value-pow(x, p, modulus*ell))//modulus *
                          pow(p*pow(x, p-1, ell), -1, ell)) % ell
            x += correction*modulus
            modulus *= ell
        assert pow(x, p, ring) == value % ring
        return x
    alpha = lift_pth_root(pow(marked, p, ring)-1)
    c = lift_pth_root(-1-pow(b, p, ring))
    xa = (alpha-c) % ring
    xb = (b*alpha*pow(marked, -1, ring)+c) % ring
    x0 = (marked+b) % ring
    assert all(valuation(z, ell) == m for z in (xa, xb, x0))
    den = pow(c*(x0//ell**m), -1, ell)
    assert (-b*(xa//ell**m)*den + pow(b*pow(c, -1, ell), p, ell)) % ell == 0
    assert (marked*(xb//ell**m)*den + pow(c, -p, ell)) % ell == 0


def check(p, j, t, ell, xi, c):
    a, b = 1, (-xi) % ell
    zeta = pow(xi, p**(j-1), ell)
    n = p**(t+1)
    root = pow(xi, p**(j-t-1), ell)
    logs = {pow(root, i, ell): i for i in range(n)}
    indices = lambda value: logs[pow(value % ell, (ell-1)//n, ell)]
    c1, c2 = weights(p, 2, True), weights(p, t)
    coeff = [0]*p
    for u, cu in c1.items():
        for v, cv in c2.items():
            coeff[u*v % p] += cu*cv
            coeff[-u*v % p] -= cu*cv
    assert sum(coeff) == 0 and sum(i*c for i, c in enumerate(coeff)) % p == 2
    assert (pow(a, p, ell) + pow(b, p, ell) + pow(c, p, ell)) % ell == 0
    for m in (1, 2, p):
        lifted_origin(p, ell, xi, c, m)

    table = []
    for r in range(p):
        for v in range(p):
            alpha = c*pow(zeta, r, ell) % ell
            x = xi*pow(zeta, v, ell) % ell
            delta = alpha*pow(x, -1, ell) % ell
            xa, xb, x0 = (a*alpha-c) % ell, (b*delta+c) % ell, (a*x+b) % ell
            assert (xa == 0, xb == 0, x0 == 0) == (r == 0, r == v, v == 0)
            assert (a*x*xb-b*xa-c*x0) % ell == 0
            if x0:
                u = -b*xa*pow(c*x0, -1, ell) % ell
                w = a*x*xb*pow(c*x0, -1, ell) % ell
                assert (u+w) % ell == 1
            table.append((r, v, xa, xb, x0))

    combinations, strict = 0, 0
    for side, s in enumerate((a, b)):
        fs = [(1 + c*pow(s, -1, ell)*pow(zeta, z, ell)) % ell for z in range(p)]
        vals = [prod(pow(fs[(z+i) % p], coeff[i], ell) for i in range(p)) % ell
                for z in range(p)]
        assert prod(vals) % ell == 1
        for mult in (1, p, 2):
            read = [mult*indices(y) % n for y in vals]
            diffs = [mult*indices(y*pow(fs[0], -1, ell)) % n for y in fs]
            cross, diag = n//gcd(n, *read), n//gcd(n, read[0])
            assert cross == n//gcd(n, *read[1:]) == n//gcd(n, *diffs)
            strict += cross > diag
            points = []
            for r, v, xa, xb, x0 in table:
                z = r if side == 0 else (r-v) % p
                # Direct evaluation from the conjugates of w at this grid point.
                alpha = c*pow(zeta, r, ell) % ell
                x = xi*pow(zeta, v, ell) % ell
                local = alpha if side == 0 else -alpha*pow(x, -1, ell) % ell
                direct = prod(pow((1+local*pow(zeta, i, ell)) % ell,
                                  coeff[i], ell) for i in range(p)) % ell
                assert direct == vals[z]
                row = tuple(read[z] if zero == 0 else 0 for zero in (xa, xb, x0))
                points.append(row)
            direct_orders = [n//gcd(n, *(row[i] for row in points)) for i in range(3)]
            expected = [cross]*3
            expected[side] = diag
            assert direct_orders == expected
            # At large p^t include both unit and nonunit coefficients, plus cancellations.
            coeffs = {0, 1, -1, 2, -2, p, -p, n//p, n}
            for u in coeffs:
                for v in coeffs:
                    mixed = [u*ra + v*rb - (u+v)*r0 for ra, rb, r0 in points]
                    assert n//gcd(n, *mixed) == cross//gcd(cross, u, v)
                    for triple in ((u, v, 0), (u, 0, v), (0, u, v), (u, v, -u-v)):
                        paired = [sum(w*x for w, x in zip(triple, row)) for row in points]
                        assert n//gcd(n, *paired) == lcm(*(
                            d//gcd(d, m) for m, d in zip(triple, expected)))
                    combinations += 1
    return len(table), combinations, strict


def wild_cyclotomic_orders():
    checks, comparison, nontrivial = 0, set(), 0
    for p in (5, 7, 11, 37):
        for h0 in (2, 3*p-1):
            for j0 in (3, 2*h0+3):
                for target in {h0+1, j0+2*h0-1, j0+2*h0, j0+2*h0+1}:
                    a = 1+p**h0
                    modulus = p**(target+1)
                    b = (-(1+p**target)*pow(a, -1, modulus)) % modulus
                    assert valuation(a+b, p) == h0
                    kappa = valuation(pow(a*b, p-1)-1, p)
                    assert kappa == target
                    precision = max(j0+kappa+12, 2*(j0+h0)+12, 2*j0+10)
                    full = p**(precision+1)
                    aa, bb = (pow(v, p**j0, full) for v in (a, -b))
                    cofactor = sum(pow(aa, p-i-1, full)*pow(bb, i, full)
                                   for i in range(p)) % full
                    assert cofactor % p == 0
                    cofactor //= p
                    depth = valuation(cofactor-1, p)
                    unit = bb*pow(aa, -1, full) % full
                    centered = sum(pow(unit, i, full)
                                   for i in range(-(p//2), p//2+1)) % full
                    assert centered % p == 0
                    assert valuation(centered//p-1, p) == 2*(j0+h0)
                    stable = j0+2*h0-kappa
                    comparison.add((stable > 0)-(stable < 0))
                    if stable:
                        assert depth == min(j0+kappa, 2*(j0+h0))
                    for t in {1, j0-1}:
                        cycl = p**(j0+t+1)
                        action = pow(cofactor, -1, cycl)
                        order = 1
                        while pow(action, order, cycl) != 1:
                            order *= p
                        assert order == p**max(0, t+1+j0-depth)
                        if stable > 0:
                            assert order == p**max(0, t+1-kappa)
                        nontrivial += order > 1
                        checks += 1
    assert comparison == {-1, 0, 1} and nontrivial
    return checks, nontrivial


def lifted_steinberg_residues():
    count = 0
    for p, n, j in ((3, 2, 3), (3, 2, 4), (5, 2, 3), (5, 2, 4),
                    (5, 3, 4), (5, 3, 6), (7, 2, 3), (7, 2, 4)):
        order = p**n
        ell = next(1+k*p**j for k in range(2, 250, 2)
                   if k % p and fmpz(1+k*p**j).is_prime())
        xi = primitive_root_of_order(ell, order, p)
        roots = [pow(xi, a, ell) for a in range(order)]
        r = max(0, 2*n-j)
        for i, lam in enumerate(roots):
            # At y=1/lam the left symbol in {y,1-y^N} has residue y.
            y = pow(lam, -1, ell)
            zeros = [v for v in roots if (1-v*y) % ell == 0]
            assert zeros == [lam] and pow(y, order, ell) == 1
            # Each simple factor contributes the reciprocal of its own lambda.
            assert prod(pow(v, -1, ell) for v in zeros) % ell == y
            assert pow(y, p**r*((ell-1)//order), ell) == 1
            if i == 1 and r:
                assert pow(y, p**(r-1)*((ell-1)//order), ell) != 1
            count += 1
        assert prod(roots) % ell == 1
    return count


if __name__ == "__main__":
    tot = [0, 0, 0]
    for p, j, target in ((5, 3, 3), (5, 4, 2), (7, 3, 3), (11, 3, 2)):
        for ell, xi, c in fibres(p, j, target):
            for t in range(1, j-1):
                result = check(p, j, t, ell, xi, c)
                tot = [a+b for a, b in zip(tot, result)]
                print("p, j, t, ell, grid, coefficient pairs, strict comparisons:",
                      p, j, t, ell, *result)
    print("totals:", *tot)
    print("wild cyclotomic orders and nontrivial actions:", *wild_cyclotomic_orders())
    print("lifted Steinberg tame residues:", lifted_steinberg_residues())

"""Interval certificates for characteristic-zero mixed orbit rows, for all n."""

from math import gcd

from flint import acb, acb_mat, arb, ctx, fmpz_poly, nmod_mat


def poly_tail(nodes, weights, k):
    short = sum(abs(sum(c*z**m for c, z in zip(weights, nodes))) for m in range(1, k+1))
    tail = sum(abs(c)*abs(z)**(k+1)/(1-abs(z)) for c, z in zip(weights, nodes))
    return short+tail


def solve_weights(nodes, vanishing):
    matrix = acb_mat([[z**m for z in nodes] for m in (0, *vanishing)])
    assert abs(matrix.det()) > 0
    solution = matrix.solve(acb_mat([[1]]+[[0] for _ in vanishing]))
    return [solution[j, 0] for j in range(len(nodes))]


def rational_node(j):
    x = fmpz_poly([0, 1])
    p = (x*x-x+1)**3 - j*x*x*(1-x)**2
    roots = p.complex_roots()
    assert len(roots) == 6 and all(m == 1 for _, m in roots)
    small = [z for z, _ in roots if abs(z) < arb(7)/10 and z.imag > 0]
    assert len(small) == 1
    return small[0]


def two_nodes():
    zeta = acb(0, arb.pi()/5).exp()
    z = 1-zeta
    limit = poly_tail([z, z.conjugate()], [arb(1)/2]*2, 60)
    assert limit < arb(909)/1000
    print("tenth root orbit", limit)
    for j, k, numerator in ((-1, 1, 579), (2, 2, 777)):
        z = rational_node(j)
        nodes = [z, z.conjugate()]
        limit = poly_tail(nodes, solve_weights(nodes, [k]), 75)
        assert limit < arb(numerator)/1000
        print("rational invariant", j, limit)


def quartic_and_neighborhood():
    y = acb(3, -arb(3).sqrt())/2
    w = (y-(y*y-4).sqrt())/2
    assert w.imag > 0
    nodes = [w, 1-w, w/(w-1)]
    weights = solve_weights(nodes, [1, 3])
    limit = poly_tail(nodes, weights, 75)
    assert limit < arb(994)/1000
    delta = arb(1)/10000
    shifts = [delta, delta, delta/(abs(1-w)*(abs(1-w)-delta))]
    change = sum(abs(c)*h/(1-abs(z)-h)**2 for c, h, z in zip(weights, shifts, nodes))
    assert all(abs(z)+h < 1 for z, h in zip(nodes, shifts))
    assert limit+change < arb(997)/1000
    others = [1-w, 1/w, 1/(1-w), (w-1)/w, w/(w-1)]
    separation = delta
    for z in others:
        assert abs(w-z) > delta
        separation *= abs(w-z)-delta
    invariant_radius = separation/((abs(w)+delta)*(abs(1-w)+delta))**2
    assert invariant_radius > arb(8)/10000
    print("quartic row, perturbation, invariant radius", limit, change, invariant_radius)


def gaussian_invariants():
    x = fmpz_poly([0, 1])
    denominator = x*x*(1-x)**2
    f_one = (x*x-x+1)**3-denominator
    roots = (f_one**2+denominator**2).complex_roots()
    assert len(roots) == 12 and all(e == 1 for _, e in roots)
    nodes = []
    for z, _ in roots:
        invariant = (z*z-z+1)**3/(z*z*(1-z)**2)
        if invariant.imag > 0 and abs(z) < arb(9)/10:
            nodes.append(z)
    assert len(nodes) == 3
    limit = poly_tail(nodes, solve_weights(nodes, [1, 3]), 75)
    assert limit < arb(954)/1000
    print("invariants 1+i, 1-i", limit)


def rational_one():
    u = rational_node(1)
    r = abs(u)
    alpha, gamma = acb(1, arb(1)/5), acb(-arb(2)/5, -arb(3)/10)
    def a(k):
        return (alpha*u**(k-1)).real
    def c(k):
        return (gamma*u**(k-1)).real
    assert r < arb(656)/1000 and r*r < arb(1)/2
    even_n = abs(alpha)*r*r/(1-r*r)
    assert even_n < arb(78)/100
    discount = (r.log()/10).exp()
    large_b = sum(abs(a(k))*discount**(k-1) for k in range(2, 86))
    large_b += abs(alpha)*(discount*r)**85/(1-discount*r)
    assert large_b < arb(911)/1000
    doubled = sum(abs(a(k)+(c(k//2) if k%2 == 0 else 0)) for k in range(2, 121))
    doubled += (abs(alpha)*r**120 + abs(gamma)*r**60)/(1-r)
    cutoff = (abs(alpha)+abs(gamma))*r**10/(1-r)
    assert doubled < arb(919)/1000 and cutoff < arb(66)/1000 and doubled+cutoff < 1
    print("invariant 1: even n, large b, doubled row, truncation", even_n, large_b, doubled, cutoff)


def rational_one_small_denominators():
    p = 59
    for n, (x, t, rank) in enumerate(((7, 36, 2), (2, 24, 4), (9, 19, 2),
                                      (4, 36, 6), (19, 36, 4), (3, 41, 6),
                                      (4, 19, 4)), 4):
        assert pow(x, n, p)*t%p == 1 and ((t*t-t+1)**3-t*t*(1-t)**2)%p == 0
        orbit = {t, (1-t)%p, pow(t, -1, p), pow(1-t, -1, p),
                 (t-1)*pow(t, -1, p)%p, t*pow(t-1, -1, p)%p}
        assert len(orbit) == 6
        units = [s for s in range(1, n) if gcd(s, n) == 1]
        rows = []
        for b in units:
            for v in orbit | {t*u%p for u in orbit}:
                z = pow(x, b, p)*v%p
                rows.append([pow(z, (j*pow(b, -1, n))%n, p) for j in units])
        assert nmod_mat(rows, p).rank() == rank == len(units)
    print("invariant 1: independent mixed-matrix ranks modulo 59 at n=4..10 verified")


if __name__ == "__main__":
    ctx.prec = 192
    two_nodes()
    quartic_and_neighborhood()
    gaussian_invariants()
    rational_one()
    rational_one_small_denominators()

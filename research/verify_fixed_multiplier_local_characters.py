"""Finite checks for (H157)-(H167). The input points live at different primes."""
from math import gcd, lcm, prod
from sympy import isprime
from verify_moving_root_obstructions import (
    quadratic_arithmetic, quadratic_fibre_trace, valuation,
)

P = 37

# The same d occurs at both primes in a row. Case I uses -2a_{s+2}/a_s
# for a prescribed mod-p direction, not a global p-adic Fermat solution.
ROWS = (
    ((18, 9, 10), (1079, 50777), (20333, 41660), (0, 0, 0), 93239, (27370, 46432)),
    ((1, 0, 2), (52986, 25318), (56423, 88443), (1, 0, 0), 93683, (9432, 75785)),
)


def h157(p, r, z, point, d, wild):
    """Return log_z of the required character lambda_s(r) at depth two."""
    assert isprime(r) and r % p == p-1 and r % 4 == 3
    assert sum(pow(x, p, r) for x in point) % r == 0
    assert (prod(point)*sum(point)*prod(sum(point)-a for a in point)) % r
    mul, inv, power = quadratic_arithmetic(r, -1)
    roots = [power(z, i) for i in range(p)]
    assert len(set(roots)) == p and power(z, p) == (1, 0)
    k = (r*r-1)//p
    row = []
    extra = []
    for s in range(3):
        u, v = point[(s+1) % 3], point[(s+2) % 3]
        factors = {}
        for j in range(1, p):
            x, y = roots[j], roots[-j]
            factor = mul((u+v*x[0], v*x[1]), inv((u+v*y[0], v*y[1])))
            factors[j] = mul(mul(factor, roots[-j*d[s] % p]), ((-1)**wild[s], 0))
        logs = []
        cb = (1, 0)
        for h in range(1, p):
            # (2 - sigma_2)Theta/p has coefficient floor(2h/p).
            if 2*h >= p:
                cb = mul(cb, factors[pow(h, -1, p)])
        extra.append(roots.index(power(cb, k)))
        for c in range(1, p):
            b = (1, 0)
            for h in range(1, p):
                b = mul(b, power(factors[c*pow(h, -1, p) % p], h))
            assert power(b, k) == (1, 0)
            if k % p == 0:
                logs.append(roots.index(power(b, k//p))*pow(2*c, -1, p) % p)
            else:
                # At depth one solve both equations for every possible lambda.
                for u0 in range(p):
                    tau = mul(power(b, pow(p, -1, k)), roots[2*c*u0*pow(k, -1, p) % p])
                    assert power(tau, p) == b and power(tau, k) == roots[2*c*u0 % p]
        if logs:
            row.append(tuple(logs if p==5 else logs[:2]))
    return tuple(row), tuple(extra)


def local_point(y, modulus, r):
    z = pow((-1-pow(y, P, modulus)) % modulus,
            pow(P, -1, modulus//r*(r-1)), modulus)
    return 1, y, z


def root_signs(point, wild, r):
    ans = []
    for a, j in zip(point, wild):
        t = pow(P**j*(sum(point)-a), pow(P, -1, r-1), r)
        R = -a*pow(t, -1, r) % r
        assert P**j*pow(R, P, r)*(sum(point)-a) % r == -pow(a, P, r) % r
        ans.append(pow(R, (r-1)//2, r))
    return ans


def lift_and_check(r, z, a, mu, step, indices):
    """Lift a zero at n=0, then hold the coordinates fixed and move n."""
    prec = 8
    modulus = r**prec
    trace = quadratic_fibre_trace(P, r, -1, z, prec)
    def ev(y, n):
        exponent = P*mu*pow(P, step*n, modulus//r*(r-1)) % (modulus//r*(r-1))
        return trace(local_point(y, modulus, r), exponent)[1]

    assert ev(a, 0) % r == 0
    slope = (ev(a+r, 0)-ev(a, 0))//r % r
    assert slope != 0
    y = a
    for i in range(1, prec):
        y += (-ev(y, 0)//r**i*pow(slope, -1, r) % r)*r**i
        assert ev(y, 0) % r**(i+1) == 0
    vs = [valuation(ev(y, n), r) for n in indices]
    # (H159) in a second test, holding the same coordinates fixed.
    poly = local_point(y, modulus, r)
    x = [-a*pow(sum(poly)-a, -1, modulus) % modulus for a in poly]
    powers = [pow(a, P-1, modulus)*u % modulus for a, u in zip(poly, x)]
    weights = [w*((sum(powers)-w)*pow(2, -1, modulus))**2 % modulus for w in powers]
    coeff = [-(P-1)*(P-2)//3 if pow(u, (r-1)//2, r) == 1 else (-1)**((P-1)//2)*(P-1)
             for u in x]
    product = prod(pow(u, c*w, modulus) for u, c, w in zip(x, coeff, weights)) % modulus
    height = valuation((pow(product, r-1, modulus)-1) % modulus, r)
    assert height <= 3
    for m in range(height, prec-height):
        assert valuation(trace(poly, P*mu*r**m)[1], r) == height+m
    return slope, vs, height


def choose_reference_primes(rr, signs, wild):
    """Match the two quadratic signs on each edge, at distinct q = 1 mod p^2."""
    qs = []
    k = 0
    for s in range(3):
        while True:
            k += 2
            q = k * P**2 + 1
            if not isprime(q) or any((r-1) % q == 0 for r in rr):
                continue
            if wild[0] and pow(P, (q-1)//P, q) != 1:
                continue
            if all(pow(q, (r-1)//2, r) == row[s] for row, r in zip(signs, rr)):
                qs.append(q)
                break
    return tuple(qs)


def main():
    deep = (240943, (12015, 148509), (1, 109622, 233777))
    expected = [
        (((35, 0), (12, 19), (31, 19)), ((14, 9, 19), (25, 28, 6))),
        (((30, 32), (5, 12), (33, 21)), ((15, 30, 18), (18, 25, 13))),
    ]
    for case, (d, aa, bb, wild, r2, z2) in enumerate(ROWS):
        if case == 0:
            assert all(d[(s+1) % 3]*(2-d[s]) % P == 4 for s in range(3))
        deep_logs, extra = h157(P, *deep, d, wild)
        assert deep_logs == expected[case][0] and extra == (29, 9, 11)
        assert all(u != v for u, v in deep_logs)
        rr = (92647, r2)
        zz = ((76519, 6997), z2)
        signs = []
        for i, (r, z) in enumerate(zip(rr, zz)):
            point = (1, aa[i], bb[i])
            assert h157(P, r, z, point, d, wild) == ((), expected[case][1][i])
            signs.append(root_signs(point, wild, r))
        qs = choose_reference_primes(rr, signs, wild)
        step = lcm(*(q-1 for q in qs))
        mu = prod((r-1)//2 for r in rr)
        # The local calculations depend on mu only modulo b_r*r^7.
        # Thus CRT can include any independent set of unit digits at the q's.
        assert gcd(mu * prod(rr), prod(qs)*P) == 1
        common = lcm(*(r-1 for r in rr))
        indices = (common, common*rr[0]*rr[1]**2)
        results = [lift_and_check(r,z,a,mu,step,indices)
                   for r,z,a in zip(rr,zz,aa)]
        print("Case", case+1, "q", qs, "r", rr, "slope, valuations, log height", results)
        assert all(vs == [4, 5+i] and h == 3 for i, (_,vs,h) in enumerate(results))
        print("incompatible deep markings", deep_logs, "additional test", extra)
    small, extra = h157(5, 2699, (2037,263), (1,417,1127), (1,0,2), (1,0,0))
    assert small == ((1,1,1,1),(3,3,3,3),(1,1,1,1)) and extra == (0,0,0)
    print("p=5 all deep markings agree", small)


if __name__ == "__main__":
    main()

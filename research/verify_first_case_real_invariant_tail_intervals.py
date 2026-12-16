"""Integer enclosures for uniform tail-row preconditioners on two real-invariant arcs."""

from fractions import Fraction as F
from math import isqrt


S = 1 << 40
K = 28
LIMIT = 1 << 16


def ceil_norm(a, b):
    n = a*a+b*b
    root = isqrt(n)
    return root+(root*root != n)


def scaled_floor(value):
    return value.numerator*S//value.denominator


def coefficients(parameter, positive):
    if positive:
        a, b = S//2, scaled_floor(parameter)
    else:
        a = scaled_floor(parameter/2)
        y2 = parameter-parameter*parameter/4
        b = isqrt(S*S*y2.numerator//y2.denominator)
    powers = [(S, 0)]
    for _ in range(1, K):
        x, y = powers[-1]
        powers.append(((x*a-y*b+S//2)//S, (x*b+y*a+S//2)//S))
    return powers


def inverse(powers):
    real, imag = [0]*(LIMIT+1), [0]*(LIMIT+1)
    real[1] = S*S
    for d in range(1, LIMIT+1):
        a, b = (real[d]+S//2)//S, (imag[d]+S//2)//S
        if a or b:
            yield d, a, b
            for k in range(2, min(K, LIMIT//d)+1):
                x, y = powers[k-1]
                real[k*d] -= a*x-b*y
                imag[k*d] -= a*y+b*x


def certificate(left, right, positive, forbidden_factor=None, rho=None, damping=F(77, 100)):
    rho = rho or (F(29, 50) if positive else F(8, 15))
    assert 4*rho**3 < 1 and rho < damping**2 and damping < 1
    mid = (left+right)/2
    powers = coefficients(mid, positive)
    ir, ii = powers[1]
    assert (ir*ir+ii*ii)*rho.denominator**2 <= S*S*rho.numerator**2
    delta = (right-left)/2+F(2, S)
    error_per_coefficient = delta/(1-rho)**2+F(2*K, S)+rho**K/(1-rho)
    residual = {}
    norm = 0
    generator = inverse(powers)
    term = next(generator, None)
    previous_bound = F(0)
    for log in range(1, 17):
        D = 1 << log
        while term and term[0] <= D:
            d, a, b = term
            norm += ceil_norm(a, b)
            for k, (x, y) in enumerate(powers, start=1):
                m = k*d
                v, w = residual.get(m, (0, 0))
                residual[m] = (v+a*x-b*y, w+a*y+b*x)
            term = next(generator, None)
        assert residual[1] == (S*S, 0)
        small = large = 0
        for m, (x, y) in residual.items():
            if forbidden_factor is not None and m % forbidden_factor == 0:
                continue
            if 1 < m <= D:
                small += ceil_norm(x, y)
            elif m > D:
                large += ceil_norm(x, y)
        error = F(norm, S)*error_per_coefficient
        raw = F(small+large, S*S)+error
        if raw < 1:
            return D, max(raw, previous_bound)
        # For beta >= 1/(2D), m>D has damping no larger than sqrt(rho).
        damped = F(small, S*S) + damping*F(large, S*S) + error
        if damped >= 1:
            return None
        previous_bound = max(previous_bound, damped)
    return None


def cover(left, right, positive):
    stack = [(left, right)]
    passed = []
    while stack:
        a, b = stack.pop()
        if b-a > F(1, 400):
            result = None
        else:
            result = certificate(a, b, positive)
        if result:
            passed.append((a, b, *result))
        else:
            assert b-a > F(1, 10**7), (a, b)
            mid = (a+b)/2
            stack.extend(((mid, b), (a, mid)))
    assert passed[0][0] == left and passed[-1][1] == right
    assert all(x[1] == y[0] for x, y in zip(passed, passed[1:]))
    return passed


def check_geometric_ranges():
    a, b = F(149, 1000), F(28798, 100000)
    for y, j, relation in ((a, F(519, 100), 1), (b, F(2678, 1000), -1)):
        v = F(1, 4)+y*y
        assert relation*((1-v)**3-j*v*v) > 0
    assert F(1, 4)+b*b < F(29, 50)**2
    c, d = F(2718, 10000), F(28305, 100000)
    assert (1-c)**3 > F(142, 100)*c and (1-d)**3 < F(1302, 1000)*d
    outer_v = F(522, 1000)**2
    assert (1-outer_v)**3 < F(142, 100)*outer_v
    assert (1-outer_v)**3 < F(519, 100)*outer_v**2
    assert (1+2*F(1302, 1000))**2 < 13
    assert c-c*c/4 > F(1, 4) and d < F(8, 15)**2
    assert 4*F(29, 50)**3 < 1 and F(29, 50) < F(77, 100)**2
    return a, b, c, d


def check_quadratic_fibers():
    for trace, norm, prime, expected, square_norm in (
            (2, -1, 17, [7, 12], 497), (3, 1, 11, [5, 9], 421)):
        assert 729-108*trace+16*norm == square_norm
        roots = [j for j in range(prime) if (j*j-trace*j+norm) % prime == 0]
        assert roots == expected
        assert all(all(((z-1)**3-j*z) % prime for z in range(prime)) for j in roots)
    for trace, norm, prime in ((2, -1, 17), (3, 1, 181)):
        js = [j for j in range(prime) if (j*j-trace*j+norm) % prime == 0]
        assert len(js) == 2
        assert all(pow(4*j-27, (prime-1)//2, prime) == 1 for j in js)
        assert all(all(((z-1)**3-j*z) % prime for z in range(prime)) for j in js)
    # Index 0 in each copy of S3 denotes its identity.  The C4 coordinate
    # maps to the block swap by parity in the compositum with Q(zeta_5).
    group1 = [a == 0 or b == 0 for a in range(6) for b in range(6)]
    group1 += [False]*36
    group2 = [c == 0 or (c == 2 and a*b == 0)
              for c in range(4) for a in range(6) for b in range(6)]
    assert F(sum(group1), len(group1)) == F(11, 72)
    assert F(sum(group2), len(group2)) == F(47, 144)
    assert F(sum(x or y for x in group1 for y in group2),
             len(group1)*len(group2)) == F(4451, 10368)
    for a, b, jmin, jmax, primes in (
            (F(30471, 100000), F(30473, 100000), F(241421, 100000), F(241422, 100000), (5,)),
            (F(29169, 100000), F(29171, 100000), F(261803, 100000), F(261804, 100000), (5, 7))):
        trace, norm = (2, -1) if len(primes) == 1 else (3, 1)
        assert jmin > F(trace, 2)
        assert jmin*jmin-trace*jmin+norm < 0 < jmax*jmax-trace*jmax+norm
        lo, hi = F(1, 4)+a*a, F(1, 4)+b*b
        assert (1-lo)**3 > jmax*lo*lo and (1-hi)**3 < jmin*hi*hi
        assert hi < F(59, 100)**2
        for p in primes:
            result = certificate(a, b, True, forbidden_factor=p, rho=F(59, 100))
            assert result
            print(f"Quadratic fiber at y in [{a},{b}], divisor {p}: "
                  f"D={result[0]}, norm upper < {(int(result[1]*10000)+1)}/10000.")


if __name__ == "__main__":
    a, b, c, d = check_geometric_ranges()
    for positive, left, right in ((False, c, d), (True, a, b)):
        pieces = cover(left, right, positive)
        bound = max(row[3] for row in pieces)
        upper = (bound.numerator*10**8+bound.denominator-1)//bound.denominator
        print(f"{'Positive' if positive else 'Negative'} arc: {len(pieces)} intervals, "
              f"max D={max(row[2] for row in pieces)}, norm <= {upper}/100000000", flush=True)
    check_quadratic_fibers()

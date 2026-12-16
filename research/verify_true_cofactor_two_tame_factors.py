"""Exact Newton polygons, resultants, and marked local lifts for the original W."""
from flint import fmpz_poly, nmod_poly
from math import gcd
from sympy import factorint, primerange, primitive_root
from verify_true_cofactor_cusp_corrections import lift_root


def valuation(n, p):
    assert n != 0
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def polynomials(p, base=1):
    t = fmpz_poly([0, 1])
    left, right = (1+t)**p, (1-t)**p
    odd, even, L = left-right, left+right, p**(p-1)
    G = (L+base*odd)**p + (L-base*odd)**p - (L+base*even)**p
    slope = p * (odd*((L+odd)**(p-1)-(L-odd)**(p-1)) - even*(L+even)**(p-1))
    return G, slope


def newton_polygon(poly, p):
    hull = []
    for x, coeff in enumerate(poly):
        if coeff == 0:
            continue
        y = valuation(coeff, p)
        while len(hull) >= 2:
            a, b = hull[-2]
            c, d = hull[-1]
            if (d-b)*(x-c) < (y-d)*(c-a):
                break
            hull.pop()
        hull.append((x, y))
    return hull


def axes(t, p, s, mod):
    m, v = 1+t, 1-t
    left, right = pow(m, p, mod), pow(v, p, mod)
    half = pow(2, -1, mod)
    shift = pow(p, p-1, mod) * pow(s, -1, mod)
    return ((left-right-shift)*half % mod, (right-left-shift)*half % mod,
            (left+right+shift)*half % mod)


def weight_checks(p, q, eta, triple):
    a, b, c = triple
    order = (q-1)//p
    for u, v in ((a, b), (a, c), (b, c)):
        for k in range(2, p-2, 2):
            prod = 1
            for j in range(1, p):
                prod = prod * pow((u+pow(eta, j, q)*v) % q, pow(j, k-1, p), q) % q
            if pow(prod, order, q) != 1:
                return False
    return True


def find_primes(p, require_weights=False):
    G, slope = polynomials(p)
    lifts, excluded = {}, None
    for q in primerange(2*p+1, 160000):
        if q % p != 1 or (q-1) % (p*p) == 0:
            continue
        Q = nmod_poly([int(c % q) for c in G], q)
        if Q.degree() != G.degree():
            continue
        roots = Q.roots()
        if not roots and excluded is None:
            excluded = q
        rho = pow(int(primitive_root(q)), (q-1)//p, q)
        for raw, exponent in roots:
            t = int(raw)
            if exponent != 1 or int(slope(t) % q) == 0:
                continue
            coords = axes(t, p, 1, q)
            if 0 in coords or t in (1, q-1):
                continue
            if require_weights and not weight_checks(p, q, rho, coords):
                continue
            lifts.setdefault((q-1)//p % p, (q, t, rho))
        if excluded is not None and (len(lifts) == p-1 or require_weights and lifts):
            return excluded, lifts
    raise AssertionError((p, excluded, lifts))


def check_lift(p, q, t, eta, w):
    precision = 2*w+3
    modulus = q**precision
    rho = lift_root(1, eta, p, q, precision)
    x = (rho + q**w) % modulus
    s = pow(x, p, modulus)
    def fermat(t0, base):
        return sum(pow(a, p, modulus) for a in axes(t0, p, base, modulus)) % modulus
    diff = (fermat(t+q, s) - fermat(t, s)) // q % q
    assert diff != 0
    for j in range(1, precision):
        error = fermat(t, s)
        assert error % q**j == 0
        t += q**j * (-(error//q**j) * pow(diff, -1, q) % q)
    assert fermat(t, s) == 0
    a, b, c = axes(t, p, s, modulus)
    n = -p * pow(x, -1, modulus) % modulus
    assert (pow(1+t, p, modulus) - a-c) % modulus == 0
    assert (pow(1-t, p, modulus) - b-c) % modulus == 0
    assert (pow(n, p, modulus) - p*(a+b)) % modulus == 0
    assert valuation(fermat(t, 1), q) == w
    norm = sum(pow(x, j, modulus) for j in range(p)) % modulus
    assert valuation(norm, q) == w


def verify_endpoint_rows():
    # These rational slopes test reciprocity independently of global Fermat points.
    for p, y, k in ((5, 11, 1), (5, 6, 1), (7, 29, 1), (5, 13, 1), (7, 3, 1)):
        x = y + p*p*k
        P = sum(x**i*y**(p-1-i) for i in range(p))//p
        factors = factorint(P)
        for coord, sign in ((x, 1), (y, -1)):
            for r in factorint(coord):
                total = 0
                for q, w in factors.items():
                    mark = x * pow(y, -1, q) % q
                    readout = pow(r, (q-1)//p, q)
                    digit = next(i for i in range(p) if pow(mark, i, q) == readout)
                    total += w*digit
                quotient = (pow(r, p-1, p*p)-1)//p
                assert (2*total-sign*quotient) % p == 0


def verify_varying_slopes():
    for p in (5, 7, 11, 13):
        degree = p*(p-1)
        for j in (2, 3, 4):
            for u in range(1, p):
                x = 1 + p**j*u
                G, _ = polynomials(p, x**p)
                assert newton_polygon(G, p) == [
                    (0, 0), ((p-1)**2, p), (degree-2, p+1), (degree, p+j+1)]
                # In Z=(p**j)*T**2, remove the common power of p before reducing.
                entries = []
                for i in range(0, degree+1, 2):
                    c = int(G[i])
                    if c:
                        v = valuation(c, p)
                        entries.append((i//2, v-j*(i//2), (c//p**v) % p))
                least = min(v for _, v, _ in entries)
                terms = [(i, digit) for i, v, digit in entries if v == least]
                assert [i for i, _ in terms] == [degree//2-1, degree//2]
                roots = [a for a in range(1, p)
                         if sum(d*pow(a, i, p) for i, d in terms) % p == 0]
                assert roots == [pow(6*u, -1, p)]


def verify_obstructed_progressions():
    for p, q, u, digit in ((5, 11, 9, 3), (37, 149, 18, 47), (59, 709, 6, 527)):
        x = 1+p**4*u
        assert pow(6*u, (p-1)//2, p) == 1
        assert x % q != 1 and pow(x, p, q*q) == 1+digit*q
        assert all(sum(pow(a, p, q) for a in axes(t, p, 1, q)) % q
                   for t in range(q))
        # The complete marked disk modulo q**3 has half of its exact second
        # layer allowed. Test the square condition without enumerating all x.
        cp = p*(p-1)*(2*p-1)//6
        allowed = sum(pow(cp*pow(a, -1, q), (q-1)//2, q) == 1
                      for a in range(1, q))
        assert allowed == (q-1)//2


def reconstruction_example(p, x):
    j = valuation(x-1, p)
    G, _ = polynomials(p, x**p)
    d = G.degree()//2
    coeff = [int(G[2*i])*p**(j*(d-i)) for i in range(d+1)]
    common = gcd(*coeff)
    F = fmpz_poly([c//common for c in coeff])
    bound_a, bound_b = abs(int(F[0])), abs(int(F[d]))
    N, limit = 1, p
    while limit <= 2*bound_a*bound_b:
        N += 1
        limit *= p
    w = pow(6*((x-1)//p**j), -1, p)
    precision = 1
    derivative = F.derivative()
    while precision < N:
        precision = min(2*precision, N)
        modulus = p**precision
        w = (w-int(F(w))*pow(int(derivative(w)), -1, modulus)) % modulus
    assert F(w) % limit == 0

    # If A/B is a bounded candidate, (Bw-A)/(B*limit) is k/B in lowest
    # terms and |w/limit-k/B| < 1/(2B**2). Enumerate those convergents.
    num, den = w, limit
    k0, k1, b0, b1 = 0, 1, 1, 0
    candidates = []
    while den:
        quotient, rem = divmod(num, den)
        k0, k1 = k1, quotient*k1+k0
        b0, b1 = b1, quotient*b1+b0
        if b1 > bound_b:
            break
        a = b1*w-k1*limit
        if abs(a) <= bound_a and gcd(a, b1) == 1 and a*b1 % p:
            test = sum(int(F[i])*a**i*b1**(d-i) for i in range(d+1))
            candidates.append(test == 0)
        num, den = den, rem
    assert len(candidates) <= 1
    # Cross-check the bounded reconstruction using factorization over Q.
    rational_roots = [(-int(f[0]), int(f[1])) for f, _ in F.factor()[1] if f.degree() == 1]
    unit_roots = [(a, b) for a, b in rational_roots if a*b % p]
    assert bool(unit_roots) == any(candidates)
    return N, len(candidates), len(unit_roots)


if __name__ == '__main__':
    for p in primerange(5, 62):
        G, slope = polynomials(p)
        D = p*(p-1)-2
        assert G.degree() == D and G.leading_coefficient() == (2*p)**p*p*(p-1)*(2*p-1)//6
        assert newton_polygon(G, p) == [(0,0), ((p-1)**2,p), (D,p+1)]
        if p <= 13:
            assert G.gcd(G.derivative()).degree() == G.gcd(slope).degree() == 0
            assert valuation(G.resultant(slope), p) == p*(p+1)*(p-2)
    print('Newton polygons: all primes from 5 through 61; exact resultants through 13.')
    G, _ = polynomials(5)
    reduced = nmod_poly([int(c % 11) for c in G], 11)
    variable = nmod_poly([0, 1], 11)
    assert reduced.degree() == G.degree()
    assert reduced.gcd(reduced.derivative()).is_one()
    assert reduced.gcd(variable**11-variable).is_one()
    verify_endpoint_rows()
    verify_varying_slopes()
    verify_obstructed_progressions()
    print('Bounded reconstruction (precision, candidates, rational unit roots) at x=5626:',
          reconstruction_example(5, 5626))
    print('Varying wild slopes verified; tame obstruction classes at p=5,37,59 verified.')
    print('At p=5 the Frobenius at 11 is unramified and root-free; endpoint reciprocity rows verified.')
    for p in (5, 7, 11):
        excluded, lifts = find_primes(p)
        for q, t, eta in lifts.values():
            for w in (1, p, 2*p):
                check_lift(p, q, t, eta, w)
        print('p, excluded prime, first-layer residues with exact lifts:', p, excluded, sorted(lifts))
    _, examples = find_primes(5, require_weights=True)
    q, t, rho = next(iter(examples.values()))
    check_lift(5, q, t, rho, 1)
    print('All three regular-weight tests at a non-p-multiple external mark:', 5, q, t, rho)

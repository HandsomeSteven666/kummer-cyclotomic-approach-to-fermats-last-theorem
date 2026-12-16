"""Algebraic checks for (H173)-(H184).

The verifications use a direct integral carry formula and actual multivariate
polynomial coefficient tables. They do not certify the external obstruction.
Run python -X utf8 research/verify_two_slot_pade_and_centers.py.
"""
from math import comb, gcd
from random import Random
from flint import nmod_poly, nmod_mpoly_ctx


def pade(l):
    m = (l-1)//2
    T = nmod_poly([0, 1], l)
    L = nmod_poly([0]+[pow(i, -1, l) for i in range(1, l)], l)
    # Compute Q from the unexpanded formula, not the one for Q_j.
    Q = sum((1-T)**j*(comb(m, j)**2 % l) for j in range(m+1))
    P = (Q*L) % (T**(m+1))
    S, err = divmod(P-Q*L, T**l)
    assert not err
    assert (1-T)*(P.derivative()*Q-P*Q.derivative())-Q**2 == -T**(l-1)
    return P, Q, S


def homogeneous(G, x, c, m):
    return sum(int(G[i])*x**(m-i)*c**i for i in range(m+1))


def witt(l):
    m = (l-1)//2
    P, Q, S = pade(l)
    ctx = nmod_mpoly_ctx.get(('x', 'y', 'u', 'v'), l)
    x, y, u, v = ctx.gens()

    def carry(a, b):
        return sum((comb(l, i)//l % l)*a**i*b**(l-i) for i in range(1, l))

    c, w = x+y, u+v-carry(x, y)
    P, Q, S = [homogeneous(g, x, c, m) for g in (P, Q, S)]
    F = (x**l*v-y**l*u)*Q-(x*y)**l*P
    assert F == x**l*Q*w-c**l*Q*u+x**l*c**l*(S-P)

    def shift_y(g):
        return g.derivative(1)-y**(l-1)*g.derivative(3)

    assert shift_y(w) == -c**(l-1)
    D = shift_y(F)
    for g in F, D:
        # Check the individual monomials after all cancellations.
        for a, b, d, e in g.to_dict():
            assert a+b+l*(d+e) <= 2*l+m and d+e <= 1
            assert a >= l or d
            assert b >= l-1 or e
            if l >= 101:
                assert 100*a+99*l*d >= 99*l and 100*b+99*l*e >= 99*l

        # Change coordinates to x,c,u,w and check the third contact.
        H = g.compose(x, y-x, u, v-u+carry(x, y-x))
        for a, b, d, e in H.to_dict():
            assert b >= l-1 or e
            if l >= 101:
                assert 100*b+99*l*e >= 99*l

    # In the normalized chart x=1,u=0, solve the linear equation in v
    # directly and test D at every possible zero of F.
    f0, f1, d0, d1 = (nmod_poly([], l) for _ in range(4))
    for g, a0, a1 in ((F, f0, f1), (D, d0, d1)):
        for (_, j, d, e), coeff in g.to_dict().items():
            if d == 0:
                h = a1 if e else a0
                h[j] = h[j]+int(coeff)
    hits = 0
    for b in range(1, l-1):
        if f1(b):
            t = -f0(b)/f1(b)
            assert d0(b)+d1(b)*t
            hits += 1
        else:
            assert f0(b)
    return hits


def helper(values, base, l, s):
    M = l**s
    red = lambda z: (z-1) % M + 1
    b = list(map(red, values[:3]))
    r = list(map(red, values[3:]))
    i, j = (0, 1) if gcd(M, r[0]) == 1 else (1, 0)
    r[j] += M*((1-r[j])*pow(M, -1, r[i]) % r[i])
    assert gcd(r[i], r[j]) == 1
    a1, a2, a3 = r[i]**100, r[j]**100, r[2]**100
    t, rem = divmod(b[2]*a3-b[i]*a1-b[j]*a2, M)
    assert not rem
    u = t*pow(a1, -1, a2) % a2
    v = (t-u*a1)//a2
    if b[j]+M*v == 0:
        u, v = u+a2, v-a1
    b[i] += M*u
    b[j] += M*v
    assert all(b+r) and max(map(abs, b+r)) <= M**305
    assert b[0]*r[0]**100+b[1]*r[1]**100 == b[2]*r[2]**100

    def digits(n):
        z = []
        while n:
            n, h = divmod(n, base)
            z.append(h)
        return z

    for val, val2 in zip(values, b+r):
        src = digits(val)
        repl = list(map(red, src))
        eval_ = lambda d: sum(v*red(base)**j for j, v in enumerate(d))
        repl[0] += val2-eval_(repl)
        assert eval_(repl) == val2
        assert all((x-y) % M == 0 for x, y in zip(src, repl))


def split(l, J):
    # Coefficients after substituting U=t+delta^l, A=t+v.
    # Keep both truncated directions.  Test (H184) including a product
    # containing a fixed high power and a nonconstant tail.
    ctx = nmod_mpoly_ctx.get(('v', 'd'), l)
    v, d = ctx.gens()
    T = nmod_poly([0, 1], l)
    base = T**2+2*T+3
    P = base**(4*J+3)*(T**3+1)

    def polyval(h, x):
        return sum(int(c)*x**i for i, c in enumerate(h.coeffs()))

    deriv = [nmod_poly([comb(i, j)*int(P[i]) % l
                         for i in range(j, P.degree()+1)], l) for j in range(2*J+1)]
    for j, G in enumerate(deriv):
        assert not G % (base**(4*J+3-j))
    for t in range(l):
        full = polyval(P, t+d**l)
        part = sum(polyval(G, t+v)*(d**l-v)**j for j, G in enumerate(deriv))
        assert all(a > J or b > J*l for a, b in (full-part).to_dict())


def main():
    primes = [l for l in range(3, 128) if all(l % d for d in range(2, int(l**0.5)+1))]
    print("symbolic characteristics", len(primes), "normalized zeros", sum(map(witt, primes)))
    rng = Random(12132026)
    count = 0
    for l in primes:
        for rep in range(8):
            r1 = rng.randrange(1, 10**4)*l
            r2 = rng.randrange(1, 10**4)
            while gcd(r1, r2) > 1:
                r2 += 1
            if rep % 2:
                r1, r2 = r2, r1
            r3 = rng.randrange(1, 10**3)
            b1, b2 = rng.randrange(1, 10**3)*r3**100, rng.randrange(1, 10**3)*r3**100
            b3 = (b1*r1**100+b2*r2**100)//r3**100
            helper([b1, b2, b3, r1, r2, r3], rng.randrange(2, 1000), l, 2+rep % 3)
            count += 1
    print("replacement centers", count)
    for l in (3, 5, 7, 11, 13):
        for J in range(1, 6):
            split(l, J)
    print("ordinary and Witt jet tests", sum((3, 5, 7, 11, 13))*5)


if __name__ == "__main__":
    main()

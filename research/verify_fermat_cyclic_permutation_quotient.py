"""Check torus quotients, cyclic elimination, the order-three weights, and rank counts."""

from itertools import product
from math import isqrt

import sympy as sp


def eisenstein_coordinates(p):
    return next((u, v) for u in range(1, isqrt(p) + 1)
                for v in range(u, isqrt(p) + 1) if u*u + u*v + v*v == p)


def check_fibres(p, u, v, q):
    # Over these fields the torus isogeny is bijective. Check both directions.
    image = set()
    expected = set()
    for x, y in product(range(1, q), repeat=2):
        if (pow(x, p, q) + pow(y, p, q) + 1) % q == 0:
            a = pow(x, u, q) * pow(y, v, q) % q
            b = pow(x, -u-v, q) * pow(y, u, q) % q
            image.add((a*b % q, b))
            assert (pow(a, u, q)*pow(b, -v, q) - pow(x, p, q)) % q == 0
            assert (pow(a, u+v, q)*pow(b, u, q) - pow(y, p, q)) % q == 0
        if (pow(x, u+v, q)*pow(y, u, q) + pow(y, u+v, q) + pow(x, u, q)) % q == 0:
            expected.add((x, y))
    assert image == expected and image
    assert {(y*pow(x, -1, q) % q, pow(x, -1, q)) for x, y in image} == image


def check_polynomial(p, u, v):
    U, V, W = sp.symbols("U V W")
    e = [U+V+W, U*V+V*W+W*U, U*V*W]
    delta = (U-V)*(V-W)*(W-U)
    cyc = U**(u+v)*V**u + V**(u+v)*W**u + W**(u+v)*U**u
    rev = cyc.xreplace({U: V, V: U})
    T, rem = sp.div(cyc-rev, delta, U, V, W)
    assert rem == 0
    S = cyc + rev
    reduced = []
    for polynomial in (S, T):
        expression, remainder, pairs = sp.symmetrize(polynomial, (U, V, W), formal=True)
        assert remainder == 0
        assert sp.expand(expression.subs(dict(zip((k for k, _ in pairs), e))) - polynomial) == 0
        reduced.append(expression)
    if p == 13:
        x, z = sp.symbols("x z")
        substitutions = dict(zip((k for k, _ in pairs), (1, x, z)))
        s, t = [f.subs(substitutions) for f in reduced]
        disc = x*x-4*x**3-4*z-27*z*z+18*x*z
        model = sp.expand((s*s-disc*t*t)/4)
        assert model == sp.expand((13*x*x-16*x+7)*z*z+(-12*x**3+14*x*x-7*x+1)*z+x**5)
        quintic = 1-12*x+52*x*x-104*x**3+104*x**4-52*x**5
        assert sp.factor(sp.discriminant(model, z) - (x-1)**2*quintic) == 0
        assert sp.discriminant(quintic, x) == 2**8 * 13**3


def check_characters(p, u, v):
    h = u*pow(v, -1, p) % p
    assert h != 1 and pow(h, 3, p) == 1
    assert all((a*h-b) % p == 0 for a, b in ((u, -u-v), (v, u), (-u-v, v)))
    assert sum(pow(t, p, p*p) for t in (u, v, -u-v)) % (p*p) == 0
    fixed = [k for k in range(p-1) if pow(h, 1-k, p) == 1]
    weights = [k+1 for k in fixed]
    assert weights == list(range(2, p-1, 3))
    g = (p-1)//2
    upper = [j for j in weights if j > g]
    assert sorted(p-j for j in upper) == [j for j in weights if j <= g]
    assert len(upper) == (p-1)//6
    # Check cancellation in (9) with nontrivial class ranks in both halves.
    a = {j: (7*j*j + j//3) % 5 for j in weights}
    expanded = sum(a.values()) + sum(int(j % 2 == 0)+a[j]-a[p-j] for j in upper)
    assert expanded == (p-1)//12 + 2*sum(a[j] for j in upper)


if __name__ == "__main__":
    primes = [int(p) for p in sp.primerange(13, 2000) if p % 3 == 1]
    for p in primes:
        u, v = eisenstein_coordinates(p)
        check_characters(p, u, v)
    small_primes = [p for p in primes if p <= 217]
    corrections = []
    for p in small_primes:
        high = [j for j in range(2, p-1, 3) if j > (p-1)//2]
        irregular = [k for k in range(2, p-1, 2) if sp.numer(sp.bernoulli(k)) % p == 0]
        corrections.extend((p, k, (1-k) % (p-1)) for k in irregular if (1-k) % (p-1) in high)
    assert len(small_primes) == 21 and corrections == [(157, 62, 95)]
    for p in (13, 19, 37, 67, 103):
        u, v = eisenstein_coordinates(p)
        check_polynomial(p, u, v)
        for q in (5, 11, 17, 23, 41):
            check_fibres(p, u, v, q)
        # Reconstruct shallow indices independently for each small exponent.
        irregular = [k for k in range(2, p-1, 2) if sp.numer(sp.bernoulli(k)) % p == 0]
        high = [j for j in range(2, p-1, 3) if j > (p-1)//2]
        # Here the class-rank interpretation uses the cited finite class-group result.
        bound = (p-1)//12 + 2*sum((1-k) % (p-1) in high for k in irregular)
        print(p, (u, v), irregular, bound)
        assert bound == {13: 1, 19: 1, 37: 3, 67: 5, 103: 8}[p]
    print(f"Checked {len(primes)} weight decompositions, 5 models and 25 finite-field images.")

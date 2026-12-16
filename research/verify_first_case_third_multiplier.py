"""Middle-third tests and the golden sextic local unit."""

from collections import Counter

from flint import fmpz_mod_poly_ctx, nmod_poly
from sympy import primerange


def middle_roots(p):
    lo, hi = p // 3 + 1, (2*p) // 3
    poly = nmod_poly([pow(j, -1, p) for j in range(lo, hi + 1)], p)
    x = nmod_poly([0, 1], p)
    rational = poly.gcd(x.pow_mod(p, poly) - x)
    return {int(r) for r, _ in rational.roots()}


def markers(r, p):
    s = (-1-r) % p
    return {-pow(a, e, p)*pow(b, f, p) % p
            for a, b in [(r, s), (s, r)] for e in (-1, 1) for f in (-3, 3)}


def survivors(p, roots):
    x = nmod_poly([0, 1], p)
    possible = set()
    for w in roots:
        for residue, _ in (x**4 + x**3 - w).roots():
            r = int(residue)
            if r not in (0, p-1) and markers(r, p) <= roots:
                possible.add(r)
    return possible


def test_blocks(p, x, y):
    inv = [0] + [pow(i, -1, p) for i in range(1,p)]
    t = x * pow(y, 3, p) % p
    h = [sum(pow(t, a, p)*inv[a] for a in range(1,p) if 3*a//p == j) % p
         for j in range(3)]
    for changed in [False, True]:
        u, v = (-x, -y) if changed else (x, y)
        direct = sum(pow(u, a, p)*pow(v, 3*a % p, p)*inv[a] for a in range(1,p))
        assert direct % p == sum(pow(v, -j, p)*h[j] for j in range(3)) % p
    # In F_p[Y]/(Y^3-t), compare 3L(Y) and sum Y^(-jp) h_j(t).
    left = [0,0,0]
    right = [0,0,0]
    for b in range(1,p):
        left[b%3] += 3*pow(t, b//3, p)*inv[b]
    for j in range(3):
        q, rem = divmod(-j*p,3)
        right[rem] += pow(t, q, p)*h[j]
    assert all((s-v) % p == 0 for s, v in zip(left, right))


def sextic(p):
    ctx = fmpz_mod_poly_ctx(p*p)
    x = ctx.gen()
    f = (1-x)**6-3*(1-x)**3+1
    n = p**(3 if p%3==1 else 2) - 1
    result = x.pow_mod(n, f) - 1
    assert all(int(v) % p == 0 for v in result.coeffs())
    return [int(result[i]) // p for i in range(6)]


if __name__ == "__main__":
    counts = Counter()
    exceptions = {}
    for prime in primerange(7, 15000):
        p = int(prime)
        roots = middle_roots(p)
        possible = survivors(p, roots)
        counts["primes"] += 1
        counts["no nontrivial pair"] += not bool(roots - {1,p-1})
        counts["no eight-marker tuple"] += not bool(possible)
        if possible:
            exceptions[p] = sorted(possible)
        if p<100:
            assert possible == {r for r in range(1,p-1) if markers(r,p) <= roots}
            for x in range(1,min(p,12)):
                for y in range(1,min(p,12)):
                    test_blocks(p,x,y)
    print(dict(counts), "exceptions", exceptions, flush=True)
    assert counts == {"primes": 1751, "no nontrivial pair": 1126,
                      "no eight-marker tuple": 1750}
    assert exceptions == {17: [8]}
    for p in (16843, 2124679):
        roots = middle_roots(p)
        assert roots == {1}
        print(p, "nonzero middle roots", sorted(roots), "survivors", sorted(survivors(p,roots)))
    p = 2**89-1
    ll = 4
    for j in range(87):
        ll = (ll*ll-2) % p
    assert ll == 0
    digits = sextic(p)
    assert digits[0] == 71908083801696651313980080
    print("Golden sextic digits:", digits, flush=True)

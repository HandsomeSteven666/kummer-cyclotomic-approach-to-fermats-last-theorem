"""Finite checks for the ordinary class-group obstruction at a colliding axis."""
from itertools import combinations
from math import gcd, lcm
from sympy import factorint, isprime, primerange, primitive_root


def legendre(x, p):
    v = pow(x % p, (p - 1) // 2, p)
    return -1 if v == p - 1 else v


def valuation(n, p):
    assert n
    order = 0
    while n % p == 0:
        order += 1
        n //= p
    return order, n


def rank_f2(rows):
    basis = {}
    for row in rows:
        while row:
            pivot = row.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = row
                break
            row ^= basis[pivot]
    return len(basis)


def paley_ranks():
    count = 0
    for p in primerange(5, 521):
        n = (p-1)//2
        rows = []
        mixed_rows = []
        for i in range(p):
            bits = [legendre(-1 if i == j else 2*(i-j), p) == -1 for j in range(p)]
            rows.append(sum(int(b) << j for j, b in enumerate(bits)))
            mixed_rows.append(sum(int(b ^ (legendre(2, p) == 1 and j < n and i != j)) << j
                                  for j, b in enumerate(bits)))
        assert rank_f2(rows) == (n if legendre(2, p) == 1 else p-1)
        assert rank_f2(mixed_rows) == p-1
        count += 1
    return count


def wild_p_root(target, p, digits, initial):
    """Lift an actual local p-th power unit from an approximation modulo p."""
    x = initial % p
    assert (target - pow(x, p, p*p)) % (p*p) == 0
    for k in range(1, digits):
        step = p ** k
        modulus = step * p * p
        error = (target - pow(x, p, modulus)) % modulus
        assert error % (step*p) == 0
        digit = (error//(step*p)) * pow(pow(x, p-1, p), -1, p) % p
        x += digit * step
    return x


def tame_symbol(a, b, p):
    i, u = valuation(a, p)
    j, v = valuation(b, p)
    return legendre(-1, p) ** (i*j) * legendre(u, p) ** j * legendre(v, p) ** i


def wild_signs():
    count = 0
    signs = set()
    for p in (1093, 3511):
        digits = 15
        mod = p ** digits
        alpha = wild_p_root(2, p, digits, 2)
        for e in (1, 2, 3):
            for v in (1, 3):
                u = v + p**e
                s = wild_p_root(-pow(u, p, mod*p)-pow(v, p, mod*p), p, digits, -2*v)
                B = (s*s-alpha*alpha*u*v) % mod
                i, unit = valuation(B, p)
                assert i == 2*e+1 and legendre(unit, p) == 1
                for k in (0, 1, 2, 11, 89, ((alpha-2)//p) % p):
                    m = 2+k*p
                    A = (pow(m, p, mod)-2) % mod
                    n, reduced = valuation(A, p)
                    t, residue = valuation(alpha-m, p)
                    assert t + 1 == n
                    symbol = legendre((-1)**n*reduced, p)
                    assert symbol == tame_symbol(B, alpha-m, p)
                    signs.add(symbol)
                    count += 1
    assert signs == {-1, 1}
    return count


def lift_simple(x, target, p, q, mod):
    """Lift x^p = target modulo a power of q, with q distinct from p."""
    for _ in range(mod.bit_length()):
        x = (x - (pow(x, p, mod)-target)*pow(p*pow(x, p-1, mod), -1, mod)) % mod
        if pow(x, p, mod) == target % mod:
            return x
    raise AssertionError("simple root did not lift")


def marked_roots():
    checked = 0
    for p in (11, 13, 17):
        for q in primerange(3, 101):
            if q == p:
                continue
            for m in range(1, q):
                if pow(m, p, q) != 2:
                    continue
                mod = q**7
                root = lift_simple(m, 2, p, q, mod)
                for e in (1, 2):
                    u = 1 + q**e
                    s = lift_simple(-m, -pow(u, p, mod)-1, p, q, mod)
                    value = (s*s-root*root*u) % mod
                    order, unit = valuation(value, q)
                    assert order == 2*e and legendre(unit, q) == legendre(p, q)
                    checked += 1
    return checked


def character_sums():
    checked = 0
    for p, q in [(5,31),(7,43),(11,331),(13,53),(1231,86171),(1609,228479)]:
        assert isprime(p) and isprime(q) and (q-1) % p == 0
        d = (q-1)//p
        if p > 100:
            assert q % 3 == 2 and 9*q < (p-3)**2 and pow(2,d,q) == 1
        g = pow(int(primitive_root(q)), d, q)
        roots = [pow(g,i,q) for i in range(p)]
        assert len(set(roots)) == p
        readouts = {t:[legendre(1-t*x,q) for x in roots] for t in range(1,8)}
        for k in (1,2,3):
            for values in combinations(readouts,k):
                total = 0
                for i in range(p):
                    sign = 1
                    for t in values:
                        sign *= readouts[t][i]
                    total += sign
                assert max(d*abs(total)-1,0)**2 <= (k*d-1)**2*q
                lead = 1
                for t in values:
                    lead *= -t
                assert (d*total+1+legendre(lead,q))**2 <= (k*d-2)**2*q
                if k*k*q < (p-k)**2:
                    assert abs(total) < p-k
                checked += 1
    return checked


def prime_norm_sieves():
    # Entries are residues mod q-1 for the two possible signs (p/q).
    expected = {
        3: ({1},set()), 5: ({1,3},{3}), 7: ({5},set()),
        11: ({3,7,9},{7,9}), 13: (set(),set()),
        17: ({5,7,9,11,13,15},{5,11,13}), 19: ({11,13,17},{11,17}),
        31: ({7,17,19,29},{7,17}), 41: ({7,11,27,31},{11,31}),
        43: ({25,37,41},{37,41}), 127: ({11,23,125},{11,23}),
    }
    checked = 0
    for q, goal in expected.items():
        for sign, classes in zip((-1,1),goal):
            excluded = set()
            for e in range(1,q-1):
                if gcd(e,q-1) != 1:
                    continue
                inverse = pow(e,-1,q-1)
                def read(a,b,c):
                    z = (4*b*c*pow(a,-2,q))%q
                    return sign if z == 1 else legendre(1-pow(z,inverse,q),q)
                accepted = [t for t in range(1,q-1) if
                            all(read(*axis) == 1 for axis in
                                ((1,t,-1-t),(t,1,-1-t),(-1-t,1,t)))]
                if not accepted:
                    excluded.add(e)
                checked += q-2
            assert excluded == classes, (q,sign,excluded)
    return checked


def mersenne_support():
    known = {3:{7},5:{31},7:{127},11:{23},23:{47},29:{1103}}
    for r, support in known.items():
        factors = factorint(2**r-1)
        assert all(isprime(q) and pow(2,r,q)==1 and q%(2*r)==1 for q in factors)
        assert {q for q, mult in factors.items() if q%8==7 and mult%2} == support
    D = lcm(*(q*(q-1) for q in [7,31,127]))
    p = 9*D-1
    assert D==2480310 and p==22322789 and isprime(p)
    assert all(pow(q,p-1,p*p)!=1 for q in [7,31,127])
    return len(known)


if __name__ == "__main__":
    print("Untwisted and interval-twisted circulants:", paley_ranks())
    print("Wild norm digits tested against local Hilbert symbols:", wild_signs())
    print("Reference norms at a marked double zero:", marked_roots())
    print("Subgroup character sums bounded:", character_sums())
    print("Projective slopes in principal-prime tests:", prime_norm_sieves())
    print("Mersenne support factorizations:", mersenne_support())

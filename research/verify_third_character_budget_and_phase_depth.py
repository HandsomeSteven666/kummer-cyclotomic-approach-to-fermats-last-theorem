"""Exact character norms, tame ideal-depth tests, and three-edge moment counts."""

from argparse import ArgumentParser
from math import gcd

from flint import fmpz_poly, nmod_poly
from sympy import divisors, primerange, primitive_root


def order_at_p(value, p):
    if value == 0:
        raise ValueError("Character sum vanished in characteristic zero")
    depth = 0
    while value % p == 0:
        value //= p
        depth += 1
    return depth


def verify_prime(p):
    h, m = (p - 1) // 2, p // 3
    g = int(primitive_root(p))
    log = {pow(g, j, p): j for j in range(p - 1)}
    coefficients = [0] * h
    for a in range(1, m + 1):
        coefficients[log[a] % h] += 1
    assert max(coefficients) == 1
    character_polynomial = fmpz_poly(coefficients)
    total = abs(int(fmpz_poly([1] * h).resultant(character_polynomial)))
    budget = order_at_p(total, p)
    assert total**2 * (h - 1)**(h - 1) <= (m*(h - m))**(h - 1)
    modulus = p**(budget + 1)
    teich = [pow(a, p**budget, modulus) for a in range(1, m + 1)]
    lengths = {}
    for n in range(2, p - 2, 2):
        residue = sum(pow(a, -n, modulus) for a in teich) % modulus
        assert residue
        lengths[n] = order_at_p(residue, p)
    assert sum(lengths.values()) == budget

    nonzero_low_orbit_budgets = []
    for d in divisors(h):
        if d == 1:
            continue
        norm = abs(int(fmpz_poly.cyclotomic(d).resultant(character_polynomial)))
        orbit = [n for n in lengths if (p-1)//gcd(p-1, n) == d]
        used = sum(lengths[n] for n in orbit)
        assert len(orbit) >= 1 and used < len(orbit)
        assert order_at_p(norm, p) == used
        if d in (3, 4, 6):
            assert len(orbit) == 2 and used <= 1
            if used:
                nonzero_low_orbit_budgets.append((p, d, used))

    x = nmod_poly([0, 1], p)
    phi = x*x + x + 1
    local = x
    allowed = {t for t in range(1, p-1) if (t*t + t + 1) % p}
    edges = {t: (t, -pow(1+t, -1, p) % p, -(1+t)*pow(t, -1, p) % p)
             for t in allowed}
    k = p // 8
    visible = dict.fromkeys(allowed, 0)
    candidates = {depth: set(allowed) for depth in (1, 2, 3)}
    for n in range(1, p - 2):
        if n % 2 == 0:
            assert local.degree() == 2*n-1 and not local(0) and not local(-1)
            roots = {t for t in allowed if not local(t)}
            three_roots = {t for t in roots if all(z in roots for z in edges[t])}
            if n <= 2*k:
                for t in allowed - three_roots:
                    visible[t] += 1
            for depth in candidates:
                if lengths[n] < depth:
                    candidates[depth].intersection_update(three_roots)
        local = x*(phi*local.derivative() - n*phi.derivative()*local)
    assert sum(k-r for r in visible.values()) <= k*(2*k-1)
    for depth, points in candidates.items():
        assert len(points) <= 4*(budget//depth)+1
    return budget, nonzero_low_orbit_budgets


def main():
    args = ArgumentParser()
    args.add_argument("--limit", type=int, default=353)
    limit = args.parse_args().limit
    checked = positive = 0
    low = []
    for p in primerange(59, limit+1):
        budget, nonzero = verify_prime(p)
        checked += 1
        positive += budget > 0
        low.extend(nonzero)
    print(f"Checked {checked} primes from 59 through {limit}.")
    print(f"Positive full budgets: {positive}. Nonzero quadratic-field orbits: {low}")


if __name__ == "__main__":
    main()

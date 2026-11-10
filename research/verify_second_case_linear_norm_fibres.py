"""Verify the linear-window norm bounds and their finite certificates."""

import json
from math import gcd
from pathlib import Path

from flint import fmpz_mod_poly_ctx, fq_default_ctx, fq_default_poly_ctx
from sympy import divisors, isprime, mobius, n_order

from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_projected_prime_descent import circular_symbols
from verify_second_case_sparse_dilation_seed import relative_sum


ROOT = Path(__file__).resolve().parent
CASES = (
    (175963, 48679, [158722], 47, 394, [(1, 1)]),
    (356263, 3727, [266622], 478, 191, [(1, 21), (2, 1)]),
)


def check_mobius_fibres():
    p, ell = 79, 23
    d = (ell*ell+ell+1)//p
    e = (ell-1)*d
    field = fq_default_ctx(ell, 3, var="w")
    polynomials = fq_default_poly_ctx(field)
    V = polynomials([0, 1])
    generator = field.gen()
    xi, c_root = generator**e, generator**((ell**3-1)//d)
    if xi == 1 or c_root == 1:
        candidates = (generator+j for j in range(1, ell))
        generator = next(u for u in candidates if u**e != 1 and u**((ell**3-1)//d) != 1)
        xi, c_root = generator**e, generator**((ell**3-1)//d)
    assert xi != 1 and xi**p == 1 and c_root != 1 and c_root**d == 1
    roots = [xi**i for i in range(p)]
    nonzero_count = matched = 0
    for T in roots[1:]:
        phases = [T**(ell**j) for j in range(3)]
        values = [(T-x)/(1-T*x) for x in roots if x not in (T, T**(-1))]
        for i in range(1, d):
            c = c_root**i
            assert c**ell != c
            numerator, denominator = polynomials([1]), polynomials([1])
            for t, multiplier in zip(phases, (field(1), c, c**(ell+1)), strict=True):
                numerator *= polynomials([t])-V*multiplier
                denominator *= polynomials([1])-V*(multiplier*t)
            eliminant = numerator-denominator
            assert eliminant and eliminant.degree() <= 3
            actual = [v for v in values if v**(ell-1) == c]
            assert len(actual) <= eliminant.degree()
            assert all(eliminant(v) == 0 for v in actual)
            nonzero_count += 1
            matched += len(actual)
    assert nonzero_count == 468 and matched == 24
    return {"p": p, "ell": ell, "nonbase_eliminants": nonzero_count, "norm_points": matched}


def check_proper_subfields():
    p, ell, f = 757, 3, 9
    assert isprime(p) and int(n_order(ell, p)) == f
    d = (ell**f-1)//((ell-1)*p)
    assert d % p and (ell**f-1) % ((ell-1)*p) == 0
    intersections = {int(h): gcd(d, ell**int(h)-1) for h in divisors(f)}
    for h, g in intersections.items():
        if h < f:
            assert (ell-1)*g == (ell**h-1)*gcd(f//h, ell-1)
    full_degree = sum(int(mobius(f//h))*g for h, g in intersections.items())
    cost = (ell-1)*sum(g for h, g in intersections.items() if h < f)
    seed, keep = 2*cost+full_degree*f*2**(f-1)+2, cost+full_degree*f
    assert full_degree == 0 and seed == 58 and keep == 28
    assert seed < p and keep < p-2
    return {"p": p, "ell": ell, "f": f, "d": d, "subfield_intersections": intersections,
            "full_degree_values": full_degree, "seed_point_bound": seed, "retention_point_bound": keep}


def detection(p, ell, e, index):
    coefficients, root = [4, 1, 0, 1], [32711, 48361, 42894]
    modulus = fmpz_mod_poly_ctx(ell)(coefficients)
    assert modulus.is_irreducible() and (index-1) % 3 == 0
    field = fq_default_ctx(modulus=modulus, var="w")
    xi = field(root)
    assert xi != 1 and xi**p == 1
    roots = [xi**i for i in range(p)]
    logs = {x: i for i, x in enumerate(roots)}
    values = circular_symbols(p, roots, lambda x: logs[x**e])
    digit = sum(pow(i, -index, p)*values[i] for i in range(1, (p+1)//2)) % p
    assert digit == 94891
    return {"index": index, "modulus_ascending": coefficients, "root_ascending": root,
            "symbol_digit": digit, "relative_sum_mod_p_cubed": relative_sum(p, index)}


def has_short_relation(p, index, budget):
    weights = [pow(b, p-index, p) for b in range(budget+1)]

    def search(b, remaining, residue, nonempty):
        if b > remaining:
            return nonempty and residue == 0
        limit = remaining//b
        return any(search(b+1, remaining-abs(c)*b, (residue+c*weights[b]) % p, nonempty or c != 0)
                   for c in range(-limit, limit+1))

    return search(1, budget, 0, False)


def main():
    cases = []
    for p, ell, indices, n, m, terms in CASES:
        assert isprime(p) and isprime(ell) and int(n_order(ell, p)) == 3
        assert bernoulli_indices(p) == indices
        visible = [index for index in indices if index % 3 == 0]
        assert len({b for b, _ in terms}) == len(terms)
        assert all(1 <= b < p and c and b*c % ell for b, c in terms)
        assert all(sum(c*pow(b, p-index, p) for b, c in terms) % p == 0 for index in visible)
        assert (m-n*ell) % p == 0 and n % p and n*m % ell
        d = (ell*ell+ell+1)//p
        g = gcd(d, ell-1)
        e = (ell-1)*d
        assert d % p and g in (1, 3)
        B, A = sum(abs(c)*b for b, c in terms), sum(c*b for b, c in terms)
        M, W = B+abs(A), abs(n)+abs(m)
        assert W == min(j+abs((j*ell+p//2) % p-p//2) for j in range(1, p//2+1))
        delta = (g*(ell-1)*n*A+p//2) % p-p//2
        seed = g*B*W+abs(delta)+3*(d-g)*M**2+2*M-2
        keep = g*B*W+3*(d-g)*B**2+2*B-2
        assert seed < p and keep < p-2*len(terms) <= d*B*W
        previous_budget = (p-3)//(d*W)
        assert previous_budget == 0 or len(visible) == 1 and not has_short_relation(p, visible[0], previous_budget)
        row = {"p": p, "ell": ell, "irregular_indices": indices, "visible_odd_indices": visible,
               "relation": terms, "n": n, "m": m, "d": d, "g": g, "B": B, "M": M, "W": W,
               "delta": delta, "seed_point_bound": seed, "retention_point_bound": keep,
               "previous_retention_degree_bound": d*B*W, "previous_weight_budget": previous_budget}
        if p == 175963:
            row["detection"] = detection(p, ell, e, indices[0])
        cases.append(row)
        print(f"p={p}, ell={ell}: seed point bound {seed}, retention point bound {keep}.")
    result = {"mobius_check": check_mobius_fibres(), "proper_subfield_check": check_proper_subfields(),
              "cases": cases}
    (ROOT/"second_case_linear_norm_fibres_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n"
    )


if __name__ == "__main__":
    main()

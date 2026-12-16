"""Verify the first-case three-symbol sieve in finite fields of characteristic q."""

from functools import lru_cache

from flint import nmod_poly
from sympy import n_order

from verify_four_cyclotomic_cofactors_at_each_root_layer import auxiliary_symbol


def wild_candidates(p):
    return {t for t in range(2, p)
            if (pow(t, p, p*p) + pow(1-t, p, p*p) - 1) % (p*p) == 0}


def orbit(t, w, modulus):
    return {t, w, pow(t, -1, modulus), pow(w, -1, modulus),
            -t*pow(w, -1, modulus) % modulus, -w*pow(t, -1, modulus) % modulus}


def residue_character(p, q):
    assert q != p and q % p != 1
    f = int(n_order(q, p))
    exponent = (q**f-1)//p
    delta = exponent % p
    assert delta
    modulus = nmod_poly([1]*p, q).factor()[1][0][0]
    assert modulus.degree() == f
    eta = nmod_poly([0, 1], q) % modulus
    roots = [nmod_poly([1], q)]
    for _ in range(1, p):
        roots.append(roots[-1]*eta % modulus)
    logarithm = {tuple(z): i for i, z in enumerate(roots)}
    unused = set(range(1, p))
    reps = []
    while unused:
        u = min(unused)
        reps.append((u, pow(u, -1, p)))
        unused.difference_update(u*pow(q, j, p) % p for j in range(f))

    @lru_cache(maxsize=None)
    def character(t):
        if t == q-1:
            return 0
        tinv = pow(t, -1, q)
        if tinv < t:
            return -character(tinv) % p
        total = sum(h*logarithm[tuple((t-roots[u]).pow_mod(exponent, modulus))]
                    for u, h in reps)
        return (-delta-2*f*total) % p
    return delta, character


def candidates(p, q, wild_only=False, direct=False):
    delta, character = residue_character(p, q)
    if direct:
        character = lru_cache(maxsize=None)(lambda t: auxiliary_symbol(p, q, t)[1])
    wild = wild_candidates(p) if wild_only else None
    power = pow(p, -1, q-1) if q > 2 else 1
    remaining = set(range(2, q))
    accepted = set()
    while remaining:
        t = min(remaining)
        w = pow((1-pow(t, p, q)) % q, power, q)
        assert w not in (0, 1)
        remaining.difference_update({t} if direct else orbit(t, w, q))
        k = character(t)
        if (k+delta) % p == 0:
            continue
        T = (k-delta)*pow(k+delta, -1, p) % p
        if T in (0, 1) or wild_only and T not in wild:
            continue
        if character(w) != delta*(2-T)*pow(T, -1, p) % p:
            continue
        if character(-t*pow(w, -1, q) % q) == delta*(1-2*T) % p:
            accepted.update({T} if direct else orbit(T, (1-T) % p, p))
    return accepted


if __name__ == "__main__":
    targets = {(19, 11): {2, 10, 18}, (19, 43): {8, 12},
               (59, 503): {4, 15, 21, 39, 45, 56},
               (59, 1823): {5, 12, 16, 44, 48, 55},
               (79, 103): {5, 16, 21, 59, 64, 75}, (79, 181): {24, 56},
               (79, 3559): {12, 33, 37, 43, 47, 68}}
    assert wild_candidates(19) == {8, 12}
    assert wild_candidates(59) == targets[59, 503] | targets[59, 1823]
    assert targets[59, 503].isdisjoint(targets[59, 1823])
    assert wild_candidates(79) == targets[79, 181] | targets[79, 3559]
    assert targets[79, 181].isdisjoint(targets[79, 3559])
    for (p, q), expected in targets.items():
        assert candidates(p, q) == expected
        assert candidates(p, q, direct=True) == expected
        print(f"p={p}, q={q}, S={sorted(expected)}, W intersect S={sorted(expected & wild_candidates(p))}")

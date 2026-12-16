"""Exact prime-power layer intersections for the three Fermat axes."""

from itertools import permutations
from math import prod

from sympy import Symbol, cyclotomic_poly, factorint, isprime, primerange, primitive_root, resultant


def second_layer_candidates(p):
    x = Symbol("x")
    phi = cyclotomic_poly(p, x)
    seen = set()
    candidates = set()
    records = []
    for k in range(1, p - 1):
        if k in seen:
            continue
        triple = (1, k, -1 - k)
        seen.update(b * pow(a, -1, p) % p for a, b, _ in permutations(triple))
        defect = 3 - x - x**k - x**((-1 - k) % p)
        norm = abs(int(resultant(phi, defect, x)))
        factors = factorint(norm)
        assert prod(int(q)**e for q, e in factors.items()) == norm
        assert all(q < 2**64 and isprime(q) for q in factors)
        candidates.update(int(q) for q in factors if q % (p*p) == 1)
        records.append((k, norm, sorted(factors.items())))
    assert seen == set(range(1, p - 1))
    return candidates, records


def first_case_linear_sums(p, q):
    root = pow(int(primitive_root(q)), (q - 1) // p, q)
    roots = {pow(root, k, q) for k in range(p)}
    triples = set()
    for u in roots - {1}:
        for v in roots - {1}:
            w = pow(u * v, -1, q)
            if (u + v + w - 3) % q == 0:
                triples.add(tuple(sorted((u, v, w))))
    valid = {}
    # q <= 2,157,313 in the two examples. Index exactly the preimages asked for.
    for u, v, w in sorted(triples):
        denom = pow(u - 1, -1, q)
        targets = [(n - 1)*denom % q for n in (v, w)]
        preimages = {target: [] for target in targets}
        for a in range(1, q):
            target = pow(a, p, q)
            if target in preimages:
                preimages[target].append(a)
        assert all(len(items) == p for items in preimages.values())
        admissible = []
        for b in preimages[targets[0]]:
            for c in preimages[targets[1]]:
                assert (1 + pow(b, p, q) + pow(c, p, q)) % q == 0
                readings = {pow(s, (q-1)//p, q) for s in (1+b, 1+c, b+c)}
                if len(readings) == 1 and 0 not in readings:
                    admissible.append((b, c))
        valid[u, v, w] = admissible
    return valid


def check_orbit_count_and_wild_units():
    for p in primerange(5, 301):
        residues = set(range(1, p - 1))
        orbit_count = 0
        while residues:
            k = next(iter(residues))
            orbit = {b * pow(a, -1, p) % p
                     for a, b, _ in permutations((1, k, -1-k))}
            residues.difference_update(orbit)
            orbit_count += 1
        assert orbit_count == (p + 1 + 4*(p % 3 == 1)) // 6
        assert 3*orbit_count <= p
        for a, b in ((p, 1), (1, p), (1+p, 1), (2, 1), (-1, 2)):
            mod = p*p
            phi = p*(p-1)
            v = (pow(a, p, mod) - pow(b, p, mod)) % mod
            c = (1 + (p-1)*pow(v, phi, mod)) % mod
            factor = sum(pow(a, phi-p*k, mod)*pow(b, p*k, mod)
                         for k in range(p)) % mod
            assert (c*factor) % p == 0 and (c*factor) % mod != 0


if __name__ == "__main__":
    check_orbit_count_and_wild_units()
    for p in (53, 59):
        candidates, records = second_layer_candidates(p)
        print("p =", p, "representatives =", [k for k, _, _ in records],
              "candidate primes =", sorted(candidates))
        assert candidates == ({2157313} if p == 53 else {20887})
        q = next(iter(candidates))
        solutions = first_case_linear_sums(p, q)
        print("unordered residue triples and normalized solutions:", solutions)
        assert solutions == ({(806243, 1606496, 1901890): [(1497662, 55497)]}
                             if p == 53 else {(3981, 4497, 12412): []})

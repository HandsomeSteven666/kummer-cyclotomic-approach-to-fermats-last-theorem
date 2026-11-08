"""Exact resultants and subgroup checks for the first-case entropy obstruction."""

import hashlib
import json
from itertools import combinations
from math import comb, isqrt, prod
from pathlib import Path

from flint import fmpz_poly
from sympy import Poly, cancel, cyclotomic_poly, factorint, fraction, resultant, symbols


ROOT = Path(__file__).resolve().parent
X = symbols("X")


def orbit(v):
    return (v, 1-v, 1/v, 1/(1-v), 1-1/v, 1-1/(1-v))


def rational_functions():
    seeds = (X, -X, X-1, (1-X)/X, X**2, (1-X)**2, ((1-X)/X)**2, (1+X)/(2-X))
    family = [cancel(f) for seed in seeds for f in orbit(seed)]
    assert len(set(family)) == 48
    records = []
    contents = set()
    for f in family:
        a, b = fraction(f)
        records.append([list(map(int, Poly(a, X).all_coeffs())),
                        list(map(int, Poly(b, X).all_coeffs()))])
    for f, g in combinations(family, 2):
        a, b = fraction(f)
        c, d = fraction(g)
        difference = Poly(a*d-b*c, X)
        assert not difference.is_zero and difference.degree() <= 4
        contents.add(abs(int(difference.content())))
    assert contents == {1, 2, 3}
    return records


def reduced_resultant(d):
    f = Poly(X**d-1, X)
    if d % 6 == 0:
        f = f.exquo(Poly(cyclotomic_poly(6, X), X))
    value = abs(int(resultant(f.as_expr(), (1-X)**d-1, X)))
    left = fmpz_poly([-1, *([0]*(d-1)), 1])
    if d % 6 == 0:
        left, remainder = divmod(left, fmpz_poly([1, -1, 1]))
        assert remainder == 0
    right = fmpz_poly([0, *((-1)**k*comb(d, k) for k in range(1, d+1))])
    assert abs(int(left.resultant(right))) == value
    return value


def certified_factorization(n):
    factors = {int(q): int(e) for q, e in factorint(n, limit=100000).items()}
    assert prod(q**e for q, e in factors.items()) == n
    for q in factors:
        assert q >= 2 and all(q % i for i in range(2, isqrt(q)+1))
    return factors


def subgroup(p, d):
    assert (p-1) % d == 0
    factors = certified_factorization(d)
    exponent = (p-1)//d
    for base in range(2, p):
        g = pow(base, exponent, p)
        if all(pow(g, d//q, p) != 1 for q in factors):
            break
    else:
        raise AssertionError((p, d))
    group = {pow(g, k, p) for k in range(d)}
    assert len(group) == d
    lifts = {a: pow(a, p, p*p) for a in group}
    return group, lifts


def modular_orbit(v, p):
    a = pow(v, -1, p)
    b = pow((1-v) % p, -1, p)
    return {x % p for x in (v, 1-v, a, b, 1-a, 1-b)}


def profile(d):
    W = reduced_resultant(d)
    factors = certified_factorization(W)
    special = certified_factorization(3**d-1) if d % 6 == 0 else {}
    primes = sorted({p for fs in (factors, special) for p, e in fs.items()
                     if e >= 2 and (p-1) % d == 0 and p >= 5})
    reports = []
    for p in primes:
        group, lifts = subgroup(p, d)
        p2 = p*p
        unsigned = []
        signed = []
        for v in sorted(group - {1}):
            w = (1-v) % p
            if w not in group or (lifts[v]+lifts[w]-1) % p2:
                continue
            unsigned.append(v)
            for u in modular_orbit(v, p):
                assert u in group
                target = (1+u) % p
                if target != 0 and (target not in group or (lifts[target]-1-lifts[u]) % p2):
                    break
            else:
                signed.append(v)
        reduced = [v for v in unsigned if (v*v-v+1) % p]
        simple = [v for v in group - {1}
                  if (1-v) % p in group and (v*v-v+1) % p]
        assert factors.get(p, 0) >= len(simple)+len(reduced)
        assert not signed
        reports.append({"p": p, "unsigned": unsigned, "signed": signed})
    return {"d": d, "reduced_resultant": str(W), "factors": factors, "special_factors": special,
            "candidate_prime_profiles": reports}


def main():
    family = rational_functions()
    profiles = [profile(d) for d in range(2, 61, 2)]
    inputs = ("FIRST_CASE_TEICH_SUBGROUP_RESULTANT.md", "first_case_teich_subgroup_checks.py",
              "FIRST_CASE_CARRY_EQUIVALENCE.md")
    report = {
        "scope": "All primes for the bounded subgroup orders, not all subgroup orders.",
        "generic_rational_functions": family, "subgroup_order_bound": 60, "profiles": profiles,
        "full_FLT_proved": False,
        "input_sha256": {n: hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in inputs},
    }
    (ROOT/"first_case_teich_subgroup_checks.json").write_text(
        json.dumps(report, separators=(",", ":"))+"\n", encoding="utf-8"
    )
    prime_profiles = [x for item in profiles for x in item["candidate_prime_profiles"]]
    print(json.dumps({
        "order_count": len(profiles), "candidate_prime_profiles": len(prime_profiles),
        "largest_candidate_prime": max(x["p"] for x in prime_profiles),
        "unsigned_parameters": sum(len(x["unsigned"]) for x in prime_profiles),
        "signed_parameters": sum(len(x["signed"]) for x in prime_profiles),
    }))


if __name__ == "__main__":
    main()

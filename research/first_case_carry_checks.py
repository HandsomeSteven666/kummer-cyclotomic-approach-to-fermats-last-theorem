"""Check finite-field and mod-p² carry identities by direct sums."""

import hashlib
import json
from pathlib import Path

from sympy import bernoulli, primerange


ROOT = Path(__file__).resolve().parent


def logs(p, v):
    inverses = [pow(a, -1, p) for a in range(1, p)]
    powers = [pow(v, a, p) for a in range(1, p)]
    return [sum(w*pow(i, m, p) for w, i in zip(powers, inverses)) % p
            for m in range(p-1)]


def check(p):
    modulus = p*p
    M = p-1
    integers = range(1, p)
    teich = {a: pow(a, p, modulus) for a in integers}
    quotients = {a: (teich[a]-a)//p*pow(a, -1, p) % p for a in integers}
    bernoulli_values = {}
    for k in range(2, p-2, 2):
        value = bernoulli(k)/k
        bernoulli_values[k] = int(value.p)*pow(int(value.q), -1, p) % p
    moments = [
        sum(a*pow(teich[a], -m, modulus) for a in integers) % modulus
        for m in range(M)
    ]
    assert moments[0] == p*M//2 and moments[1] % p == M
    for m in range(2, M):
        assert moments[m] == (p*bernoulli_values[p-m] if m % 2 else 0)

    value_cases = 0
    pair_solutions = []
    all_logs = {v: logs(p, v) for v in range(2, p)}
    for v, L in all_logs.items():
        assert L[0] == 0
        C = {
            c: sum(pow(v, a+c*a % p, p)*pow(a, -1, p) for a in integers) % p
            for c in integers
        }
        S = {
            r: sum((r*b % p)*pow(teich[v], b, modulus)*pow(b, -1, modulus)
                   for b in integers) % modulus
            for r in integers
        }
        assert S[1] == 0 and S[M] == p*L[1] and all(not (x % p) for x in S.values())
        for r in integers:
            reconstruction = (1-r)*pow(2, -1, p)*L[1] + sum(
                (r-pow(r, 1-k, p))*value*L[k] for k, value in bernoulli_values.items()
            )
            assert S[r]//p == reconstruction % p
        for r in range(2, p):
            c = (pow(r, -1, p)-1) % p
            assert (r*C[c]-v*L[1]-(v-1)*(S[r]-S[r-1])//p) % p == 0
        for m in range(M):
            assert sum(pow(c, -m, p)*C[c] for c in integers) % p == L[m]*L[(1-m) % M] % p
            U = sum(pow(teich[v], b, modulus)*pow(teich[b], m, modulus)*pow(b, -1, modulus)
                    for b in integers) % modulus
            assert sum(pow(teich[r], -m, modulus)*S[r] for r in integers) % modulus == moments[m]*U % modulus
        Q = sum(quotients[b]*pow(v, b, p) for b in integers) % p
        assert (Q + pow(2, -1, p)*L[1] - sum(b*L[k] for k, b in bernoulli_values.items())) % p == 0
        weighted = all(b*L[k] % p == 0 for k, b in bernoulli_values.items())
        assert (not any(C.values())) == (v == M or (L[1] == 0 and weighted))
        orbit = {v, 1-v, pow(v, -1, p), pow(1-v, -1, p),
                 1-pow(v, -1, p), 1-pow(1-v, -1, p)}
        orbit = {x % p for x in orbit}
        assert all(all(b*all_logs[w][k] % p == 0 for k, b in bernoulli_values.items()) for w in orbit) == (
            all(all(all_logs[w][m]*all_logs[w][p-m] % p == 0 for m in range(2, p-1))
                for w in orbit)
        )
        if not any(C.values()):
            pair_solutions.append(v)
        value_cases += 1
    return {"p": p, "values_checked": value_cases, "single_point_solutions": pair_solutions}


def exceptional_orbit(p):
    q2 = (pow(2, p-1, p*p)-1)//p
    q3 = (pow(3, p-1, p*p)-1)//p
    v = p-2
    value = sum(pow(v, a, p)*pow(a, -1, p) for a in range(1, p)) % p
    assert q2 == 0 and q3 != 0 and value == (-3*q3) % p != 0
    return {"p": p, "q2": q2, "q3": q3, "L1_minus_two": value}


def main():
    profiles = [check(int(p)) for p in primerange(5, 102)]
    exceptional = [exceptional_orbit(p) for p in (1093, 3511)]
    inputs = (
        "FIRST_CASE_CARRY_EQUIVALENCE.md", "first_case_carry_checks.py",
        "FIRST_CASE_LOCAL_GLOBAL_PAIRING.md", "TRILOG_DEPENDENCY_AUDIT.md",
    )
    report = {
        "scope": "Finite verification of identities; no unbounded FLT claim.",
        "prime_profiles": profiles, "two_previous_L2_orbits": exceptional,
        "full_FLT_proved": False,
        "input_sha256": {n: hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in inputs},
    }
    (ROOT/"first_case_carry_checks.json").write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({"primes": len(profiles), "values_checked": sum(x["values_checked"] for x in profiles),
                      "two_previous_L2_orbits": exceptional}))


if __name__ == "__main__":
    main()

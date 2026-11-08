"""Finite polylogarithm certificates; explicit scope, no FLT black box."""
from pathlib import Path
from math import isqrt
import json


def prime(p):
    return p >= 2 and all(p % a for a in range(2, isqrt(p)+1))


def coefficients(p, weight):
    return [0]+[pow(pow(j, -1, p), weight, p) for j in range(1, p)]


def evaluate(coeff, value, p):
    total = 0
    for c in reversed(coeff):
        total = (total*value+c) % p
    return total


def orbit(v, p):
    a = pow(v, -1, p)
    b = pow((1-v) % p, -1, p)
    return {v, (1-v) % p, a, b, (1-a) % p, (1-b) % p}


def cumulant(n, p):
    # Independent polynomial recurrence kappa_(n+1)=t(1-t) kappa_n'.
    c = [0, 1]
    for _ in range(1, n):
        d = [0]*(len(c)+1)
        for k in range(1, len(c)):
            d[k] = (d[k]+k*c[k]) % p
            d[k+1] = (d[k+1]-k*c[k]) % p
        c = d
    return c


def case(p):
    assert prime(p)
    coeff2, coeff4 = coefficients(p, 2), coefficients(p, 4)
    roots2 = {v for v in range(2, p) if evaluate(coeff2, v, p) == 0}
    full2 = sorted(v for v in roots2 if orbit(v, p) <= roots2)
    full24 = sorted(v for v in full2 if all(evaluate(coeff4, w, p) == 0
                                           for w in orbit(v, p)))
    # Direct sum cross-check at roots and their orbit members, independently of Horner.
    for v in roots2 | {2}:
        for s, coeff in [(2, coeff2), (4, coeff4)]:
            direct = sum(pow(v, j, p)*pow(j, -s, p) for j in range(1, p)) % p
            assert direct == evaluate(coeff, v, p)
    inv_cubes = sum(pow(a, -(p-2), p) for a in range((p+1)//2, p)) % p
    assert inv_cubes == pow(8, -1, p)
    eigen4 = sum(pow(a, -(p-4), p) for a in range((p+1)//2, p)) % p
    assert eigen4 == -pow(64, -1, p) % p
    # Verify the cumulant/polylog bridge for every permitted parameter for p=37.
    bridge = 0
    if p == 37:
        for k in range(1, (p-1)//2):
            n = p-2*k
            c = cumulant(n, p)
            poly = coefficients(p, 2*k)
            for t in range(2, p):
                v = -t*pow((1-t) % p, -1, p) % p
                assert evaluate(c, t, p) == -(1-t)*evaluate(poly, v, p) % p
                bridge += 1
    return {"p": p, "prime_verified": True, "Li2_roots_excluding_0_1": sorted(roots2),
            "Li2_full_orbit_candidates": full2, "Li2_Li4_full_orbit_candidates": full24,
            "orbit_of_2": sorted(orbit(2, p)),
            "values_on_orbit_of_2": [
                {"v": w, "Li2": evaluate(coeff2, w, p), "Li4": evaluate(coeff4, w, p)}
                for w in sorted(orbit(2, p))],
            "eigen_p_minus_2": inv_cubes, "eigen_p_minus_4": eigen4,
            "cumulant_bridge_equalities_checked": bridge}


if __name__ == "__main__":
    result = {"scope": "Finite arithmetic certificates, not a theorem for all primes.",
              "cases": [case(p) for p in [37, 1093]]}
    target = Path(__file__).resolve().parent / "polylog_certificates.json"
    target.write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print(json.dumps(result, indent=2))

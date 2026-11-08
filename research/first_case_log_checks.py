"""Certificates for explicit annihilator eigenvalues and truncated logarithms."""
from math import factorial, isqrt
from pathlib import Path
import json


def is_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def mul(a, b, p):
    result = [0] * len(a)
    for i, x in enumerate(a):
        for j, y in enumerate(b[:len(a)-i]):
            result[i+j] = (result[i+j] + x*y) % p
    return result


def inverse(a, p):
    result = [pow(a[0], -1, p)] + [0] * (len(a)-1)
    for n in range(1, len(a)):
        result[n] = -sum(a[k]*result[n-k] for k in range(1, n+1))*result[0] % p
    return result


def log_one(a, p):
    assert a[0] == 1
    v = a[:]
    v[0] = 0
    power = [1] + [0] * (len(a)-1)
    result = [0] * len(a)
    for j in range(1, len(a)):
        power = mul(power, v, p)
        coefficient = (1 if j % 2 else -1) * pow(j, -1, p)
        result = [(x+coefficient*y) % p for x, y in zip(result, power)]
    return result


def log_ratio(p, t, degree):
    e = [pow(factorial(j), -1, p) for j in range(degree+1)]
    a = [1] + [t*x % p for x in e[1:]]
    b = [x if j % 2 == 0 else -x % p for j, x in enumerate(a)]
    return log_one(mul(a, inverse(b, p), p), p)


def kappa3(t, p):
    return t*(1-t)*(1-2*t) % p


def kappa5(t, p):
    return t*(1-t)*(1-2*t)*(1-12*t+12*t*t) % p


def eigenvalues(p):
    assert is_prime(p)
    values = {3: 0, 5: 0}
    for a in range((p+1)//2, p):
        inv = pow(a, -1, p)
        for n in values:
            values[n] = (values[n]+pow(inv, n, p)) % p
    return {"p": p, "prime_verified_by_trial_division": True,
            "b": 2, "chi3": values[3], "chi5": values[5]}


if __name__ == "__main__":
    checks = []
    for p in [5, 7, 11, 37, 59, 67]:
        degree = min(5, p-2)
        for t in range(2, p):
            actual = log_ratio(p, t, degree)
            predicted = [0] * (degree+1)
            predicted[1] = 2*t % p
            predicted[3] = kappa3(t, p)*pow(3, -1, p) % p
            if degree >= 5:
                predicted[5] = kappa5(t, p)*pow(60, -1, p) % p
            assert actual == predicted, (p, t, actual, predicted)
        roots3 = [t for t in range(2, p) if kappa3(t, p) == 0]
        orbit_roots3 = [t for t in roots3 if kappa3(pow(t, -1, p), p) == 0]
        assert not orbit_roots3
        row = {"p": p, "direct_log_expansions_checked": p-2,
               "degree": degree, "kappa3_roots_excluding_0_1": roots3,
               "kappa3_common_roots_with_inversion": orbit_roots3}
        if degree >= 5:
            roots5 = [t for t in range(2, p) if kappa5(t, p) == 0]
            row["kappa5_common_roots_with_inversion"] = [
                t for t in roots5 if kappa5(pow(t, -1, p), p) == 0]
            assert not row["kappa5_common_roots_with_inversion"]
        checks.append(row)
    result = {"scope": "Finite checks supporting, not replacing, the general proof.",
              "eigenvalues": [eigenvalues(p) for p in [37, 59, 67, 16843]],
              "truncated_log_checks": checks}
    target = Path(__file__).resolve().parent / "first_case_log_certificates.json"
    target.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))

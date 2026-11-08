"""Exact transforms for depth two and finite real circular-unit index certificates."""

import argparse
import hashlib
import json
from math import isqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parent


def primes_through(bound):
    sieve = bytearray(b"\1") * (bound + 1)
    sieve[:2] = b"\0\0"
    for p in range(2, isqrt(bound) + 1):
        if sieve[p]:
            sieve[p*p::p] = b"\0" * ((bound-p*p)//p+1)
    return [p for p, flag in enumerate(sieve) if flag]


def is_prime(n):
    if n < 2 or n % 2 == 0:
        return n == 2
    return all(n % d for d in range(3, isqrt(n)+1, 2))


def primitive_root(p):
    order = p-1
    factors = []
    residual = order
    for d in range(2, isqrt(order)+1):
        if residual % d == 0:
            factors.append(d)
            while residual % d == 0:
                residual //= d
    if residual > 1:
        factors.append(residual)
    return next(g for g in range(2, p) if all(pow(g, order//q, p) != 1 for q in factors))


def transform(values, root, modulus):
    """Return sum_j values[j] * root**(j*r) for r=0,...,h-1."""
    h = len(values)
    width = ((h*(modulus-1)**2).bit_length()+7)//8
    chirp = [1] * (2*h-1)
    inverse = [1] * h
    step = inv_step = 1
    inverse_root = pow(root, -1, modulus)
    for j in range(1, len(chirp)):
        chirp[j] = chirp[j-1]*step % modulus
        step = step*root % modulus
        if j < h:
            inverse[j] = inverse[j-1]*inv_step % modulus
            inv_step = inv_step*inverse_root % modulus
    left = int.from_bytes(b"".join((values[j]*inverse[j] % modulus).to_bytes(width, "little")
                                  for j in range(h-1, -1, -1)), "little")
    right = int.from_bytes(b"".join(x.to_bytes(width, "little") for x in chirp), "little")
    product = (left*right).to_bytes((3*h-2)*width, "little")
    return [int.from_bytes(product[(h-1+r)*width:(h+r)*width], "little")*inverse[r] % modulus
            for r in range(h)]


def representatives(p, g):
    a = 1
    for _ in range((p-1)//2):
        yield min(a, p-a)
        a = a*g % p


def depth(p, g):
    modulus = p*p
    denominator = pow(p-1, -1, modulus)

    def weight(a):
        q = (pow(a, p-1, p*modulus)-1)//p
        return (q + p*((p-1)//2)*q*q)*denominator % modulus

    values = [(weight(a)+weight(p-a)) % modulus for a in representatives(p, g)]
    result = transform(values, pow(g, 2*p, modulus), modulus)
    result[1] = (result[1]-p*pow(6, -1, modulus)) % modulus
    return result


def residue_profile(p, g, ell, z):
    h = (p-1)//2
    log = {}
    power = 1
    for k in range(p):
        log[power] = k
        power = power*z % ell
    assert power == 1 and len(log) == p
    exponent = (ell-1)//p
    phase_step = pow(z, -(p+1)//2, ell)
    denominator = pow(1-z, -1, ell)
    phase, power = 1, z
    symbols = [0]
    for _ in range(h):
        unit = phase*(1-power)*denominator % ell
        symbols.append(log[pow(unit, exponent, ell)])
        phase = phase*phase_step % ell
        power = power*z % ell
    values = [symbols[a] for a in representatives(p, g)]
    return transform(values, pow(g, -2, p), p)


def plus_probes(p, g):
    missing = set(range(1, (p-1)//2))
    probes = []
    for exponent in range(2, 201, 2):
        ell = exponent*p+1
        if not is_prime(ell):
            continue
        z = next(z for b in range(2, ell) if (z := pow(b, exponent, ell)) != 1)
        profile = residue_profile(p, g, ell, z)
        covered = {r for r in missing if profile[r]}
        if covered:
            probes.append({"ell": ell, "z": z, "covered_count": len(covered)})
            missing -= covered
        if not missing:
            break
    return probes, sorted(2*r for r in missing)


def check_direct(p, values):
    modulus = p**4
    for r in range(1, len(values)):
        k = 2*r
        total = sum(pow(a, k*p, modulus) for a in range(1, p)) % modulus
        assert total % (p*p) == 0
        direct = total//(p*p)*pow(k, -1, p*p)
        if k == 2:
            direct -= p*pow(6, -1, p*p)
        assert (direct-values[r]) % (p*p) == 0
    return len(values)-1


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--bound", type=int, default=10000)
    args = parser.parse_args()
    profiles = []
    checked_characters = direct_characters = 0
    for p in primes_through(args.bound):
        if p < 5:
            continue
        g = primitive_root(p)
        values = depth(p, g)
        checked_characters += len(values)-1
        if p <= 157:
            direct_characters += check_direct(p, values)
        irregular = [2*r for r in range(1, len(values)) if values[r] % p == 0]
        if not irregular:
            continue
        probes, missing = plus_probes(p, g)
        profiles.append({
            "p": p, "g": g, "irregular": irregular,
            "depth_residues": [values[k//2] for k in irregular],
            "deep": [k for k in irregular if values[k//2] == 0],
            "plus_probes": probes, "plus_missing": missing,
        })
    report = {
        "bound": args.bound, "primes": len(primes_through(args.bound))-2,
        "checked_characters": checked_characters, "direct_characters": direct_characters,
        "irregular_primes": len(profiles),
        "deep_exceptions": [x["p"] for x in profiles if x["deep"]],
        "plus_exceptions": [x["p"] for x in profiles if x["plus_missing"]],
        "profiles": profiles, "full_FLT_proved": False,
        "input_sha256": {
            name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
            for name in ("teichmuller_depth_scan.py", "BERNOULLI_DEPTH_BRIDGE.md",
                         "FERMAT157_RECONSTRUCTION.md")
        },
    }
    (ROOT/"teichmuller_depth_scan.json").write_text(
        json.dumps(report, indent=2)+"\n", encoding="utf-8"
    )
    print(json.dumps({k: v for k, v in report.items() if k not in ("profiles", "input_sha256")}))


if __name__ == "__main__":
    main()

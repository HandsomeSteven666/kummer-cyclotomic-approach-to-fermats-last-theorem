"""Replay the classical quotient screen and check local root-depth examples."""

import hashlib
import json
from itertools import product
from math import isqrt
from pathlib import Path

from sympy import sieve


ROOT = Path(__file__).resolve().parent
BOUND = 10_000_000


def prime_flags(bound):
    flags = bytearray(b"\1")*(bound+1)
    flags[:2] = b"\0\0"
    for d in range(2, isqrt(bound)+1):
        if flags[d]:
            flags[d*d::d] = b"\0"*((bound-d*d)//d+1)
    return flags


def quotient_screen():
    flags = prime_flags(BOUND)
    primes = [p for p in range(5, BOUND+1, 2) if flags[p]]
    independent = [int(p) for p in sieve.primerange(5, BOUND+1)]
    assert primes == independent
    base2 = [p for p in primes if pow(2, p-1, p*p) == 1]
    base4 = [p for p in independent if pow(4, p-1, p*p) == 1]
    assert base2 == base4 == [1093, 3511]
    q3 = {p: (pow(3, p-1, p*p)-1)//p for p in base2}
    assert q3 == {1093: 312, 3511: 7}
    return {"bound": BOUND, "primes": len(primes), "base_2": base2, "base_3_quotients": q3}


def local_models():
    count = 0
    p, precision = 7, 11
    modulus = p**precision
    omega = lambda n: pow(n % p, p**(precision-1), modulus)
    a, b, c = [omega(n) for n in (3, 5, 6)]
    assert (a+b+c) % modulus == 0
    for r in range(1, 5):
        for u, v in product(range(p), repeat=2):
            x, y = (a+u*p**(r+1)) % modulus, (b+v*p**(r+1)) % modulus
            target = (-pow(x, p, modulus)-pow(y, p, modulus)) % modulus
            z = c
            for digit in range(r+1, precision-1):
                step = p**digit
                z = next(z+d*step for d in range(p) if
                         pow(z+d*step, p, p**(digit+2)) == target % p**(digit+2))
            assert pow(z, p, modulus) == target
            for value in (x+y, y+z, z+x):
                assert (value-omega(value)) % p**(r+1) == 0
            assert ((1-p)*(a+b+c)+p*(x+y+z)) % p**min(2*r+3, precision) == 0
            count += 1
    return count


def main():
    screen = quotient_screen()
    models = local_models()
    inputs = ("FIRST_CASE_FOURTH_TEICH_LIFT.md", "first_case_fourth_teich_checks.py",
              "FIRST_CASE_THIRD_TEICH_LIFT.md", "FIRST_CASE_LOCAL_GLOBAL_PAIRING.md",
              "SPECTRAL_POSITION_OBSTRUCTION.md")
    report = {
        "scope": "Bounded first case and finite precision local models.",
        "screen": screen, "local_models": models, "full_FLT_proved": False,
        "input_sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                         for name in inputs},
    }
    (ROOT/"first_case_fourth_teich_checks.json").write_text(
        json.dumps(report, indent=2)+"\n", encoding="utf-8"
    )
    print(json.dumps({"screen": screen, "local_models": models}))


if __name__ == "__main__":
    main()

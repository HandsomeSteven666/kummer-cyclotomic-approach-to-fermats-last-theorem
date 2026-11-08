"""Independently replay the arithmetic used in the bounded cyclotomic proof."""

import hashlib
import json
import shutil
import subprocess
import tempfile
from pathlib import Path

from flint import nmod_poly
from sympy import factorint, isprime, primerange


ROOT = Path(__file__).resolve().parent


def shallow_indices(p):
    # Invert (exp(X)-1)/X over F_p; compare only through degree p-3.
    inv_factorials = [1]
    factorial = 1
    for j in range(2, p-1):
        factorial = factorial*j % p
        inv_factorials.append(pow(factorial, -1, p))
    bernoulli = nmod_poly(inv_factorials, p).inverse_series_trunc(p-2)
    return [k for k in range(2, p-2, 2) if not bernoulli[k]]


def verify_depth(p, indices, residues):
    modulus = p**4
    for k, expected in zip(indices, residues, strict=True):
        s = sum(pow(a, k*p, modulus) for a in range(1, p)) % modulus
        assert s % (p*p) == 0
        assert s//(p*p)*pow(k, -1, p*p) % (p*p) == expected != 0


def verify_plus(p, profile):
    h, g = (p-1)//2, profile["g"]
    assert all(pow(g, (p-1)//q, p) != 1 for q in factorint(p-1))
    common = nmod_poly([1]*h, p)
    for probe in profile["plus_probes"]:
        ell, z = probe["ell"], probe["z"]
        assert isprime(ell) and ell % p == 1 and z != 1 and pow(z, p, ell) == 1
        z_powers = {pow(z, k, ell): k for k in range(p)}
        assert len(z_powers) == p
        power = (ell-1)//p
        denominator = pow(1-z, -1, ell)
        row = []
        for j in range(h):
            residue = pow(g, j, p)
            a = min(residue, p-residue)
            unit = pow(z, (1-a)*((p+1)//2), ell)*(1-pow(z, a, ell))*denominator % ell
            row.append(z_powers[pow(unit, power, ell)])
        previous_degree = common.degree()
        common = common.gcd(nmod_poly(row, p))
        assert previous_degree-common.degree() == probe["covered_count"]
    assert common.degree() == 0


def verify_first_case(bound, primes):
    compiler = shutil.which("g++")
    assert compiler is not None
    with tempfile.TemporaryDirectory(prefix="first-case-") as directory:
        executable = Path(directory)/"polylog.exe"
        output = Path(directory)/"result.json"
        subprocess.run([compiler, "-std=c++17", "-O3", str(ROOT/"polylog_orbit_search.cpp"),
                        "-o", str(executable)], check=True)
        subprocess.run([str(executable), str(bound), str(output)], check=True)
        report = json.loads(output.read_text(encoding="utf-8"))
    assert report["prime_count"] == sum(p >= 7 for p in primes)
    assert report["parameter_count"] == sum(p-2 for p in primes if p >= 7)
    assert report["Li2_Li4_orbit_count"] == 0
    return report


def main():
    result = json.loads((ROOT/"teichmuller_depth_scan.json").read_text(encoding="utf-8"))
    assert not result["deep_exceptions"] and not result["plus_exceptions"]
    for name, expected in result["input_sha256"].items():
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest() == expected
    primes = [int(p) for p in primerange(5, result["bound"]+1)]
    assert len(primes) == result["primes"]
    profiles = {x["p"]: x for x in result["profiles"]}
    assert len(profiles) == result["irregular_primes"]
    checked = set()
    for p in primes:
        shallow = shallow_indices(p)
        if not shallow:
            assert p not in profiles
            continue
        profile = profiles[p]
        assert profile["irregular"] == shallow
        assert not profile["deep"] and not profile["plus_missing"]
        verify_depth(p, shallow, profile["depth_residues"])
        verify_plus(p, profile)
        checked.add(p)
    assert checked == set(profiles)
    first_case = verify_first_case(result["bound"], primes)
    sources = (
        "teichmuller_depth_scan.py", "teichmuller_depth_scan.json", "verify_teichmuller_depth_scan.py",
        "polylog_orbit_search.cpp", "POLYLOG_FUNCTIONAL_REDUCTION.md",
        "BERNOULLI_DEPTH_BRIDGE.md", "SECOND_CASE_PAIR_COLLISION.md",
    )
    report = {
        "prime_bound": result["bound"], "independent_shallow_profiles": len(primes),
        "direct_irregular_depth_checks": sum(len(x["irregular"]) for x in profiles.values()),
        "independent_plus_certificates": len(checked), "first_case": first_case,
        "full_FLT_proved": False,
        "input_sha256": {n: hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in sources},
    }
    (ROOT/"teichmuller_depth_verification.json").write_text(
        json.dumps(report, indent=2)+"\n", encoding="utf-8"
    )
    print(json.dumps({k: v for k, v in report.items() if k != "input_sha256"}))


if __name__ == "__main__":
    main()

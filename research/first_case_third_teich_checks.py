"""Replay the harmonic screen and audit third-digit Teichmüller lifts."""

import hashlib
import json
import shutil
import subprocess
import tempfile
from pathlib import Path

from sympy import primerange


ROOT = Path(__file__).resolve().parent
BOUND = 100000


def teich_profile(p):
    p2, p3 = p*p, p**3
    lifts = [pow(a, p*p, p3) for a in range(p)]
    for a in range(1, p):
        shallow = pow(a, p, p2)
        error = (pow(shallow, p-1, p3)-1) % p3
        assert error % p2 == 0
        assert (shallow+a*error) % p3 == lifts[a]
    mod2, mod3 = [], []
    for v in range(2, p):
        defect = (lifts[v]+lifts[(1-v) % p]-1) % p3
        if defect % p2 == 0:
            mod2.append(v)
        if defect == 0:
            mod3.append(v)
    sixth = [v for v in mod3 if (v*v-v+1) % p == 0]
    q3 = (pow(3, p-1, p2)-1)//p
    return {"p": p, "mod_p2_roots": mod2, "mod_p3_roots": mod3,
            "sixth_roots": sixth, "q_p_3": q3}


def run_harmonic():
    compiler = shutil.which("g++")
    assert compiler is not None
    with tempfile.TemporaryDirectory(prefix="harmonic-first-") as folder:
        program = Path(folder)/"harmonic.exe"
        subprocess.run([compiler, "-std=c++17", "-O3", str(ROOT/"first_case_harmonic_screen.cpp"),
                        "-o", str(program)], check=True)
        lines = subprocess.check_output([str(program), str(BOUND)], text=True).splitlines()
    primes = [int(p) for p in primerange(5, BOUND+1)]
    assert lines[-2] == f"tested {len(primes)}"
    assert lines[-1] == f"pairs {sum((p-1)//2 for p in primes)}"
    survivors = [int(line.split()[1]) for line in lines[:-2]]
    assert survivors == [16843]
    for p in survivors:
        assert sum(pow(a, -2, p*p) for a in range(1, p)) % (p*p) == 0
    return {"bound": BOUND, "primes": len(primes),
            "pairs": sum((p-1)//2 for p in primes), "survivors": survivors}


def main():
    screen = run_harmonic()
    profiles = [teich_profile(p) for p in (7, 59, 79, 83, 1093, 3511, *screen["survivors"])]
    assert profiles[1]["mod_p2_roots"] and not profiles[1]["mod_p3_roots"]
    final = profiles[-1]
    assert final["mod_p3_roots"] == final["sixth_roots"] == [6423, 10421]
    assert final["q_p_3"] == 9972
    inputs = ("FIRST_CASE_THIRD_TEICH_LIFT.md", "first_case_third_teich_checks.py",
              "first_case_harmonic_screen.cpp", "FIRST_CASE_CARRY_EQUIVALENCE.md",
              "FIRST_CASE_TEICH_SUBGROUP_RESULTANT.md", "TRILOG_DEPENDENCY_AUDIT.md")
    report = {
        "scope": "Bounded first case only, with separate general local equivalence.",
        "harmonic_screen": screen, "lift_profiles": profiles,
        "input_sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                         for name in inputs},
        "full_FLT_proved": False,
    }
    (ROOT/"first_case_third_teich_checks.json").write_text(
        json.dumps(report, indent=2)+"\n", encoding="utf-8"
    )
    print(json.dumps({"screen": screen, "final_profile": final}))


if __name__ == "__main__":
    main()

"""Certify complex tail ranks on finite Galois orbits by nonzero modular minors."""
from argparse import ArgumentParser
from collections import Counter
import csv
from math import gcd
from pathlib import Path

from flint import fmpz_poly, nmod_mat
import numpy as np
from sympy import primerange


def small_orbits():
    path = Path(__file__).with_name("first_case_small_totally_real_invariants.csv")
    with path.open(encoding="utf-8") as stream:
        labels = [row[1] for row in list(csv.reader(stream))[1:]
                  if row[1] not in ("1 0", "1 -1 -1")]
    cases = [(label, "j", list(map(int, label.split()))) for label in labels]
    # Reciprocity gives the same full-matrix rank at inverse parameters.
    cases.extend([("Phi10(1-T)", "T", [1, -3, 4, -2, 1]),
                  ("other quartic", "T", [1, -3, 5, -3, 1]),
                  ("other quartic at 1-T", "T", [1, -1, 2, -2, 1])])
    t = fmpz_poly([0,1])
    numerator = (t*t-t+1)**3
    denominator = (t*(1-t))**2
    for label, kind, coeffs in cases:
        f = fmpz_poly(list(reversed(coeffs)))
        if kind == "j":
            degree = len(coeffs)-1
            f = sum(c*numerator**(degree-i)*denominator**i for i,c in enumerate(coeffs))
        assert f.factor() == (1, [(f,1)]), label
    return cases


def good_places(cases, limit):
    out = {label: [] for label, _, _ in cases}
    for p in primerange(max(4099, 4*limit+1), 100000):
        for t in range(2, p):
            if all(len(points) >= 3 for points in out.values()):
                return out
            j0 = pow(t*t-t+1, 3, p)*pow(t*t*(1-t)**2, -1, p) % p
            for label, kind, coeffs in cases:
                if len(out[label]) >= 3 or (out[label] and out[label][-1][0] == p):
                    continue
                value = t if kind == "T" else j0
                fval = 0
                for c in coeffs:
                    fval = (fval*value+c) % p
                if fval == 0:
                    out[label].append((p, pow(t, -1, p)))
    raise RuntimeError("insufficient reduction primes")


def tail_exponents(n):
    units = np.array([b for b in range(1, n) if gcd(b,n) == 1], dtype=np.int64)
    inverses = np.array([pow(int(b),-1,n) for b in units], dtype=np.int64)
    s = np.outer(inverses,units) % n
    return s + units[:, None]*s//n


def verify(limit, part):
    from verify_common_factors_of_the_two_pollaczek_minors import exponent_blocks
    for n in range(4,33):
        units = [b for b in range(1,n) if gcd(n,b)==1]
        expected = np.array([[n+b-2-e for e in row]
                             for b,row in zip(units,exponent_blocks(n)[1])])
        assert np.array_equal(tail_exponents(n),expected)
    cases = small_orbits()
    places = good_places(cases,limit)
    powers = {}
    for p, r in set(pair for pairs in places.values() for pair in pairs):
        v = [1]
        for _ in range(2*limit):
            v.append((v[-1]*r) % p)
        powers[p,r] = np.array(v)
    certified = Counter()
    skipped = Counter()
    retries = 0
    for n in range(4,limit+1):
        exp = None
        for label, kind, _ in cases:
            analytic = kind == "j" and (gcd(n,6)>1 or (n%5==0 and label not in ("1 -1","1 1")))
            if (part == "remaining" and analytic) or (part == "analytic" and not analytic):
                skipped[label] += 1
                continue
            if exp is None:
                exp = tail_exponents(n)
            for attempt, (p,r) in enumerate(places[label]):
                mat = nmod_mat(powers[p,r][exp].tolist(),p)
                if mat.rank() == exp.shape[0]:
                    certified[label] += 1
                    retries += int(attempt>0)
                    break
            else:
                raise ValueError((n,label,"no full-rank witness"))
        if n % 128 == 0:
            print("Verified through",n,flush=True)
    for label, _, _ in cases:
        assert certified[label]+skipped[label] == limit-3
        print(label, certified[label], "tail minors,", skipped[label], "covered by other batch")
    print("Total modular witnesses:",sum(certified.values()),"requiring a second place:",retries)


def verify_base_bound():
    from verify_first_case_collision_pollaczek_integers import signed_disk_endpoint
    previous = 122204863959751338448016688817314
    result = signed_disk_endpoint(1024,previous,512)
    assert result == (888138199203429147996644521882465042952750203498468451875565955329400492951441448324395636595833158,29)
    print("Conditional exponent bound and number of expansions:",result)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=1024)
    parser.add_argument("--part", choices=("all","remaining","analytic"), default="all",
                        help="Optionally split the same tail test into two disjoint batches.")
    parser.add_argument("--base-bound",action="store_true",help="Check the conditional bound from bases through 2049.")
    args = parser.parse_args()
    if args.base_bound:
        verify_base_bound()
    else:
        verify(args.limit,args.part)

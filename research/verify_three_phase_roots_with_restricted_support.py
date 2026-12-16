"""Independently check the central three-phase roots and the displayed spectra."""

from collections import defaultdict
from math import prod
import json
from pathlib import Path

import sympy as sp


ROWS = [(347,280,7,32), (389,200,90,353), (421,240,12,225), (683,32,46,273)]
QUADRUPLES = [
    (379,[100,174],(76,-75,-36,35),366),
    (1291,[206,824],(108,-107,-23,22),314),
    (2371,[242,2274],(551,-550,-335,334),1962),
]


def bernoulli_spectrum(p):
    factorial = [1]
    for n in range(1,p):
        factorial.append(factorial[-1]*n % p)
    inv = [pow(v,-1,p) for v in factorial]
    # Coefficients of T/(exp(T)-1), obtained by inversion of a unit series.
    series = [1]
    for n in range(1,p-2):
        coeff = -sum(series[k]*inv[n-k+1] for k in range(n)) % p
        series.append(coeff)
    return [k for k in range(2,p-2,2) if series[k] == 0]


def check_symbolic():
    a,b,r,s = sp.symbols("a b r s")
    t = 1/(r*s)
    indices = (r,s,t)
    numerator = prod(a+b*v for v in indices)-prod(a*v+b for v in indices)
    assert sp.cancel(numerator/prod(1-v for v in indices)+a*b*(a-b)) == 0
    cross = -(a+b*r)*(a*s+b)+(a*r+b)*(a+b*s)
    assert sp.expand(cross-(r-s)*(a**2-b**2)) == 0
    for n in (3,5,7):
        assert sp.expand(1+r**n-(1+r)**n+n*r*(1+r)*(r*r+r+1)**((n-3)//2)) == 0
    t = sp.Symbol("t")
    roots = (r,s,t,1/(r*s*t))
    factor = -prod(1-r*u for u in roots[1:])/r
    forward = prod(a+b*u for u in roots)
    reverse = prod(a*u+b for u in roots)
    assert sp.cancel(forward-reverse-factor*a*b*(a**2-b**2)) == 0
    labels = (r,s,t,-r-s-t)
    assert sp.cancel(sum(1/i for i in labels)-prod(r+i for i in labels[1:])/prod(labels)) == 0


def check_cases():
    table = json.loads(Path(__file__).with_name("second_case_depth_sparse_checks.json").read_text())
    recorded = defaultdict(list)
    for p,w,_ in table["residues_mod_p_squared"]:
        recorded[p].append(w)
    for p,w,r,expected in ROWS:
        assert bernoulli_spectrum(p) == sorted(recorded[p]) == [w]
        indices = (1,r,p-1-r)
        assert len(set(indices)) == 3 and sum(indices) % p == 0
        assert sum(pow(n,p-w,p) for n in indices) % p == 0
        assert sum(pow(n,-1,p) for n in indices) % p == expected != 0
    for p,weights,indices,expected in QUADRUPLES:
        assert bernoulli_spectrum(p) == sorted(recorded[p]) == weights
        assert sum(indices) % p == 0 and all(i % p for i in indices)
        assert all((i+j) % p for n,i in enumerate(indices) for j in indices[n+1:])
        assert all(sum(pow(i,p-w,p) for i in indices) % p == 0 for w in weights)
        assert sum(pow(i,-1,p) for i in indices) % p == expected != 0


def check_subgroups():
    checks = 0
    for p in sp.primerange(7,500):
        if p % 3 != 1:
            continue
        r = pow(int(sp.primitive_root(p)),(p-1)//3,p)
        triple = (1,r,r*r % p)
        assert sum(triple) % p == 0 and sum(pow(n,-1,p) for n in triple) % p == 0
        for t in range(3,p-1,2):
            if t % 3:
                assert sum(pow(n,t,p) for n in triple) % p == 0
            else:
                assert pow(r,t,p) == 1
            checks += 1
    return checks


if __name__ == "__main__":
    check_symbolic()
    check_cases()
    print(f"Exact triple and quadruple identities; {len(ROWS)} noncubic triples, "
          f"{len(QUADRUPLES)} two-index quadruples with complete spectra; "
          f"{check_subgroups()} subgroup comparisons.")

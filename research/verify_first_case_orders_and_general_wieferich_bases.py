"""Certify triple-order obstructions using integral norms and lifted resultants."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement
from math import gcd, lcm

from flint import fmpz, fmpz_poly

from verify_first_case_collision_pollaczek_integers import signed_disk_endpoint


T = fmpz_poly([0, 1])
LOWER_BOUND = 10**20


@cache
def cyclotomic(n):
    return fmpz_poly.cyclotomic(n)


@cache
def reflected(n):
    return cyclotomic(n)(1-T)


@cache
def third(n):
    f = cyclotomic(n)
    return sum(a*T**i*(T-1)**(f.degree()-i) for i, a in enumerate(f))


@cache
def pair(u, v):
    value = abs(int(cyclotomic(u).resultant(reflected(v))))
    assert value > 0
    return value


@cache
def degree(n):
    return int(fmpz(n).euler_phi())


@cache
def trace_ratio(n):
    return Fraction(int(fmpz(n).moebius_mu()), degree(n))


@cache
def exclude(u, v, w, lower_bound=LOWER_BOUND):
    if lcm(2,u,v) % w or lcm(2,u,w) % v or lcm(2,v,w) % u:
        return "group"
    d = lcm(2,u,v,w)
    mean = 3 - 2*(trace_ratio(u) + trace_ratio(v) + trace_ratio(w))
    if mean**degree(d) <= lower_bound**4:
        return "norm"
    divisor = gcd(pair(u,v), pair(u,w), pair(v,w))
    if divisor <= lower_bound**2:
        return "pair"
    for a,b,c in ((u,v,w),(v,w,u),(w,u,v)):
        for j in (1,-1,2):
            entry = cyclotomic(a).resultant(reflected(b) + j*third(c))
            divisor = gcd(divisor, int(entry))
            if divisor <= lower_bound**2:
                return "joint"
    raise AssertionError((u,v,w,divisor))


def check_orders():
    overall = Counter()
    visited = set()
    # All integers d <= 198, and the larger prime-base windows through 257.
    exponents = set(range(1,199))
    exponents.update(r-1 for r in range(199,258) if fmpz(r).is_prime())
    for d in sorted(exponents):
        orders = (set(range(5,56)) | {k for k in range(5,d+1) if d % k == 0}) - {6}
        for triple in combinations_with_replacement(sorted(orders),3):
            if triple not in visited:
                overall[exclude(*triple)] += 1
                visited.add(triple)
    print("distinct triples", len(visited), "exclusions", sorted(overall.items()))


def check_disk():
    # Numerical implications for the indicated lists of prime bases.
    endpoints = {
        127: 3152261782833538571822,
        149: 265161160753710791681302,
        157: 2287128476924226331347894,
        199: 23508619214686598823745906014,
    }
    for r, expected in endpoints.items():
        endpoint, steps = signed_disk_endpoint((r-1)//2, LOWER_BOUND, 110)
        assert endpoint == expected
        print("bases through", r, "disk endpoint", endpoint, "steps", steps)


def check_extended_orders_and_disks():
    previous_bound = 23508619214686598823745906014
    # Each disk endpoint assumes all prime bases up to r. The independent
    # denominator certificates determine which assumptions have been proved.
    endpoints = {
        211: 62806300787083975800840949642,
        223: 164715992663465110368376963962,
        227: 431249735918749937306606269566,
        229: 1121228319489226200878113147706,
        233: 2906323022410506677624262386506,
        239: 7468355405070144580005901860714,
        241: 19162318681001120182474084392974,
        251: 48594806629533095339341245613494,
        257: 122204863959751338448016688817314,
    }
    triples = set()
    for r, expected in endpoints.items():
        orders = (set(range(5, 126)) | {k for k in range(5, r) if (r-1) % k == 0}) - {6}
        triples.update(combinations_with_replacement(sorted(orders), 3))
        endpoint, steps = signed_disk_endpoint((r-1)//2, previous_bound, 150)
        assert endpoint == expected
        print("extended base", r, "disk endpoint", endpoint, "steps", steps)
    counts = Counter(exclude(*triple, previous_bound) for triple in triples)
    assert counts == {"group": 368233, "norm": 920, "pair": 19}
    print("distinct extended triples", len(triples), dict(counts))


if __name__ == "__main__":
    check_orders()
    check_disk()
    check_extended_orders_and_disks()

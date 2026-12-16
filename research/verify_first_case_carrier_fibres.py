"""Check split first-denominator fibres against lower powers and the finite logarithm."""
from math import isqrt


def orbit(z, p):
    complement = (1-z) % p
    return {z, complement, pow(z,-1,p), pow(complement,-1,p),
            -z*pow(complement,-1,p) % p, -complement*pow(z,-1,p) % p}


def flow_dimension(edges, p, primes):
    """Nullity of the incidence matrix of the surviving bipartite graph."""
    parents = {}

    def root(vertex):
        while vertex != parents[vertex]:
            parents[vertex] = parents[parents[vertex]]
            vertex = parents[vertex]
        return vertex

    cycles = 0
    for y in edges:
        a, b = ((index, pow(y, ell, p)) for index, ell in enumerate(primes))
        parents.setdefault(a, a)
        parents.setdefault(b, b)
        a, b = root(a), root(b)
        if a == b:
            cycles += 1
        else:
            parents[a] = b
    return cycles


def finite_log(x, p):
    return ((1-pow(x,p,p*p)-pow(1-x,p,p*p))//p) % p


def check(p, n, t, primes, expected):
    assert all(p % d for d in range(2,isqrt(p)+1))
    assert finite_log(t,p) == 0
    target = orbit(t,p)
    fibre = {y for y in range(2,p) if pow(y,n,p) == t}
    assert len(fibre) == n
    direct = set()
    zeros = {0,1}
    for y in range(2,p):
        power = y
        for _ in range(1,n):
            if power in target:
                direct.add(y)
                zeros.update(orbit(y,p))
                break
            power = power*y % p

    witnesses = {}
    options = sorted(zeros - {0,1})
    for x in sorted(fibre - zeros):
        inv_x, inv_c = pow(x,-1,p), pow(1-x,-1,p)
        for y in options:
            v, w = y*inv_x % p, (1-y)*inv_c % p
            if v in zeros and w in zeros and y != x:
                # Check the four-term identity for the actual logarithm as well.
                value = finite_log(x,p)-finite_log(y,p)+x*finite_log(v,p)+(1-x)*finite_log(w,p)
                assert value % p == 0
                witnesses[x] = (y,v,w)
                break

    stages = [fibre-direct, fibre-zeros, fibre-zeros-witnesses.keys()]
    counts = tuple((len(edges),flow_dimension(edges,p,primes)) for edges in stages)
    assert counts == expected
    if p == 421:
        assert witnesses[115] == (190,203,190)
        assert 190 in orbit(373,p) and pow(373,5,p) == 388 and 388 in target
        assert 203 in orbit(223,p) and pow(223,2,p) == 51
    print(f"p={p}, n={n}, t={t}, known zeros with 0,1={len(zeros)}, "
          f"four-term witnesses={len(witnesses)}, (edges, nullity)={counts}")


if __name__ == "__main__":
    check(421,6,51,(2,3),((6,2),(4,1),(1,0)))
    check(3511,351,3510,(3,13),((216,132),(120,40),(0,0)))


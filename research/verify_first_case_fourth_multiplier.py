"""Fourth multiplier test for a single vanishing coordinate quotient."""

from collections import Counter

from flint import nmod_poly
from sympy import primerange


def blocks(p):
    return [nmod_poly([0]*((j*p)//4 + 1) +
                      [pow(a, -1, p) for a in range((j*p)//4 + 1, min(((j+1)*p)//4+1,p))],
                      p) for j in range(4)]


def configurations(s,p):
    v = (-1-s) % p
    for other in [v, v*pow(s,-1,p) % p]:
        for r in {other, pow(other,-1,p)}:
            for y in {s, pow(s,-1,p)}:
                yield -r*pow(y,4,p) % p, y


def inspect(p):
    x = nmod_poly([0, 1], p)
    k0,k1,k2,k3 = blocks(p)
    delta = k0*k3-k1*k2
    roots = {int(t) for t,_ in delta.gcd(x**(p-1)-1).roots()}
    candidates = set()
    for w in roots:
        for t,_ in (x**5+x**4-w).roots():
            s = int(t)
            if s not in (0,p-1):
                candidates.add(s)
    det_pass = {s for s in candidates if all(t in roots for t,_ in configurations(s,p))}
    def passes(s):
        return all((y*y*int(k0(t))+int(k2(t))) % p == 0 and
                   (y*y*int(k1(t))+int(k3(t))) % p == 0 for t,y in configurations(s,p))
    both = {s for s in det_pass if passes(s)}
    if p < 100:
        assert both == {s for s in range(1,p-1) if passes(s)}
        for s in range(1,p-1):
            for t,y in configurations(s,p):
                u = t*pow(y,-4,p)%p
                values = [sum(pow(u,a,p)*pow(v,(4*a)%p,p)*pow(a,-1,p)
                              for a in range(1,p)) % p for v in (y,-y)]
                even = y*y*int(k0(t))+int(k2(t))
                odd = y*y*int(k1(t))+int(k3(t))
                assert (values == [0,0]) == (even % p == odd % p == 0)
    return sorted(det_pass), sorted(both)


if __name__ == "__main__":
    counts = Counter()
    exceptions = {}
    det_exceptions = {}
    for prime in primerange(7, 15000):
        p = int(prime)
        det_pass, both = inspect(p)
        counts["primes"] += 1
        counts["passes determinant"] += bool(det_pass)
        counts["passes two rows"] += bool(both)
        if det_pass:
            det_exceptions[p] = det_pass
        if both:
            exceptions[p] = both
    print(dict(counts), "determinant", det_exceptions, "two rows", exceptions, flush=True)
    assert counts["primes"] == 1751 and not exceptions
    assert det_exceptions == {37: [1], 101: [1]}
    for p in (16843, 2124679):
        result = inspect(p)
        assert result == ([], [])
        print(p, result, flush=True)

"""Exact local, combinatorial and determinant tests for H208-H221.

These tests use synthetic local units, not points on the Fermat curve.
The same etale quadratic algebra handles both split and nonsplit primes.
"""
from itertools import combinations, product
from math import prod, log, isqrt
from random import Random
from flint import fmpz_mat


def isprime(n):
    return n > 1 and all(n % i for i in range(2, isqrt(n)+1))


def real_cyclo(p, z):
    # 1 + sum (Z^j + Z^-j), z = Z + Z^-1
    a, b, r = 2, z, 1
    for _ in range(p // 2):
        r += b
        a, b = b, z*b-a
    return r


def lift(p, q, trace):
    m = q
    while m < q**(2*p):
        f = real_cyclo(p, trace)
        d = (real_cyclo(p, trace+q)-f)//q
        trace -= f*pow(d, -1, q)
        m *= q
        trace %= m
        assert real_cyclo(p, trace) % m == 0
    return trace


class Algebra:
    """R[Z]/(Z^2-cZ+1), R=Z/q^(2p)."""
    one = (1, 0)

    def __init__(self, c, m):
        self.c, self.m = c, m

    def mul(self, a, b):
        return ((a[0]*b[0]-a[1]*b[1]) % self.m,
                (a[0]*b[1]+a[1]*b[0]+self.c*a[1]*b[1]) % self.m)

    def bar(self, a):
        return ((a[0]+a[1]*self.c) % self.m, -a[1] % self.m)

    def scale(self, s, a):
        return (a[0]*s % self.m, a[1]*s % self.m)

    def add(self, a, b):
        return ((a[0]+b[0]) % self.m, (a[1]+b[1]) % self.m)

    def power(self, a, n):
        if n < 0:
            b = self.bar(a)
            f = self.mul(a, b)
            assert not f[1]
            return self.power(self.scale(pow(f[0], -1, self.m), b), -n)
        y = self.one
        while n:
            if n % 2:
                y = self.mul(y, a)
            a = self.mul(a, a)
            n //= 2
        return y

    def trpair(self, a):
        return tuple(self.add(b, self.bar(b))[0] for b in (a, self.mul(a, (0, 1))))


def operators(p):
    sols = set()
    for a, d in product(range(1, p), repeat=2):
        if not (a+d) % p:
            continue
        c = tuple(((a*j % p)+(d*j % p)) // p
                  for j in (pow(i, -1, p) for i in range(1, p)))
        assert all(i+j == 1 for i, j in zip(c, reversed(c)))
        sols.add(c)
    assert len(sols) == (p*p-1)//6
    a = p-1
    u = sum(pow(i, -1, p)*(a*i//p) for i in range(1, p))
    assert u % p == a*((a**(p-1)-1)//p) % p != 0
    return sorted(sols)


def local(p, q, trace, ops):
    m, T = q**(2*p), q**p
    ring = Algebra(lift(p, q, trace), m)
    Z = (0, 1)
    assert ring.power(Z, p) == ring.one
    assert (pow(trace*trace-4, (q-1)//2, q) == 1) == (q % p == 1)
    inv = [ring.power(ring.add((1, 0), ring.scale(-1, ring.power(Z, i))), -1)
           for i in range(1, p)]
    factors = [ring.add((1, 0), ring.scale(-T, a)) for a in inv]
    # For a unit congruent to 1 mod T, its p-th root on this branch
    # can be computed by the inverse of p modulo q^(2p).
    def root(c):
        a = ring.one
        for u, i in zip(factors, c):
            a = ring.mul(a, ring.power(u, i))
        return ring.power(a, pow(p, -1, m))

    Q0 = root((1,)*(p-1))
    assert not Q0[1]
    b0 = (-5)**p
    s = pow(-5, p-1, m)*Q0[0] % m
    Q = s*pow(Q0[0], -1, m) % m
    kap = pow(b0*pow(Q, -1, m), p//2, m)
    assert pow(kap, 2, m) == Q and pow(kap, p, m) == pow(b0, p//2, m)
    for j, c in enumerate(ops):
        J = ring.scale(kap, ring.mul(ring.power(Z, j), root(c)))
        assert ring.mul(J, ring.bar(J)) == (s, 0)
        assert all((a-kap*b) % T == 0 for a, b in zip(
            ring.trpair(J), ring.trpair(ring.power(Z, j))))
        other = ops[(3*j+1) % len(ops)]
        b = tuple(x-y for x, y in zip(c, other))
        slope = (0, 0)
        for u, i in zip(inv, b):
            slope = ring.add(slope, ring.scale(-i, u))
        phase = ring.power(Z, 2*j+1)
        P = ring.mul(phase, root(b))
        assert ring.mul(P, ring.bar(P)) == (1, 0)
        v0, v1 = ring.trpair(phase), ring.trpair(ring.mul(phase, slope))
        assert all((p*(a-d)-T*e) % m == 0 for a, d, e in zip(ring.trpair(P), v0, v1))
    return len(ops)


def greedy_checks():
    rng = Random(292302)
    tried = skipped = 0
    for _ in range(200):
        n = rng.randint(2, 7)
        u = [rng.randint(1, 6) for _ in range(n)]
        weights = sorted([rng.randint(1, 9) for _ in range(3)], reverse=True)
        rows = []
        for q in (5, 7, 11):
            a1 = [rng.randint(-3, 3) for _ in u]
            a0 = [a-q**3*b+q**6*rng.randint(-2, 2) for a, b in zip(u, a1)]
            if rng.randrange(4) == 0:
                a0 = u[:]
                a1 = [q**3*b for b in a1]
            rows += [a0, a1]
        def score(sub):
            return sum(weights[i//2] for i in sub)
        best = max(score(sub) for k in range(7) for sub in combinations(range(6), k)
                   if not k or fmpz_mat([rows[i] for i in sub]).rank() == k)
        basis, chosen = [u], []
        for i, row in enumerate(rows):
            if fmpz_mat(basis+[row]).rank() > len(basis):
                basis.append(row)
                chosen.append(i)
                skipped += int(i % 2 == 1 and i-1 not in chosen)
        assert best-weights[0] <= score(chosen) <= best
        den = prod((5, 7, 11)[i//2]**3 for i in chosen)
        for ids in combinations(range(n), len(basis)):
            d = fmpz_mat([[a[j] for j in ids] for a in basis]).det()
            assert int(d) % den == 0
            tried += 1
    assert skipped > 0
    return tried, skipped


def constants():
    t = 21.48
    l = log(5*(1+t))
    assert (2*t-.70+l)/(2*(2*t-1.02)) < .57
    assert (3*t+l)/(4.955*t) < .65
    assert (3*t-log(5)+l)/(2*(2*t-log(5)-.32)) < .83
    assert (.5*(2*t-log(5))+log(3))/(2*(2*t-log(5)-.32)) < .27
    assert 1/.995+.57+1e-6 < 1.6
    assert 1/.992+.83+1e-6 < 1.85
    assert .5/.992+.27+1e-6 < .78



def triangular(p, detailed=True):
    from math import gcd
    # Case I indicators, tested independently of m_psi=0.
    m = isqrt(p//2)
    for j in range(1, m+1):
        u = (p+2*j-1)//(2*j)
        assert 2*(j-1)*u < p < 2*j*u < 2*p
        if detailed:
            assert all(int(-l*u % p > p//2) == int(l < j) for l in range(1, j+1))
    D = 1
    while (D+1)**3 <= p:
        D += 1
    ids, pairs = set(), 0
    for d in range(2, D+1):
        for a in range(1, d):
            if gcd(a, d) > 1:
                continue
            r = -p*pow(a, -1, d) % d
            j, rem = divmod(p+a*r, d)
            assert not rem and 0 < r < d and a*r < j < p
            assert (p+j-1)//j == d
            pairs += 1
            ids.add(j)
            if detailed:
                b = (d*pow(a, -1, p)-1) % p
                assert 1 <= b <= p-2
                # Check no carry for any earlier positive integer.
                assert all((b*l % p + l < p) == (l < j) for l in range(1, j+1))
    return m, pairs, len(ids)


def gram_test():
    """Exact tests of the conjugate signs and the inertia bound."""
    from flint import nmod_mat
    rng = Random(310015)
    cnt = 0
    for p in (5, 7, 11, 13, 17, 19):
        q = next(j for j in range(2*p+1, 200*p, 2*p) if isprime(j))
        z = next(a for a in range(2, q) if pow(a, p, q) == 1)
        g = p//2
        ops = operators(p)
        vals = [(-sum(c*pow(1-pow(z, i+1, q), -1, q)
                       for i, c in enumerate(v))) % q for v in ops]
        bars = [(-sum(c*pow(1-pow(z, -i-1, q), -1, q)
                       for i, c in enumerate(v))) % q for v in ops]
        assert all((a+b+g) % q == 0 for a, b in zip(vals, bars))
        # Formal phases with all p rotations make all cross terms
        # on two coordinates vanish. The full phase sum is a diagonal
        # matrix and commutes with the diagonal slope.
        for _ in range(12):
            size = min(len(ops), p)
            ids = rng.sample(range(len(ops)), size)
            h = [(vals[i]+g*pow(2, -1, q)) % q for i in ids]
            sv = rng.sample(range(p), size)
            for i in range(size):
                for j in range(size):
                    assert (h[i]-h[j]-vals[ids[i]]+vals[ids[j]]) % q == 0
                    assert sum((h[i]-h[j])*pow(z, a*(sv[i]-sv[j]), q)
                               for a in range(p)) % q == 0
            # A rank-one matrix is obtained by adding the unit phase
            # vector with coefficient one. Check the block rank.
            mat = []
            for i in range(size):
                row = []
                for a in range(p):
                    x = pow(z, a*sv[i], q)
                    row.extend([x, h[i]*x % q])
                mat.append(row)
            assert nmod_mat(mat, q).rank() == size
            cnt += 1
    return cnt


def count_columns():
    counts = [0]*3
    tested = 0
    for p in range(5, 1200, 2):
        if isprime(p):
            for j, a in enumerate(triangular(p)):
                counts[j] += a
            tested += 1
    B = 2_147_483_867
    assert isprime(B)
    t = 21.48
    from math import exp
    assert log((1+t)/2)+t/(exp(t)-1) < .12*t
    assert 1.37*101*t*t/(2*exp(t))**.5 < .98
    print("Triangular families:", tested, counts, "endpoint:", triangular(B, False))
    print("Paired slopes and rank tests:", gram_test())


if __name__ == "__main__":
    count_columns()
    constants()
    counts = {1: 0, -1: 0}
    for p in (5, 7, 11, 13, 17, 19):
        ops = operators(p)
        for sign in counts:
            q = next(j for j in range(2*p+sign, p*150, 2*p) if isprime(j))
            roots = [a for a in range(q) if not real_cyclo(p, a) % q]
            assert len(roots) == p//2
            counts[sign] += sum(local(p, q, trace, ops) for trace in roots)
    print("Local pairs by sign:", counts)
    print("Minors and dependent constant rows followed by pivots:", greedy_checks())

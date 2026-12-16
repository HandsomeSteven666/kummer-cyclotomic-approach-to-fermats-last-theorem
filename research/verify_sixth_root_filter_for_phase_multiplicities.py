"""Exact checks of two multiplicative Fourier inversions and the sixth-root filter."""

from sympy import primerange
from math import isqrt


class EisensteinRing:
    def __init__(self, modulus):
        self.modulus = modulus
        self.one = (1, 0)
        self.zero = (0, 0)
        self.rho = (0, 1)

    def add(self, a, b):
        return tuple((x+y) % self.modulus for x, y in zip(a, b))

    def scale(self, a, k):
        return tuple(x*k % self.modulus for x in a)

    def mul(self, a, b):
        u, v = a
        w, z = b
        return ((u*w-v*z) % self.modulus, (u*z+v*w-v*z) % self.modulus)

    def inv(self, a):
        u, v = a
        norm = (u*u-u*v+v*v) % self.modulus
        return self.scale((u-v, -v), pow(norm, -1, self.modulus))

    def power(self, a, n):
        result = self.one
        while n:
            if n % 2:
                result = self.mul(result, a)
            a = self.mul(a, a)
            n //= 2
        return result

    def total(self, entries):
        result = self.zero
        for a in entries:
            result = self.add(result, a)
        return result


def verify(p, t, full):
    f, lifted = EisensteinRing(p), EisensteinRing(p*p)
    rho, eta = f.rho, f.scale(f.rho, -1)
    rt = f.scale(rho, t)
    ys = [rt, f.mul(rt, rho)]
    inv_a = [0] + [pow(a, -1, p) for a in range(1, p)]

    def finite_log(y):
        numerator = lifted.add(
            lifted.one, lifted.scale(lifted.add(lifted.power(y, p),
                lifted.power(lifted.add(lifted.one, lifted.scale(y, -1)), p)), -1))
        assert all(u % p == 0 for u in numerator)
        result = tuple(u//p for u in numerator)
        assert result == f.total(f.scale(f.power(y, a), inv_a[a]) for a in range(1, p))
        return result

    # d_i, the finite-log rows, and the two as yet unspecified negative twists.
    ds = [f.add(f.one, f.scale(f.power(y, p), -1)) for y in ys]
    inv_d = [f.inv(d) for d in ds]
    r = f.power(rho, p)
    r2 = f.mul(r, r)
    unknown = [f.scale(ys[1], -1), f.scale(ys[0], -1)]
    L = {f.mul(y, f.power(eta, j)): finite_log(f.mul(y, f.power(eta, j)))
         for y in ys for j in range(6)}
    raw = [[f.scale(f.mul(f.power(ys[i], a), inv_d[i]), inv_a[a])
            for a in range(1, p)] for i in range(2)]
    for parity, m in [(1, p//3), (-1, p//2)]:
        sign_iota = -parity
        q = [f.zero] + [f.add(a, f.scale(b, sign_iota)) for a, b in zip(*raw)]
        n_lower = (isqrt(2*p-5)-1)//2
        if t != 1:
            mode_range = range(2, p-2, 2) if parity == 1 else range(3, p-1, 2)
            count = sum(f.total(f.scale(q[a], pow(a,n,p)) for a in range(1,p)) != f.zero
                        for n in mode_range)
            assert count >= n_lower
        def row(k):
            return f.total(f.add(q[k*b % p], f.scale(q[-k*b % p], parity))
                           for b in range(1, m+1))
        if full:
            rows = [f.zero] + [row(k) for k in range(1, p)]
            for n in range(p-1):
                mode = f.total(f.scale(q[a], pow(a,n,p)) for a in range(1,p))
                interval = sum(pow(b,-n,p) for b in range(1,m+1)) % p
                direct = f.total(f.scale(rows[k], pow(k,n,p)) for k in range(1,p))
                assert direct == f.scale(mode, (1+parity*(-1)**n)*interval)

        width = 2 if parity == 1 else 3
        C = {(-p*j) % 6 for j in range(width)}
        mask = [int(a in C) + parity*int((p-a) % 6 in C) for a in range(6)]
        weights = [f.total(f.scale(f.power(eta, (-j*a) % 6), c)
                           for a, c in enumerate(mask)) for j in range(6)]
        def filtered(removed_known):
            terms = []
            for i, y in enumerate(ys):
                for j, w in enumerate(weights):
                    target = f.mul(y, f.power(eta, j))
                    if removed_known and target not in unknown:
                        continue
                    value = f.mul(inv_d[i], f.mul(w, L[target]))
                    terms.append(f.scale(value, 1 if i == 0 else sign_iota))
            return f.total(terms)
        assert filtered(False) == f.scale(row(6), 6)
        U, W = [L[z] for z in unknown]
        if parity == 1:
            expected = f.add(f.mul(f.add((2,0), r), f.mul(U, inv_d[0])),
                             f.scale(f.mul(f.add((2,0), r2), f.mul(W,inv_d[1])), -1))
        else:
            expected = f.add(f.mul(f.add(f.scale(f.mul(r,U),-4), f.scale(W,2)), inv_d[0]),
                             f.mul(f.add(f.scale(U,2), f.scale(f.mul(r2,W),-4)), inv_d[1]))
        assert filtered(True) == expected
    lhs = f.add(f.mul(ds[1], ds[1]), f.scale(f.mul(r, f.mul(ds[0],ds[0])), -1))
    assert lhs == f.scale(f.add(f.one, f.scale(r,-1)), 1-t*t)


if __name__ == "__main__":
    cases = full_cases = 0
    for p in primerange(7, 73):
        for t in range(1, p-1):
            if (t*t+t+1) % p == 0:
                continue
            full = p <= 23 or t == 2
            verify(p, t, full)
            cases += 1
            full_cases += full
    print(f"Verified {cases} residue pairs; both complete transforms checked in {full_cases}.")

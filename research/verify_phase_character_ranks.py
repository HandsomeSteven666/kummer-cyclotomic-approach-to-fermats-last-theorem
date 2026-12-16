"""Finite-field and split-prime checks for H257-H270 (python-flint)."""
from math import comb, isqrt, factorial
from random import Random
from fractions import Fraction as F
from flint import nmod_mat


def prime(n):
    return n > 1 and all(n % j for j in range(2, isqrt(n)+1))


def rank(rows, p):
    return nmod_mat(rows, p).rank() if rows and rows[0] else 0


def tensor(x, y, p):
    return [a*b % p for a in x for b in y]


def spectrum(p):
    I = range(1, p)
    B = [1]
    for r in range(1, p-1):
        B.append(-sum(comb(r+1, j)*B[j] for j in range(r))*pow(r+1, -1, p) % p)
    phi = [i for i in I if pow(i, -1, p) > p//2]
    assert 8*sum(pow(i, -1, p) for i in phi) % p == 1
    for k in range(3, p, 2):
        r = p-k
        a = 2*sum(pow(i, k, p) for i in phi) % p
        b = 2*(2-pow(2, 1-r, p))*B[r]*pow(r, -1, p) % p
        assert a == b
    # The mean square used for H264.
    assert 6*sum(i*(2*i-p) for i in I) == p*(p-1)*(p-2)
    return len(I)//2-1


def make_rows(p, spectra, blocks, q):
    """Return actual cyclotomic rows reduced at an auxiliary q, using psi."""
    I = range(1, p)
    g = p//2
    z = next(t for t in (pow(x, (q-1)//p, q) for x in range(2, q)) if t != 1)
    d = [(g*pow(2, -1, q)-sum(pow(1-pow(z, i*pow(a, -1, p), q), -1, q)
                               for a in range(g+1, p))) % q for i in I]
    assert all((d[i-1]+d[p-i-1]) % q == 0 for i in I)
    rows, square = [], []
    for j, a, slope in blocks:
        r = spectra[j]
        s = [sum(r[k]*pow(a, k-1, p)*pow(i, k, p) for k in r) % p for i in I]
        vec = [pow(z, b, q) for b in s]
        dv = [x*y % q for x, y in zip(vec, d)]
        if slope:
            rows.append(dv)
            square.append([(u+w) % q for u, w in zip(
                tensor(vec, dv, q), tensor(dv, vec, q))])
        else:
            rows.append(vec)
            square.append(tensor(vec, vec, q))
    return rank(rows, q), rank(square, q)


def test_ranks(p):
    rng = Random(391*p)
    g = p//2
    K = list(range(3, p-2, 2))
    assert len(K) == g-2
    q = (1000000//p+1)*p+1
    while not prime(q):
        q += p
    counts = [0]*5
    for test in range(10):
        spectra = [{k: rng.randrange(1, p) for k in range(1, p, 2)} for _ in range(3)]
        if test % 2:
            # Same orbit with a different choice of the first place.
            spectra[2] = {k: pow(3, k-1, p)*v % p for k, v in spectra[0].items()}
        if test % 3 == 1:
            spectra[1][K[0]] = 0
        for mode in range(3):
            size = 1 if mode == 0 else 3
            blocks = []
            first, second = [[], []], [[], []]
            for j, r in enumerate(spectra[:size]):
                for a in range(1, g+1):
                    d = rng.randrange(3) if mode < 2 else 2
                    x = [1]+[r[k]*pow(a, k-1, p) % p for k in K]
                    for h in range(d):
                        blocks.append((j, a, h))
                        first[h].append(x)
                        second[h].append(tensor(x, x, p))
            if not blocks:
                continue
            l1 = sum(rank(u, p) for u in first)
            l2 = sum(rank(u, p) for u in second)
            a1, a2 = make_rows(p, spectra, blocks, q)
            assert a1 >= l1 and a2 >= l2, (p, test, mode, a1, a2, l1, l2)
            if mode == 0:
                assert l1*g >= (g-1)*len(blocks) and l2 == len(blocks)
            if mode == 2:
                for d in range(1, 4):
                    # Decompose X tensor X by character on each full prefix.
                    ix = [1]+K
                    widths = []
                    for b in range(0, p-1, 2):
                        M = [[(1 if k == 1 else r[k])*(1 if j == 1 else r[j]) % p
                              for k in ix for j in ix if (k+j-2-b) % (p-1) == 0]
                             for r in spectra[:d]]
                        widths.append(rank(M, p))
                    assert sum(widths) == rank(second[0][:d*g], p)
                    counts[3] += g
                    counts[4] += sum(t < d for t in widths)
            counts[0] += 1
            counts[1] += a1
            counts[2] += a2
    return counts


def constants():
    for p, c, lo, bound, first in [
          (67*10**14, 220, F(3644, 100), F(67, 10000), True),
          (2147483867, 75, F(2148, 100), F(206, 10000), False)]:
        hi = lo+F(1, 100)
        def exp_sum(t):
            return sum(t**k/factorial(k) for k in range(141))
        assert exp_sum(lo)+2*lo**141/factorial(141) < p < exp_sum(hi)
        fac = 25*hi**2/6 if first else F(100, 399)
        expr = F(1025, 1000)*lo/(c*lo-1)+hi/p*(c*hi*(80+c*hi)+3+2*c*hi/p)*fac
        assert expr < bound
        print("upper", p, float(expr))
    assert F(992, 1000)-F(21, 490) > F(949, 1000)


if __name__ == "__main__":
    constants()
    print("spectral coefficients", sum(spectrum(p) for p in range(11, 300) if prime(p)))
    counts = [0]*5
    for p in [11, 13, 17, 19, 23, 29, 31, 37]:
        counts = [a+b for a, b in zip(counts, test_ranks(p))]
    print("paired rank tests, ranks in two spaces, blocks, deficient blocks", counts)

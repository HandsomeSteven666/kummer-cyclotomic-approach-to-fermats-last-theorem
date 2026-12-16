"""Exact checks for the reflected-centre and Eisenstein-unit manuscript."""

from itertools import combinations_with_replacement
from math import comb, lcm, prod

from sympy import cancel, factorint, fraction, isprime, n_order, primitive_root, resultant, symbols


def check_quadratic_obstruction():
    x = symbols("x")
    centres = (1, x, -1-x)
    delta = (x-1)*(x+2)*(2*x+1)
    a = -(x*x+x+1)/delta
    b = (x**3-3*x-1)/delta
    t = [2*a*y+b for y in centres]
    for i in range(3):
        j = (i+1) % 3
        assert cancel(a*(centres[j]**2-centres[i]**2)
                      + b*(centres[j]-centres[i])+centres[i]) == 0
    polys = [cancel(delta**2*(t[(i+1) % 3]*(1-t[i])-1)) for i in range(3)]
    assert all(fraction(f)[1] == 1 for f in polys)
    assert all(abs(resultant(polys[i], polys[(i+1) % 3], x))
               == 2**8*3**18*5**3 for i in range(3))


def check_exceptions():
    candidates = set()
    values = [abs((-2)**k-1) for k in range(1, 101)]
    values += [3**k+sign for k in range(1, 51) for sign in (-1, 1)]
    for value in set(values):
        factors = factorint(value)
        assert prod(p**v for p, v in factors.items()) == value
        assert all(isprime(p) for p in factors)
        candidates.update(p for p in factors if p > 2**31)
    assert len(candidates) == 47
    losses = []
    for p in candidates:
        m = int(n_order(-2, p))
        n = 2*int(n_order(9, p))
        count = 12288//m + 12288//n - 12288//lcm(m, n)
        losses.append((count, int(p), m, n))
    assert max(losses) == (299, 8831418697, 41, 2207854674)
    return len(candidates), max(losses)


def check_local_rows():
    tests = 0
    multisets = 0
    for p, q in [(13, 79), (19, 229), (31, 373), (73, 877)]:
        e = (q-1)//p
        g = int(primitive_root(q))
        xi = pow(g, e, q)
        logs = {pow(xi, k, q): k for k in range(p)}

        def psi(value):
            return logs[pow(value % q, e, q)]

        for orientation in (1, 2):
            rho = pow(g, orientation*((q-1)//3), q)
            plus = [psi(1+rho*pow(xi, s, q)) for s in range(p)]
            minus = [psi(1-rho*pow(xi, s, q)) for s in range(p)]
            assert plus[0] == 0 and sum(plus) % p == 0
            for j in range(1, p-2):
                moment = sum(pow(s, j, p)*plus[s] for s in range(1,p)) % p
                neg = sum(pow(s, j, p)*minus[s] for s in range(1,p)) % p
                assert (moment-(((-1)**j)*pow(2,-j,p)-1)*neg) % p == 0
                if j % 2 == 0:
                    u = sum(pow(s, j, p)*psi(2-pow(xi,s,q)-pow(xi,-s,q))
                            for s in range(1, (p+1)//2)) % p
                    assert (2*moment-(pow(2,-j,p)-1)*(pow(3,-j,p)-1)*u) % p == 0
                tests += 1
            for t in range(1, min((p-1)//e, 2)+1):
                images = set()
                for labels in combinations_with_replacement(range(p), t):
                    row = [sum(plus[(v+h) % p] for h in labels) for v in range(p)]
                    images.add(tuple((value-row[0]) % p for value in row))
                assert len(images) == comb(p+t-1, t)
                multisets += len(images)
    return tests, multisets


def check_six_centres():
    count = 0
    for p in (11, 13, 17, 19, 23):
        for x in range(2, p):
            a, b, c = 1, x, (-1-x) % p
            if len({a,b,c,0}) != 4:
                continue
            shifts = [a,2*a-b,2*a-2*b+c,c,2*c-b,2*c-2*b+a]
            assert len({s % p for s in shifts}) == 6
            for k in range(p-2):
                def odd(r, y):
                    return pow((r+y) % p, k, p)-pow((r-y) % p, k, p)
                for t in range(p):
                    left = odd(a,t-shifts[0])-odd(b,t-shifts[1])+odd(c,t-shifts[2])
                    right = odd(c,t-shifts[3])-odd(b,t-shifts[4])+odd(a,t-shifts[5])
                    assert (left-right) % p == 0
                count += 1
    return count


if __name__ == "__main__":
    check_quadratic_obstruction()
    print("Small-period candidates, largest exclusion:", check_exceptions())
    print("Local moment identities and distinct multisets:", check_local_rows())
    print("Reflections on monomials and ordered centres:", check_six_centres())

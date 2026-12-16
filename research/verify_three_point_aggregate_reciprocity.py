"""Finite checks for the aggregate reciprocity on the harmonic first-case orbit."""

from math import prod

from flint import fmpz

from verify_first_case_weight_one_zeros import exact_log_moment
from verify_ordinary_root_ideal_classes import projected_log_of_unit


def null_vectors(matrix, p):
    a = [row[:] for row in matrix]
    size = len(a[0])
    pivots = []
    for col in range(size):
        index = next((j for j in range(len(pivots), len(a)) if a[j][col] % p), None)
        if index is None:
            continue
        r = len(pivots)
        a[r], a[index] = a[index], a[r]
        a[r] = [v*pow(a[r][col], -1, p) % p for v in a[r]]
        for j in range(len(a)):
            if j != r:
                t = a[j][col]
                a[j] = [(u-t*v) % p for u, v in zip(a[j], a[r])]
        pivots.append(col)
    for free in set(range(size))-set(pivots):
        w = [0]*size
        w[free] = 1
        for r, col in enumerate(pivots):
            w[col] = -a[r][free] % p
        assert all(sum(x*y for x, y in zip(row, w)) % p == 0 for row in matrix)
        yield w


def find_marks(p):
    marks = []
    # All chosen marks have nonzero circular-unit row to test cancellation.
    for h in range(2, 60000, 2):
        q = 1+h*p*p
        if not fmpz(q).is_prime():
            continue
        z = next(y for n in range(2, q) if (y := pow(n, (q-1)//p, q)) != 1)
        logs = {pow(z, n, q): n for n in range(p)}
        for t in range(1, p):
            x = pow(z, t, q)
            if pow(1-x, (q-1)//p, q) != 1:
                continue
            xlogs = {v: k*pow(t, -1, p) % p for v, k in logs.items()}
            row = []
            for j in range(2, (p+1)//2):
                eta = pow(x, (1-j)*pow(2, -1, p) % p, q)
                eta = eta*(1-pow(x, j, q))*pow(1-x, -1, q) % q
                row.append(xlogs[pow(eta, (q-1)//p, q)])
            if any(row):
                marks.append((q, x, row, xlogs))
                break
        if len(marks) == (p-3)//2+2:
            return marks
    raise ArithmeticError(f"insufficient marks for {p}")


def tame_checks(p):
    marks = find_marks(p)
    primes = [q for q, _, _, _ in marks]
    product = prod(primes)
    # At each mark the integer pair (A,1) has slope z, i.e. A = -z mod q.
    A = sum(-z*(product//q)*pow(product//q, -1, q) for q, z, _, _ in marks) % product
    matrix = [list(v) for v in zip(*(row for _, _, row, _ in marks))]
    checked = 0
    for weights in null_vectors(matrix, p):
        assert sum(bool(w) for w in weights) > 1
        def aggregate(residues):
            return sum(w*logs[pow(x % q, (q-1)//p, q)] for w, x, (q, _, _, logs)
                       in zip(weights, residues, marks)) % p
        assert aggregate([p]*len(marks)) == 0
        assert aggregate([A-1]*len(marks)) == 0
        for j in range(1, p):
            assert aggregate([1-pow(z, j, q) for q, z, _, _ in marks]) == 0
            for q, z, _, _ in marks:
                assert (A+z) % q == 0
                assert prod((1-pow(z, k, q)) % q for k in range(1, p)) % q == p % q
            assert aggregate([pow(-A, j, q)-1 for q in primes]) == 0
            checked += 1
    return len(marks), len(matrix), checked, max(primes)


def local_checks():
    count = 0
    for p in (7, 11, 17, 31, 37):
        for d in range(3):
            n = d+2
            mod = p**(n+1)
            u = pow(3, p**n, mod)
            v = pow(-6, p**n, mod)
            a, b, c = u+2*p**n, u+3*p**n, v+5*p**n
            for m in range(3, p-1, 2):
                L = [projected_log_of_unit(p, [A, B], m, n+1)
                     for A, B in ((c,b), (c,a), (a,b))]
                assert (L[0]-L[1]) % p**n == 0 and L[2] % p**n == 0
                for x, (A,B) in zip(L, ((c,b), (c,a), (a,b))):
                    y = -B*pow(A, -1, mod) % mod
                    assert 2*x % mod == exact_log_moment(p, y, n+1, m)
                count += 1
    return count


def triangle_digits():
    checked = 0
    for p in (5, 7, 11, 13, 17, 19):
        for a in range(1, p):
            b, c = 1, (-a-1) % p
            if not c:
                continue
            for ua in range(p):
                for ub in range(p):
                    for uc in (0,1):
                        ka = -(ub+uc)*pow(a, -1, p) % p
                        kb = -(ua+uc) % p
                        kc = -(ua+ub)*pow(c, -1, p) % p
                        relation = (c*kc-a*ka-b*kb) % p == 0
                        assert relation == (uc == 0)
                        if relation:
                            assert (c*kc+ua+ub+uc) % p == 0
                        checked += 1
    return checked


def numerical_obstructions():
    digits = {}
    for p, expected in ((59, 23), (149, 88)):
        mod = p**3
        eta = pow(2, p*p, mod)
        f = exact_log_moment(p, eta, 3)
        assert f == 2*projected_log_of_unit(p, [1,-eta], 1, 3) % mod
        assert f == p*p*expected
        digits[p] = expected
    cubic = {}
    for p, expected in ((11, 4), (1006003, 708560)):
        assert fmpz(p).is_prime()
        assert pow(3, p-1, p**3) == 1 + p*p*expected
        cubic[p] = expected
    return digits, cubic


if __name__ == "__main__":
    print("odd local weight/depth rows", local_checks())
    for p in (5, 7, 11, 17, 23):
        print("tame p/marks/rows/kernel-tests/max-q", p, *tame_checks(p))
    print("single-edge triangle digits", triangle_digits())
    print("weight-one next digits, base-three next digits", numerical_obstructions())

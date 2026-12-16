"""Exact integer height checks and finite-ring tests for the joint Jacobi weights."""

from fractions import Fraction
from itertools import product
from math import comb, lcm

from flint import nmod_poly
from sympy import bernoulli, isprime, n_order, primerange


def multiply(left, right):
    coeffs = {}
    for a, u in left.items():
        for b, v in right.items():
            coeffs[a*b] = coeffs.get(a*b, 0) + u*v
    return {h: v for h, v in coeffs.items() if v}


X = {2: 1, 1: -1}
TWO_X_MINUS_ONE = {2: 2, 1: -1}
E0 = multiply(X, TWO_X_MINUS_ONE)
E2 = multiply({1: 2, 2: -1}, E0)
E3 = multiply({1: 3, 3: -1}, E0)
JOINT = multiply({1: 3, 3: -1}, multiply({1: 2, 2: -1}, TWO_X_MINUS_ONE))


def carry_indicator(a, modulus):
    return int(a % modulus + 2*a % modulus < modulus)


def interval_table(operator, size):
    assert all(size % (6*h) == 0 for h in operator)
    w = sum(operator.values())//2
    return [sum(c*carry_indicator((2*j+1)*h, 2*size) for h, c in operator.items())-w
            for j in range(size)]


def height(p, table):
    # Count the grid points in each interval exactly. p is coprime to the interval denominator.
    size = len(table)
    counts = [((j+1)*p-1)//size - (j*p)//size for j in range(size)]
    assert sum(counts) == p-1
    return Fraction(sum(abs(v)*n for v, n in zip(table, counts)), 2*(p-1))


def check_all_heights():
    tables = [interval_table(op, size) for op, size in ((JOINT, 72), (E2, 48), (E3, 72))]
    assert [sum(map(abs, t)) for t in tables] == [272, 64, 136]
    assert all(t == [-v for v in reversed(t)] for t in tables)
    assert tables[0][:36] == [1, 1, -1, 1, 4, 4, 7, 7, 8, 4, 2, 2, -8, -8, -10, -8, -7, -7,
                              -1, -1, 2, 4, 2, 2, -2, -2, -4, -8, -5, -5, -2, -2, -1, 1, -1, -1]
    joint_exceptions, exceptions2, exceptions3, overlap_exceptions = [], [], [], []
    primes = list(primerange(5, 3000))
    for p in primes:
        delta, h2, h3 = [height(p, table) for table in tables]
        d = 2-Fraction(1, p)-delta
        base = 17 if p == 101 else 5
        power = (100*(p-1)*d).__floor__()
        factor = (2+int(p % 3 == 1))*p
        if power <= 0 or base**power <= factor**100:
            joint_exceptions.append(p)
        if h2 > 1:
            exceptions2.append(p)
        if h3 > 1:
            exceptions3.append(p)
        e = p-1
        m1 = 2*((p-1)//3-p//6)
        m2 = 2*((p-1)//4-p//6)
        if m1 + 3*m2 > e:
            overlap_exceptions.append(p)
        # Rebuild the ideal valuation rows without using the interval partition.
        if p < 300:
            for op, bound in zip((JOINT, E2, E3), (delta, h2, h3)):
                w = sum(op.values())//2
                row = [sum(c*carry_indicator(h*i, p) for h, c in op.items())-w for i in range(1, p)]
                assert sum(row) == 0 and Fraction(sum(map(abs, row)), 2*e) == bound
            row0 = [sum(c*carry_indicator(h*i, p) for h, c in E0.items()) for i in range(1, p)]
            assert sum(map(abs, row0)) == 3*m2
    assert joint_exceptions == [5, 11, 13, 17, 23, 29, 41, 47, 53, 89]
    assert exceptions2 == [5, 17]
    assert exceptions3 == [5, 11, 17, 29, 41, 53, 89, 101]
    assert overlap_exceptions == [5, 17]
    for p in joint_exceptions:
        assert all(int(bernoulli(i).p) % p for i in range(2, p-1, 2))
    assert [int(lcm(2, n_order(h, 101))) for h in (2, 3)] == [100, 100]
    assert [int(lcm(2, n_order(h, 157))) for h in (2, 3)] == [52, 78]
    assert [(pow(b, 100, 101**2)-1)//101 for b in (2, 3, 5, 7, 11, 13)] == [92, 85, 60, 64, 74, 78]
    return len(primes)


def test_local(p, ell):
    """Compute single Jacobi root templates; compare products with predicted signs and phases."""
    assert isprime(ell) and (ell-1) % (p*p) == 0
    precision = 3
    modulus = ell**precision
    period = (ell-1)*ell**(precision-1)
    w = next(pow(a, period//(p*p), modulus) for a in range(2, ell)
             if pow(a, (ell-1)//p, ell) != 1)
    z = pow(w, p, modulus)
    lift = {d: pow(d, p, p*p) for d in range(1, p)}
    chi = {d: (1 if pow(d, (p-1)//2, p) == 1 else -1) for d in lift}
    gauss = sum(chi[d]*pow(z, d, modulus) for d in lift) % modulus
    assert gauss**2 % modulus == chi[p-1]*p % modulus
    js = [pow(i, -1, p) for i in lift if carry_indicator(i, p)]
    S = sum(lift[j] for j in js)
    count = 0
    for nu, cusp, pattern in product((0, 1), range(3), range(3)):
        r = 2 if nu else 0
        g = (nu-1, nu-1, nu)[cusp]
        A = (1+nu-2*r, nu-1-2*r, nu-2*r)[cusp]
        norm = pow(p, g, modulus)
        half = A*S*pow(2, -1, p*p)
        if pattern == 0:
            v = {d: 0 for d in lift}
        elif pattern == 1:
            v = {d: pow(d, -1, p) for d in lift}
        else:
            v = {d: sum(t*pow(d, t, p) for t in range(1, p-1, 2)) % p for d in lift}
        tags = {d: sum(v[d*j % p] for j in js) % p for d in lift}
        values = {d: (pow(chi[d]*gauss, g, modulus) * pow(w, half*lift[d], modulus) *
                      pow(z, tags[d]*pow(2, -1, p), modulus)) % modulus for d in lift}
        assert all(values[d]*values[p-d] % modulus == norm for d in lift)
        for op in (JOINT, E2, E3, E0):
            teich = sum(c*lift[h % p] for h, c in op.items())
            if A*S*teich % p:
                assert op == E0
                continue
            twist = (A*S*teich//p)*pow(2, -1, p) % p
            b = sum(op.values())
            sign = chi[p-1]**(b//2)
            for h, c in op.items():
                if c % 2:
                    sign *= chi[h % p]
            sign = sign if g % 2 else 1
            if op == JOINT:
                assert sign == (chi[-3 % p] if g % 2 else 1) and twist == 0
            for d in lift:
                actual = pow(z, -twist*d, modulus)*pow(norm, -(b//2), modulus)
                for h, c in op.items():
                    actual = actual*pow(values[d*h % p], c, modulus) % modulus
                phase = sum(c*tags[d*h % p] for h, c in op.items()) % p
                assert actual**2 % modulus == pow(z, phase, modulus) and pow(actual, p, modulus) == sign % modulus
                assert (not phase) == (actual == sign % modulus)
                if pattern == 1:
                    assert phase == 0
                count += 1
    return count


def exact_jacobi(q, p):
    """Check the divisor row of the full mixed element using genuine character sums at a split prime."""
    assert q % p == 1 and isprime(q)
    root = next(pow(a, (q-1)//p, q) for a in range(2, q) if pow(a, (q-1)//p, q) != 1)
    logs = {pow(root, j, q): j for j in range(p)}
    tags = {a: logs[pow(a, (q-1)//p, q)] for a in range(1, q)}
    counts = [0]*p
    for a in range(2, q):
        counts[(tags[a]+2*tags[(1-a) % q]) % p] += 1
    # All conjugates modulo q^2 distinguish valuation zero from valuation exactly one.
    roots = {d: pow(root, d*q, q*q) for d in range(1, p)}
    vals = {d: sum(c*pow(r, i, q*q) for i, c in enumerate(counts)) % (q*q) for d, r in roots.items()}
    for d, val in vals.items():
        assert val and val*vals[p-d] % (q*q) == q
    for d in roots:
        observed = sum(c*(vals[h*d % p] % q == 0) for h, c in JOINT.items())-1
        predicted = sum(c*carry_indicator(h*d, p) for h, c in JOINT.items())-1
        assert observed == predicted
    return p-1


def missing_weights(p):
    inverses = [0, 1]
    reciprocal_factorials = [1]
    for i in range(2, p-1):
        inverses.append(-(p//i)*inverses[p % i] % p)
        reciprocal_factorials.append(reciprocal_factorials[-1]*inverses[i] % p)
    bernoulli_over_factorial = nmod_poly(reciprocal_factorials, p).inverse_series_trunc(p-2)
    return {p-k for k in range(2, p-2, 2) if not bernoulli_over_factorial[k]}


def check_ball_counts():
    samples = {}
    three_cusp_samples = {}
    irregular_count = 0
    for p in primerange(5, 10000):
        missing = missing_weights(p)
        if not missing:
            continue
        irregular_count += 1
        m = (p-1)//2
        bad = {t for t in range(1, p-1, 2)
               if t in missing or pow(2, t-1, p) == 1 or pow(3, t-1, p) == 1
               or pow(2, t+1, p) == 1 or (pow(3, t, p)-1-pow(2, t, p)) % p == 0}
        j = m//2
        term = 2**j*comb(m, j)**2
        assert term > p**len(bad)
        if p in (37, 101, 157, 683, 4051, 8101, 8317):
            low, high = len(bad), 2*m
            while high-low > 1:
                mid = (low+high)//2
                if p**mid >= term:
                    high = mid
                else:
                    low = mid
            samples[p] = len(bad), high-len(bad)
            log_ceiling = 0
            while 5**log_ceiling < 2*p:
                log_ceiling += 1
            radius = 3*m-log_ceiling
            j3 = 4*m//5
            term3 = 2**j3*comb(m, j3)*comb(radius, j3)
            low, high = len(bad), 2*m
            while high-low > 1:
                mid = (low+high)//2
                if 2*p*p**mid >= term3:
                    high = mid
                else:
                    low = mid
            three_cusp_samples[p] = high-len(bad)
    assert irregular_count == 497
    assert samples == {37: (4, 4), 101: (3, 15), 157: (9, 17), 683: (73, 17),
                       4051: (167, 255), 8101: (173, 606), 8317: (69, 729)}
    assert three_cusp_samples == {37: 8, 101: 25, 157: 32, 683: 71, 4051: 512, 8101: 1083, 8317: 1217}
    p = 157
    operator = multiply({4: 1, 46: 1, 1: -1, 49: -1}, E0)
    for h in (2, 3):
        subgroup = {s*pow(h, k, p) % p for k in range(p) for s in (-1, 1)}
        assert {1, 4, 46, 49} <= subgroup
    row = [sum(a*carry_indicator(h*i, p) for h, a in operator.items()) for i in range(1, p)]
    assert Fraction(sum(map(abs, row)), 2*(p-1)) == Fraction(9, 13)
    for m in range(1, 6):
        actual = sum(1 for a in product(range(-m, m+1), repeat=m) if sum(map(abs, a)) <= m)
        assert actual == sum(2**j*comb(m, j)**2 for j in range(m+1))
    return irregular_count


def check_integral_lift(p):
    """Lift prescribed spectral data to integral combinations in the odd group ring."""
    m = (p-1)//2
    odd = list(range(1, p-1, 2))
    missing = missing_weights(p)
    target = {t: (0 if t == 1 or t in missing else (t*t+2) % p) for t in odd}

    def inverse_transform(values):
        return [sum(values.get(t, 0)*pow(i, -t, p) for t in odd)*pow(m, -1, p) % p
                for i in range(1, m+1)]

    weights = inverse_transform(target)
    assert all(sum(w*pow(i, t, p) for i, w in enumerate(weights, 1)) % p == target[t] for t in odd)
    pending = {t for t in odd if target[t]}
    total = [0]*m
    coefficients = {}
    for b in range(1, p-1):
        js = [pow(i, -1, p) for i in range(1, p) if i+b*i % p < p]
        row = {}
        for t in sorted(pending):
            value = sum(pow(j, t, p) for j in js) % p
            if value:
                row[t] = target[t]*pow(value, -1, p) % p
        if not row:
            continue
        pending.difference_update(row)
        vector = inverse_transform(row)
        coefficients[b] = vector
        for j in js:
            for h, val in enumerate(vector, 1):
                idx = h*j % p
                total[min(idx, p-idx)-1] += val if idx <= m else -val
    assert not pending
    assert all((v-w) % p == 0 for v, w in zip(total, weights))
    if p == 5:
        # At this prime the true Jacobi ratios can be summed in F_691.
        q, ell, z = 691, 11, 3
        values_g = [(-3-2*pow(z, 2*d, ell)+3*pow(z, 3*d, ell)) % ell for d in range(1, p)]
        ratio = {d: values_g[d-1]*pow(values_g[p-d-1], -1, ell) % ell for d in range(1, p)}
        logs = {pow(320, i, q): i for i in range(p)}
        chi = {a: logs[pow(a, (q-1)//p, q)] for a in range(1, q)}
        actual = 1
        for b, vector in coefficients.items():
            exps = [(chi[a]+b*chi[(1-a) % q]) % p for a in range(2, q)]
            vals = {d: sum(pow(z, d*j, ell) for j in exps) % ell for d in range(1, p)}
            for h, val in enumerate(vector, 1):
                actual = actual*pow(vals[h]*pow(vals[p-h], -1, ell), val, ell) % ell
        expected = 1
        for h, (v, w) in enumerate(zip(total, weights), 1):
            actual = actual*pow(pow(ratio[h], p, ell), -((v-w)//p), ell) % ell
            expected = expected*pow(ratio[h], w, ell) % ell
        assert actual == expected and expected != 1


if __name__ == "__main__":
    checked = check_all_heights()
    local = sum(test_local(p, ell) for p, ell in [(5, 101), (7, 197), (11, 727), (13, 677), (37, 5477)])
    rows = sum(exact_jacobi(q, p) for p, q in [(5, 691), (7, 43), (11, 23), (13, 53), (37, 149), (59, 709)])
    lifts = [5, 7, 31, 37, 59, 67, 101, 157]
    for p in lifts:
        check_integral_lift(p)
    balls = check_ball_counts()
    print(f"{checked} height checks, {local} sign and phase comparisons, {rows} actual Jacobi valuations, "
          f"{len(lifts)} integral lifts, all {balls} irregular exponents below 10000 pass the support bound")

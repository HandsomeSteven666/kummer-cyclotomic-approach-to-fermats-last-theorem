"""Verify class characters and local collision examples by exact arithmetic."""

from itertools import combinations
from math import comb, isqrt

from flint import fmpz_mat, fmpz_mod_poly_ctx, nmod_mat
from sympy import bernoulli, factorint, isprime, numer, primerange, primitive_root


def local_data(p, q):
    assert isprime(p) and isprime(q) and (q-1) % p == 0
    e = (q-1)//p
    g = int(primitive_root(q))
    z = pow(g, e, q)
    log = {}
    value = 1
    for j in range(q-1):
        log[value] = j % p
        value = value*g % q
    assert len(log) == q-1 and pow(z, p, q) == 1 and z != 1
    return e, z, log


def class_certificate(p, q, k):
    # Evaluate the class number formula at every odd character at once.
    modulus = p**3
    g = int(primitive_root(p))
    w = pow(g, p*p, modulus)
    coeffs = [pow(g, j, p) for j in range(p-1)]
    poly = fmpz_mod_poly_ctx(modulus)(coeffs)
    weights = range(2, p, 2)
    values = [int(v) for v in poly.multipoint_evaluate(
        [pow(w, j-p, modulus) for j in weights])]
    for j, value in zip(weights, values):
        assert (value % p == 0) == (j != p-1)
        assert (value % (p*p) == 0) == (j == k)
        assert value != 0
    value = sum(a*pow(pow(a, p*p, modulus), k-p, modulus)
                for a in range(1, p)) % modulus
    assert value == values[k//2-1] and int(numer(bernoulli(k))) % p == 0
    e, z, log = local_data(p, q)
    symbol = sum(pow(i, -k, p)*log[(1-pow(z, i, q)) % q]
                 for i in range(1, p)) % p
    assert symbol and pow(z, symbol, q) == pow(
        product_unit(p, q, z, k), e, q)
    return z, value//(p*p), symbol


def product_unit(p, q, z, k):
    value = 1
    for i in range(1, p):
        value = value*pow(1-pow(z, i, q), pow(i, -k, p), q) % q
    return value


def real_exceptions(p, q):
    e, z, log = local_data(p, q)
    nodes = {pow(2-pow(z, i, q)-pow(z, -i, q), -1, q)
             for i in range(1, (p+1)//2)}
    assert len(nodes) == (p-1)//2
    if e == 2:
        a = pow(4, -1, q)
        nonsquares = {x for x in range(1, q) if pow(x, p, q) == q-1}
        assert nodes == {x for x in nonsquares if (x-a) % q in nonsquares}
    exceptional = []
    for y in range(q):
        seen = set()
        for x in nodes:
            if x != y:
                symbol = log[(x-y) % q]
                if symbol in seen:
                    break
                seen.add(symbol)
        else:
            exceptional.append(y)
    return exceptional


def norm_one_exceptions(p, q):
    e, z, log = local_data(p, q)
    nodes = [(pow(z, i, q), pow(1-pow(z, i, q), -1, q)) for i in range(1, p)]
    bad = []
    for param in [*range(q), None]:
        seen = set()
        for t, inv in nodes:
            v = inv if param is None else (t-param)*inv % q
            if v:
                if log[v] in seen:
                    break
                seen.add(log[v])
        else:
            bad.append(param)
    return bad


def bound(q, genus, removed):
    return q+1 > removed and (q+1-removed)**2 > 4*genus**2*q


def check_centers(p):
    spaces = []
    for b in range(1,p):
        pairs = sorted({tuple(sorted((i,(b-i) % p))) for i in range(1,p) if i != b})
        rows = []
        for pair in pairs[1:]:
            row = [0]*(p-1)
            for i in pair:
                row[i-1] += 1
            for i in pairs[0]:
                row[i-1] -= 1
            rows.append(row)
        assert nmod_mat(rows,p).rank() == (p-3)//2
        spaces.append(rows)
    assert all(nmod_mat(left+right,p).rank() == p-3 for left,right in combinations(spaces,2))


def check_pascal_minors():
    divisors = set()
    report = []
    for h in range(1,6):
        values = []
        for rest in combinations(range(1,2*h-2),h-1):
            if any(a > 2*j-3 for j,a in enumerate(rest,2)):
                continue
            columns = (0,)+rest
            rows = [[comb(2*i-1,a) for a in columns] for i in range(1,h+1)]
            det = int(fmpz_mat(rows).det())
            assert 0 < det <= 2**(h*h)
            divisors.update(factorint(det))
            values.append(det)
        report.append((len(values),max(values)))
    assert divisors == {2,3,5,7,11,13,17,29,31}
    assert report == [(1,1),(1,2),(2,16),(5,272),(14,11648)]
    assert all(int(numer(bernoulli(k))) % p for p in primerange(5,37) for k in range(2,p-1,2))
    print("Pascal minors (count, maximum):", report)


if __name__ == "__main__":
    for prime in (5,7,11,17,37):
        check_centers(prime)
    check_pascal_minors()
    small = {p: [k for k in range(2, p-1, 2) if int(numer(bernoulli(k))) % p == 0]
             for p in primerange(5, 211) if isprime(2*p+1)}
    assert len(small) == 13 and {p:k for p,k in small.items() if k} == {131:[22]}
    for p, q, k in [(67,269,58),(131,263,22),(233,467,84),
                    (293,587,156),(2647,10589,1172),(2767,11069,2528)]:
        e = (q-1)//p
        cert = class_certificate(p, q, k)
        if p == 67:
            assert real_exceptions(p, q) == []
        elif e == 2:
            limit = isqrt(p)+1
            assert any((m*pow(2,k,p)-n) % p == 0 and e*(4*m+2*abs(n)) < p-7
                       for m in range(1,limit+1) for n in range(-limit,limit+1) if n)
            assert bound(q, (e-1)**2, 2*e*e+4*e)
            assert q+2 > 48 and (q+2-48)**2 > 121*q
            assert set(real_exceptions(p, q)) == {0,pow(4,-1,q),pow(8,-1,q)}
            assert norm_one_exceptions(p, q) == []
        else:
            assert bound(q, (2*e-1)**2, 6*e*e+8*e)
            assert real_exceptions(p, q) == []
        print(f"p={p} q={q} e={e} k={k} (z, class digit, symbol)={cert}")

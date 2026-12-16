"""Fixed-center collisions at two signs, with a discriminant certificate."""

import argparse
import bz2
from math import comb, gcd
from tempfile import TemporaryDirectory
from urllib.request import ProxyHandler, Request, build_opener

from flint import fq_default_ctx, nmod_poly
from sympy import bernoulli, factorint, isprime, primitive_root

from verify_opposite_two_weights import double_weight_primes
from verify_kummer_point_count_descent import AUTHOR_ARCHIVE, build_engine, proof_primitives, read_unit


def mixed_shape(p, d, tau):
    m = d//2
    c = pow(2, d, p)-1
    return nmod_poly([comb(d, 2*j)*(c*pow(tau, m-j, p)-1) % p
                      for j in range(m+1)], p)


def pair_witness(p, poly):
    seen = {}
    for x in range((p+1)//2):
        if x == 1:
            continue
        value = int(poly(x*x % p))
        if value in seen:
            return seen[value], x
        seen[value] = x
    raise AssertionError("No fixed-center collision")


def check_small():
    indices = double_weight_primes()+[(631, (80, 226))]
    largest = 0
    phases = 0
    for p, weights in indices:
        # z -> -z has the same squared shift tau.
        for d in weights:
            for z in range((p+1)//2):
                tau = z*z % p
                t = (1-z)*pow(2, -1, p) % p
                # Direct label sums in the original coordinates.
                c = pow(2, d, p)-1
                seen = {}
                for i in range(2, p):
                    j = (1-i) % p
                    if i > j:
                        continue
                    value = (c*(pow(i-t, d, p)+pow(j-t, d, p))
                             -pow(i, d, p)-pow(j, d, p)) % p
                    if value in seen:
                        a = seen[value]
                        shape = mixed_shape(p, d, tau)
                        x, y = (2*i-1)**2 % p, (2*a-1)**2 % p
                        assert x != y and x != 1 and y != 1 and shape(x) == shape(y)
                        largest = max(largest, i)
                        break
                    seen[value] = i
                else:
                    raise AssertionError((p, d, tau))
                phases += 1
    return phases, largest


def consecutive_basis(count, p):
    x = nmod_poly([0, 1], p)
    product = nmod_poly([1], p)
    for i in range(count):
        product *= x-i
    return [(product//(x-i))*pow(int(product.derivative()(i)), -1, p)
            for i in range(count)]


def branch_obstruction(poly, basis, p):
    derivative = poly.derivative()
    # Interpolate Res_X(H'(X), H(X)-Y), of degree m-1 in Y.
    result = nmod_poly([], p)
    for i, lagrange in enumerate(basis):
        result += lagrange*int(derivative.resultant(poly-i))
    return int(result.discriminant())*int(result(int(poly[0]))) % p


def interpolate(values, p):
    size = len(values)
    factorial = [1]
    for i in range(1, size):
        factorial.append(factorial[-1]*i % p)
    nodes = []
    for i, value in enumerate(values):
        denom = factorial[i]*factorial[size-1-i]*(-1)**((size-1-i) % 2)
        nodes.append((nmod_poly([-i, 1], p), nmod_poly([value*pow(denom, -1, p) % p], p)))
    while len(nodes) > 1:
        parents = []
        for i in range(0, len(nodes)-1, 2):
            a, u = nodes[i]
            b, v = nodes[i+1]
            parents.append((a*b, u*b+v*a))
        if len(nodes) % 2:
            parents.append(nodes[-1])
        nodes = parents
    return nodes[0][1]


def check_large(p, d):
    assert isprime(p) and int(bernoulli(d).p) % p == 0 and gcd(d, p-1) == 2
    m = d//2
    delta = d-2
    margin = p+1-7*delta
    assert margin > 0 and margin**2 > (delta-1)**2*(delta-2)**2*p
    bound = m*(m-1)**2
    assert bound+3 < p and pow(2, d, p) != 2
    basis = consecutive_basis(m, p)
    def evaluate(tau):
        return branch_obstruction(mixed_shape(p, d, tau), basis, p)
    obstruction = interpolate([evaluate(i) for i in range(bound+1)], p)
    assert not obstruction.is_zero()
    assert all(int(obstruction(i)) == evaluate(i) for i in (0, 1, bound+1, bound+2, p-1))
    x = nmod_poly([0, 1], p)
    linear = obstruction.gcd(x.pow_mod(p, obstruction)-x)
    roots = [int(r) for r, multiplicity in linear.roots()]
    assert len(roots) == linear.degree()
    exceptional = []
    for tau in sorted(roots):
        assert evaluate(tau) == 0
        if pow(tau, (p-1)//2, p) not in (0, 1):
            continue
        poly = mixed_shape(p, d, tau)
        x1, x2 = pair_witness(p, poly)
        assert x1*x1 % p != x2*x2 % p and x1 != 1 and x2 != 1
        exceptional.append((tau, x1, x2))
    print(p, d, "degree", obstruction.degree(), "rational roots", len(roots),
          "square exceptions", len(exceptional), "max witness", max((y for _, _, y in exceptional), default=0))
    return exceptional


def check_631():
    p = 631
    ell, z = 6311, 1200
    assert isprime(ell) and pow(z, p, ell) == 1 and z != 1
    log = {pow(z, j, ell): j for j in range(p)}
    row = [log[pow(1-pow(z, i, ell), 10, ell)] for i in range(1, p)]
    assert all(sum(v*pow(i, -k, p) for i, v in enumerate(row, 1)) % p
               for k in range(2, p-1, 2))
    assert (pow(2, p-1, p*p)-1)//p == 527
    for ell, f, counts, expected in (
        (43, 3, [128, 2], [(1, 0, 0), (12, 41, 5)]),
        (3604273, 1, [5714, 18, 2], [(1878006,), (1,)]),
        (6311, 1, [12, 2], None),
    ):
        assert isprime(ell)
        field = fq_default_ctx(ell, f, 'w')
        g = field.gen() if f > 1 else field(int(primitive_root(ell)))
        group = ell**f-1
        assert all(g**(group//q) != 1 for q in factorint(group))
        e = group//p
        xi = g**e
        if expected:
            actual = []
            for k in (80, 226):
                unit = field.one()
                for i in range(1, p):
                    unit *= (1-xi**i)**pow(i, -k, p)
                actual.append(tuple((unit**e).to_list()))
            assert actual == expected
        def invert(t):
            return None if t*xi == 1 else (xi-t)/(t*xi-1)
        candidates = [invert(g**(p*j)) for j in range(e)]+[-xi, -1/xi]
        assert len(candidates) == counts[0]
        for i, count in enumerate(counts[1:], 2):
            root = xi**i
            def valid(r):
                a, b = (field.one(), root) if r is None else (r+root, 1+r*root)
                return not a or not b or (a/b)**e == 1
            candidates = [r for r in candidates if valid(r)]
            assert len(candidates) == count
        assert field.one() in candidates and -field.one() in candidates
        print(ell, "degree", f, "symbol of 2", (field(2)**e).to_list(), "candidate counts", counts)


def check_large_exponents():
    with TemporaryDirectory() as folder:
        binary = build_engine(folder, "g++")
        for p, k, e, expected, fermat in ((362903, 28, 2, 634899, 204974),
                                         (305065927, 32, 16, 4603909190, 148129320)):
            q = e*p+1
            _, xi, generator, _ = proof_primitives(p, q, 1)
            width = (p.bit_length()+1)//2
            unit = read_unit(binary, p, q, xi, k, generator, width)
            assert unit == read_unit(binary, p, q, xi, k, pow(generator, -1, p), width+1)
            assert pow(unit, e, q) == expected != 1 and pow(2, e, q) != 1
            assert (pow(2, p-1, p*p)-1)//p == fermat
            powers = {pow(int(primitive_root(q)), p*j, q) for j in range(e)}
            possible = {None if t*xi % q == 1 else (xi-t)*pow(t*xi-1, -1, q) % q
                        for t in powers} | {-xi % q, -pow(xi, -1, q) % q}
            w = xi*xi % q
            def allowed(r):
                a, b = (1, w) if r is None else ((r+w) % q, (1+r*w) % q)
                return not a or not b or a*pow(b, -1, q) % q in powers
            assert len(possible) == e+2 and {r for r in possible if allowed(r)} == {1, q-1}
            print(p, "root", xi, "unit", unit, "symbol", expected, "candidates", e+2, 2)


def check_near_top():
    for p, d, roots in ((2294797, 24, 12), (657931, 26, 26), (151628697551, 34, 34)):
        assert isprime(p) and bernoulli(d).p % p == 0
        assert gcd(d,p-1) == roots and pow(2,d,p) != 2
        margin = p+1-7*(d-2)
        assert margin > 0 and margin**2 > (d-3)**2*(d-4)**2*p
        eta = pow(int(primitive_root(p)), (p-1)//roots, p)
        assert pow(eta,d,p) == 1 and eta not in (1,p-1)
    print("Rational directions at infinity confirmed at three irregular weights")
    for p, e in ((16843, 2), (2124679, 2), (305065927, 4)):
        d = p-1-e
        margin = p+1-14*(4*e-2)
        assert margin > 0 and margin**2 > 4*(4*e-3)**4*p
        c = pow(2, d, p)-1
        for t in (0, 1, (p+1)//2, 2, 3, 11):
            u = (1-2*t) % p
            seen = {}
            for x in range((p+1)//2):
                if x in {1, p-1, u, -u % p}:
                    continue
                i = (x+1)*pow(2, -1, p) % p
                raw = (c*(pow(i-t,d,p)+pow(1-i-t,d,p))-pow(i,d,p)-pow(1-i,d,p)) % p
                value = (c*(pow(u+x,-e,p)+pow(u-x,-e,p))-pow(1+x,-e,p)-pow(1-x,-e,p)) % p
                assert raw == pow(2,e,p)*value % p
                if value in seen:
                    assert (x*x-seen[value]**2) % p != 0
                    break
                seen[value] = x
            else:
                raise AssertionError((p, e, t))
    p, k = 2124679, 701898
    delta = k-(p-3)
    assert (p-1)//gcd(delta,p-1) == 1062339 and 2*delta % (p-1) == 1403800
    assert gcd(p-1,k) == 6 and gcd(p-1,p-3) == 2
    print("Near-top bound and rational reduction confirmed at three primes")


def check_three_weights():
    for p, k, j, t, h, sizes in (
        (491, 292, 338, 2, 3, (193, 188, 245)),
        (617, 20, 174, 2, 4, (243, 250, 308)),
        (647, 236, 242, 2, 3, (255, 243, 323)),
    ):
        assert gcd(k//2,j//2) == 1
        assert all(bernoulli(w).p % p == 0 and pow(2,w,p) != 2 for w in (k,j))
        def row(i, w, shift):
            c = pow(2,w,p)-1
            return (c*(pow(i-shift,w,p)+pow(1-i-shift,w,p))-pow(i,w,p)-pow(1-i,w,p)) % p
        pairs = [(row(i,k,t),row(i,j,h)) for i in range(2,(p+1)//2+1)]
        assert (len({a for a,b in pairs}),len({b for a,b in pairs}),len(set(pairs))) == sizes
        assert len(set(pairs)) == (p-1)//2
    print("Three-weight injectivity examples confirmed at 491, 617, 647")


def check_author_rows():
    from verify_second_case_depth_sparse import table_prefix
    rows, _, _ = table_prefix(362903)
    assert rows[362903] == [28]
    # Verified bit positions of adjacent bzip2 block headers in indices.txt.
    first = 87789404*8+494398
    last = 87789404*8+3148636
    lo, hi = first//8, (last-1)//8
    req = Request(AUTHOR_ARCHIVE, headers={"Range": f"bytes={lo}-{hi}"})
    with build_opener(ProxyHandler({})).open(req, timeout=45) as response:
        assert response.status == 206 and response.headers["Content-Range"].startswith(f"bytes {lo}-{hi}/")
        block = response.read()
    count = last-first
    bits = (int.from_bytes(block, "big") >> (8*(hi+1)-last)) % (1 << count)
    assert bits >> (count-48) == 0x314159265359
    crc = (bits >> (count-80)) % (1 << 32)
    stream = (((int.from_bytes(b"BZh9", "big") << count | bits) << 48 | 0x177245385090) << 32) | crc
    pad = -count % 8
    decoded = bz2.decompress((stream << pad).to_bytes((112+count+pad)//8, "big"))
    lines = decoded.splitlines()[1:-1]
    i = lines.index(b"305065927 32")
    assert lines[i-1:i+2] == [b"305065903", b"305065927 32", b"305065973 242964208"]
    print("Author rows confirmed at 362903 and 305065927")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--author-table", action="store_true")
    args = parser.parse_args()
    print("Small square shifts and largest label:", check_small())
    for p, d in ((362903, 28), (305065927, 32)):
        print("Exceptional witnesses:", check_large(p, d))
    check_631()
    check_near_top()
    check_three_weights()
    check_large_exponents()
    if args.author_table:
        check_author_rows()

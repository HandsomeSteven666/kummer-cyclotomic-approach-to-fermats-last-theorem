"""Exact Frobenius counts for side-power tests at primes q = 6p + 1."""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import gcd
import numpy as np
from sympy import isprime, primerange, primitive_root
from sympy.ntheory.modular import crt


# A pair denotes a + b*w, where w**2 + w + 1 = 0.
UNITS = [(1, 0), (0, 1), (-1, -1), (-1, 0), (0, -1), (1, 1)]
MINUS = (-1, 0)
OMEGA = (0, 1)


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def neg(x):
    return -x[0], -x[1]


def mul(x, y):
    a, b = x
    c, d = y
    return a*c-b*d, a*d+b*c-b*d


def norm(x):
    a, b = x
    return a*a-a*b+b*b


def integral_quotient(x, y):
    a, b = y
    v = mul(x, (a-b, -b))
    d = norm(y)
    if any(t % d for t in v):
        return None
    return tuple(t//d for t in v)


def prime_labels():
    representatives = set()
    for a, b in product(range(-10, 11), repeat=2):
        n = norm((a, b))
        if n > 64:
            continue
        if isprime(n) or (b == 0 and isprime(abs(a)) and abs(a) % 3 == 2):
            representatives.add(max(mul((a, b), unit) for unit in UNITS))
    return sorted(representatives, key=lambda v: (norm(v), v))


def factor(value, primes):
    x = value
    factors = Counter()
    for prime in primes:
        while (quotient := integral_quotient(x, prime)) is not None:
            x = quotient
            factors[prime] += 1
    j = UNITS.index(x)
    factors[MINUS] = j//3
    factors[OMEGA] = j % 3
    check = (1, 0)
    for label, power in factors.items():
        for _ in range(power):
            check = mul(check, label)
    assert check == value
    return factors


def candidate_rows():
    primes = prime_labels()
    rows = []
    for u, v in combinations_with_replacement(UNITS, 2):
        coords = (add((6, 0), add(neg(u), v)),
                  add((6, 0), add(u, neg(v))),
                  neg(add((6, 0), add(u, v))))
        if len({mul(x,x) for x in coords}) < 3:
            continue
        factorizations = [factor(x, primes) for x in coords]
        ratios = []
        for f in factorizations[1:]:
            row = f.copy()
            row.subtract(factorizations[0])
            ratios.append(row)
        rows.append((u, v, *ratios))
    assert len(rows) == 15
    return rows


def affine_forms(rows, order):
    fixed, trivial = (MINUS, OMEGA) if order == 2 else (OMEGA, MINUS)
    labels = sorted({v for _, _, a, b in rows for f in (a,b)
                     for v, exponent in f.items() if exponent % order}
                    - {fixed, trivial})
    forms = [f for _, _, a, b in rows for f in (a,b)]
    matrix = np.array([[f[v] % order for f in forms] for v in labels], dtype=np.int16)
    offsets = np.array([f[fixed] % order for f in forms], dtype=np.int16)
    return labels, matrix, offsets


def half_table(matrix, order):
    table = np.zeros((1, matrix.shape[1]), dtype=np.int16)
    for row in matrix:
        table = np.concatenate([(table+i*row) % order for i in range(order)])
    return table


def frobenius_histogram(rows, order):
    labels, matrix, offsets = affine_forms(rows, order)
    midpoint = len(labels)//2
    left = half_table(matrix[:midpoint], order)
    right = half_table(matrix[midpoint:], order)
    powers = 1 << np.arange(len(rows), dtype=np.int64)
    counts = np.zeros(1 << len(rows), dtype=np.int64)
    for values in left:
        phases = (right+values+offsets) % order
        a, b = phases[:, ::2], phases[:, 1::2]
        if order == 2:
            admissible = (a == 0) & (b == 0)
        else:
            admissible = (a != 0) & (b != 0) & (a != b)
        masks = admissible @ powers
        counts += np.bincount(masks, minlength=len(counts))
    assert int(counts.sum()) == order**len(labels)
    return labels, counts


def densities(rows):
    labels2, counts2 = frobenius_histogram(rows, 2)
    labels3, counts3 = frobenius_histogram(rows, 3)
    # Subset sums give all cubic assignments whose possible cells avoid
    # a given set of surviving quadratic cells.
    partial = counts3.copy()
    for k in range(len(rows)):
        grouped = partial.reshape(-1, 2, 1 << k)
        grouped[:,1,:] += grouped[:,0,:]
    joint = sum(int(a)*int(b) for a,b in zip(counts2, partial[::-1]))
    total = int(counts2.sum())*int(counts3.sum())
    print('prime labels (square, cube)', labels2, labels3)
    print('quadratic alone', int(counts2[0]), int(counts2.sum()),
          'cubic alone', int(counts3[0]), int(counts3.sum()))
    print('joint exact obstruction',joint,total,Fraction(joint,total))
    return joint, total


def power_pairs(p, q):
    e = (q-1)//p
    gen = pow(int(primitive_root(q)),p,q)
    vals = [0]+[p*pow(gen,i,q) % q for i in range(e)]
    pairs = []
    for a,b in combinations_with_replacement(vals,2):
        if sum(pow(t,p,q) for t in (1+a-b,1-a+b,a+b-1)) % q == 0:
            pairs.append((a,b))
    return pairs


def evaluate(v, w, q):
    return (v[0]+w*v[1]) % q


def residue_masks(rows, p, q):
    w = pow(int(primitive_root(q)), (q-1)//3, q)
    masks = [0,0]
    for j,(_,_,a,b) in enumerate(rows):
        ratios = []
        for f in (a,b):
            t = 1
            for v,k in f.items():
                t = t*pow(evaluate(v,w,q),k,q) % q
            ratios.append(t)
        if all(pow(t,3*p,q)==1 for t in ratios):
            masks[0] |= 1 << j
        if {pow(t,2*p,q) for t in ratios} == {w,w*w % q}:
            masks[1] |= 1 << j
    return masks


def verify_primes(rows):
    counts = Counter()
    examples = {}
    for p in primerange(37,10000):
        q = 6*p+1
        if not isprime(q):
            continue
        a,b = residue_masks(rows,p,q)
        pairs = power_pairs(p,q)
        assert (a & b).bit_count() == len(pairs)
        key = bool(a), bool(b), bool(pairs)
        counts[key] += 1
        examples.setdefault(key,(p,q))
    print('sixth powers, prime exponents under 10000', counts, examples)
    assert sum(counts.values()) == 317
    assert counts[True,True,True] == 171 and counts[True,True,False] == 117


def verify_integer_starts(rows):
    from verify_fermat_root_differences_and_split_support import irregular_weights
    from verify_hasse_reflection_centres import moments, pivot_minors

    for p in (101,3407,4003,84067):
        q = 6*p+1
        assert isprime(q) and not power_pairs(p,q)
        a,b = residue_masks(rows,p,q)
        assert a and b and not a & b
        weights = sorted(irregular_weights(p))
        rank = 2*len(weights)
        xi, symbols = moments(p,q)
        active = sum(x!=0 for x in symbols[1:])
        readings = [symbols[k//2] for k in weights]
        fermat = (pow(2,p-1,p*p)-1)//p
        assert all(x%p for x in pivot_minors(rank)) and active > rank**4
        assert all(readings) and fermat
        print('integer start',p,q,xi,weights,readings,active,
              a.bit_count(),b.bit_count(),fermat)


def fifth_root(value, q, digits, residue=None):
    if value%q==0:
        v = 0
        while value and value%q==0:
            value //= q
            v += 1
        assert value and v%5==0 and v<digits
        return q**(v//5)*fifth_root(value,q,digits-v)
    roots = [r for r in range(1,q) if pow(r,5,q)==value%q
             and (residue is None or r==residue)]
    modulus = q
    for _ in range(1,digits):
        next_mod = modulus*q
        if q == 5:
            roots = [z for r in roots for z in (r+j*modulus for j in range(q))
                     if pow(z,5,next_mod)==value%next_mod]
        else:
            roots = [r+modulus*((value-r**5)//modulus*pow(5*r**4,-1,q)%q)
                     for r in roots]
        modulus = next_mod
    assert roots
    return roots[0]


def verify_prescribed_support():
    from verify_hasse_reflection_centres import moments

    p,h = 5,3
    assert not power_pairs(p,11) and (5,4) in power_pairs(p,41)
    assert moments(5,11)[1][1] and all(not any(moments(5,q)[1][1:]) for q in (211,281))
    u = 11*211**2*281**2
    n = p**h*u
    s = n**p//p
    moduli, m_values, v_values = [], [], []
    phases = {}
    for q,i,j in ((211,1,2),(281,3,1)):
        xi = pow(int(primitive_root(q)),(q-1)//5,q)
        phases[q] = pow(xi,i,q),pow(xi,j,q)
    for q in (2,5,11,41,211,281):
        digits = 24
        if q in (5,11,211,281):
            a,b = 1,s-1
            r = fifth_root((a**5+b**5)//(5*s),q,digits,
                           phases[q][1] if q in phases else None)
            c = -n*r
        elif q==41:
            a,b = s*(1+q),-q*s
            c = fifth_root(-a**5-b**5,q,digits,residue=4*s%q)
        else:
            a,b = -s,2*s
            c = fifth_root(-a**5-b**5,q,digits)
        m_values.append(fifth_root(a+c,q,digits-6,1 if q in phases else None))
        v_values.append(fifth_root(b+c,q,digits-6,-phases[q][0]%q if q in phases else None))
        moduli.append(q**(digits-10))
    m = int(crt(moduli,m_values)[0])
    v, period = map(int,crt(moduli,v_values))
    for _ in range(300):
        a,b,c = (s+m**5-v**5)//2,(s-m**5+v**5)//2,(m**5+v**5-s)//2
        if gcd(a,b)==gcd(b,c)==gcd(c,a)==1:
            break
        v += period
    else:
        raise AssertionError('primitive lifts')
    assert a+c==m**5 and b+c==v**5 and p*(a+b)==n**5
    assert c%n==0 and gcd(c//n,p*u)==1
    cofactor,rem = divmod(a**5+b**5,p*s)
    assert rem==0 and cofactor!=(-c//n)**5
    assert all((cofactor-(-c//n)**5)%q**2==0 for q in (2,5,11,41,211,281))
    for q,(i,j) in phases.items():
        assert (-v*pow(m,-1,q))%q==i and (-c//n*pow(m,-4,q))%q==j
    print('prescribed support and independent phases','forced 11, avoided 41, u/Z0 = 11')


if __name__ == '__main__':
    rows = candidate_rows()
    assert densities(rows) == (5994129600,13060694016)
    verify_primes(rows)
    verify_integer_starts(rows)
    verify_prescribed_support()

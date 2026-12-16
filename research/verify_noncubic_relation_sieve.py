"""Local tests for rational p-power relations among the three noncubic values."""
from argparse import ArgumentParser
from itertools import combinations
from sympy import isprime, primitive_root


TABLE = {
    11: ((353, 419), (419, 683)), 17: ((647, 953), (409, 919)),
    37: ((3257, 6143), (223, 1777)), 59: ((9677, 13217), (3187, 4957)),
    67: ((7103, 19163), (1609, 2011)), 101: ((6263, 32321), (9091, 9697)),
    149: ((47681, 51257), (1789, 10729)), 157: ((62801, 67511), (5653, 7537)),
}


def relation_lines(p, q, case):
    """None denotes an unrestricted prime. Include every unit-coordinate point."""
    k = (q-1)//p
    assert q % p == 1 and k % p and isprime(q)
    generator = int(primitive_root(q))
    root = pow(generator, k, q)
    logs = {pow(root, e, q): e for e in range(p)}
    coset = 1 if case == 'I' else p
    sides = [coset*pow(generator, p*j, q) % q for j in range(k)]
    powers = [pow(x,p,q) for x in range(q)]
    count, lines = 0, set()
    nu = 2 if p % 6 == 1 else 1
    weights = (1, 1, 1) if case == 'I' else (1, 1, p)
    for u in sides:
        for v in sides:
            coords = ((1+u-v) % q, (1-u+v) % q, (u+v-1) % q)
            if not all(coords) or sum(powers[x] for x in coords) % q:
                continue
            s = sum(coords)
            assert len({pow(weight*(s-i),k,q) for i,weight in zip(coords,weights)}) == 1
            count += 1
            values = []
            for i,j,l in (coords, coords[1:]+coords[:1], coords[2:]+coords[:2]):
                denom = p*j*l*(s-i)*pow(j*j+j*l+l*l,nu,q) % q
                numerator = (powers[(s-i)%q]+powers[i]) % q
                if not denom or not numerator:
                    return count, None
                values.append(logs[pow(numerator*pow(denom,-1,q),k,q)])
            x,y = ((values[i]-values[2]) % p for i in range(2))
            if x == y == 0:
                return count, None
            # A coefficient pair (1,t) or (0,1), denoted by t or p.
            lines.add(-x*pow(y,-1,p) % p if y else p)
    return count, lines


def search(p, case, limit):
    good = []
    for k in range(2, limit+1, 2):
        q = k*p+1
        if k % p == 0 or not isprime(q):
            continue
        count, lines = relation_lines(p,q,case)
        if count and lines is not None:
            good.append((q,count,lines))
            for old in good[:-1]:
                if not old[2] & lines:
                    return [old, good[-1]]
            if len(good) >= 3:
                for x,y in combinations(good[:-1],2):
                    if not x[2] & y[2] & lines:
                        return [x,y,good[-1]]
    return good[:3]


def direct_lines(p, q, case):
    """Enumerate with b=1 and evaluate the integral polynomial itself."""
    from verify_fermat_coordinate_sum_and_exterior_factors import forms, evaluate
    form = forms(p)[1]
    g = int(primitive_root(q))
    k = (q-1)//p
    roots = {}
    for c in range(1,q):
        roots.setdefault(pow(c,p,q), []).append(c)
    lines, count = set(), 0
    tests = [pow(g,k*e,q) for e in range(p)]
    weights = (1,1,p if case == 'II' else 1)
    for a in range(1,q):
        for c in roots.get((-1-pow(a,p,q)) % q, ()):
            coords = (a,1,c)
            sides = [(sum(coords)-x)*w % q for x,w in zip(coords, weights)]
            if not all(sides) or len({pow(x,k,q) for x in sides}) != 1:
                continue
            count += 1
            values = [evaluate(form,j,l,q) for j,l in ((1,c),(c,a),(a,1))]
            assert all(values)
            x,y,z = [tests.index(pow(v,k,q)) for v in values]
            assert (x-z) % p or (y-z) % p
            lines.update(t for t in range(p) if (x-z+t*(y-z)) % p == 0)
            if (y-z) % p == 0:
                lines.add(p)
    return count, lines


def verify_table():
    for p, pairs in TABLE.items():
        for case, pair in zip(('I','II'), pairs):
            data = [relation_lines(p,q,case) for q in pair]
            assert all(count > 0 and lines for count, lines in data)
            assert data[0][1].isdisjoint(data[1][1])
            if p in (11,37):
                for q,result in zip(pair,data):
                    assert direct_lines(p,q,case) == result
            print(p, case, pair, 'point counts', *(count for count,_ in data))


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('primes', nargs='*', type=int, default=[37,67,149])
    parser.add_argument('--limit', type=int, default=160)
    parser.add_argument('--verify-table', action='store_true')
    args = parser.parse_args()
    if args.verify_table:
        verify_table()
    else:
        for p in args.primes:
            for case in ('I','II'):
                print(p,case,search(p,case,args.limit),flush=True)

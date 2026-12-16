"""A quadratic-character obstruction for p-divisibility of nonzero phase multiplicities."""
import argparse
from itertools import combinations
import json
from pathlib import Path

from flint import nmod_poly
from sympy import primerange


def test_polynomial(p):
    coefficients = [0]*(p+1)
    inverses = [0, 1]
    squares = {a*a % p for a in range(1, (p+1)//2)}
    cubic = (0, 1, -1) if p % 4 == 1 else (2, -1, -1)
    for a in range(1, p):
        if a >= 2:
            inverses.append(-((p//a)*inverses[p % a]) % p)
        v = inverses[a] if a in squares else -inverses[a]
        coefficients[a] += v*cubic[a % 3]
        coefficients[a+1] -= v*cubic[(a+2*p) % 3]
    return nmod_poly(coefficients, p)


def scalar_test(p):
    poly = test_polynomial(p)
    x = nmod_poly([0, 1], p)
    linear = poly.gcd(x**p - x)
    roots = {int(r) for r, m in linear.roots() if r}
    admissible = {r for r in roots if r != p-1 and (r*r+r+1) % p}
    def rotate(r):
        return (-1-pow(r, -1, p)) % p
    surviving = sorted(r for r in admissible if
                       rotate(r) in admissible and rotate(rotate(r)) in admissible)
    return len(admissible), surviving


def direction_test(p):
    x = nmod_poly([0, 1], p)
    inverses = [0, 1]
    for a in range(2, p):
        inverses.append(-((p//a)*inverses[p % a]) % p)
    fermat = nmod_poly([(-v if a % 2 == 0 else v) for a, v in enumerate(inverses)], p)
    candidates = [int(r) for r, _ in fermat.gcd(x**p-x).roots()
                  if int(r) not in (0, p-1) and (int(r)**2+int(r)+1) % p]
    squares = {a*a % p for a in range(1, (p+1)//2)}
    def chi(a):
        return 0 if a % p == 0 else 1 if a % p in squares else -1
    def canonical(row):
        for value in row:
            if value:
                return tuple(w*pow(value, -1, p) % p for w in row)
        return (0, 0, 0)
    palette = {canonical((chi(v), chi(-u), chi(u-v)))
               for u,v in [(1, j) for j in range(p)]+[(0, 1)]}
    def cross(a, b):
        return tuple((a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3]) % p for i in range(3))
    planes = {canonical(cross(a, b)) for a,b in combinations(palette,2)}
    W = test_polynomial(p)
    counts = [0,0,0,0]
    singular = []
    for r in candidates:
        edges = [r, (-1-pow(r,-1,p)) % p, -pow(1+r,-1,p) % p]
        assert all((pow(a+1,p,p*p)-pow(a,p,p*p)-1) % (p*p)==0 for a in edges)
        z = canonical(tuple(int(W(a))*pow(1+a+a*a, -1, p) % p for a in edges))
        if not any(z):
            d = 0
        elif z in palette:
            d = 1
        elif any(sum(v*w for v,w in zip(z, L)) % p == 0 for L in planes):
            d = 2
        else:
            d = 3
        counts[d] += 1
        if d <= 1:
            singular.append(r)
    return counts, sorted(singular)


def recurrence_check(p):
    """Independently compute (x d/dx)^(h-1) x/(1-x) in the quadratic algebra."""
    x = nmod_poly([0, 1], p)
    modulus = x*x+x+1
    h = (p-1)//2
    num = x
    for j in range(1, h):
        num = x*((1-x)*num.derivative()+j*num)
    fast = test_polynomial(p)
    one = nmod_poly([1], p)
    for t in range(1, p-1):
        if not (1+t+t*t) % p:
            continue
        a, b = (x*t) % modulus, (x*x*t) % modulus
        den_a, den_b = (one-a).pow_mod(h, modulus), (one-b).pow_mod(h, modulus)
        left = num.compose_mod(a, modulus)*den_b - (-1)**h*num.compose_mod(b, modulus)*den_a
        scalar = x-x*x if h % 2 == 0 else one
        right = scalar*int(fast(t))*den_a*den_b
        assert ((1+t+t*t)*left-right) % modulus == 0


def cubic_exception():
    p, k = 3511, 1170
    rho = pow(2, k, p)
    assert rho == 2754 and (1+rho+rho*rho) % p == 0
    char_three = (0,1,-1)
    def period(a):
        return sum(i*char_three[(a+i*p) % 3] for i in range(3))
    bernoulli = [sum(period(a)*pow(a, j, p) for a in range(1,p)) % p
                 for j in (k, 2*k)]
    def derivative(x):
        total = sum(pow(a, k-1, p)*pow(x, a, p) for a in range(1,p))
        return total*pow(1-pow(x, p, p), -1, p) % p
    edge = [1, p-2, (p-1)//2]
    values = [(derivative(rho*t % p)-derivative(rho*rho*t % p)) % p for t in edge]
    assert bernoulli == [1439, 2198] and values == [0, 2356, 1155]
    assert all(bernoulli) and values[1] and (values[1]+values[2]) % p == 0
    return dict(p=p, k=k, rho=rho, three_B1=bernoulli, edges=edge, readings=values)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=5000)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--small-check", action="store_true")
    parser.add_argument("--directions", action="store_true")
    args = parser.parse_args()
    rows = []
    if args.small_check:
        for p in primerange(11, 100):
            recurrence_check(p)
    if args.directions:
        totals = [0,0,0,0]
        low = []
        primes = 0
        for p in primerange(11, args.limit+1):
            primes += 1
            counts, singular = direction_test(p)
            totals = [a+b for a,b in zip(totals,counts)]
            if singular:
                low.append([p,singular])
        result = dict(lower=11,upper=args.limit,primes=primes,
                      counts_by_lower_bound=totals,at_most_one=low)
        if args.limit >= 3511:
            result["cubic_exception"] = cubic_exception()
            assert [3511, [1, 1755, 3509]] in low
        if args.output:
            args.output.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
        print(json.dumps(result))
        raise SystemExit(0)
    for p in primerange(11, args.limit+1):
        count, surviving = scalar_test(p)
        rows.append([p, count, surviving])
    result = dict(lower=11, upper=args.limit, primes=len(rows),
                  one_edge_candidates=sum(r[1] for r in rows),
                  exceptional=[r for r in rows if r[2]],
                  after_fermat_mod_p_squared=[
                    [p, t] for p, _, surviving in rows for t in surviving
                    if (pow(t+1, p, p*p)-pow(t, p, p*p)-1) % (p*p) == 0
                  ])
    if args.output:
        args.output.write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print(json.dumps(result))

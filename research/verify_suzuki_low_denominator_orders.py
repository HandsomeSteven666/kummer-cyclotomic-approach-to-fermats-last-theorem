"""Bound the orders of all cyclotomic factors in Suzuki's five row minors."""

from functools import cache
from math import gcd

from flint import fmpz, fmpz_poly, nmod_mat
from verify_first_case_head_pollaczek_minor import polynomial_determinant


Z = fmpz_poly([0, 1])


@cache
def monomial(d):
    return Z**d


@cache
def primes_of(n):
    return tuple(int(p) for p, _ in fmpz(n).factor())


@cache
def primitive_root_of_order(d):
    p = (1000003//d)*d + 1
    while not fmpz(p).is_prime():
        p += d
    for g in range(2, p):
        z = pow(g, (p-1)//d, p)
        if all(pow(z, d//r, p) != 1 for r in primes_of(d)):
            assert pow(z, d, p) == 1
            return p, z


def row_degree(m):
    if m == 1:
        return 0
    primes = primes_of(m)
    l = m//primes[0]
    if len(primes) == 1:
        return m-1-l
    k = m//primes[1]
    e = l % k
    return m-1-l-max(e, k-e)


def entry(n, m, j):
    def v(b):
        return monomial((j*pow(n, -1, b)-1) % b)
    if m == 1:
        return monomial(0)
    primes = primes_of(m)
    l = m//primes[0]
    if len(primes) == 1:
        num, den = v(m)-v(l), monomial(l)-1
    else:
        k = m//primes[1]
        e = l % k
        if e <= k-e:
            num = (monomial(e)-1)*v(m) - (monomial(l)-1)*v(k)
            num += (monomial(l)-monomial(e))*v(l)
        else:
            num = (1-monomial(k-e))*v(m)
            num -= (monomial(l+k-e)-monomial(k-e))*v(k)
            num += (monomial(l+k-e)-1)*v(l)
        den = (monomial(l)-1)*(monomial(k)-1)
    result, remainder = divmod(num, den)
    assert not remainder and result.degree() <= row_degree(m)
    return result


def order_candidates(n):
    cols = [j for j in range(1,n) if gcd(j,n)==1]
    h = len(cols)
    rows = sorted((m for m in range(1,2*n) if gcd(m,n)==1),
                  key=lambda m: (row_degree(m),m))[:h+2]
    many = (list(range(h)), [*range(h-1),h], [*range(h-1),h+1],
            [*range(h-2),h-1,h], [*range(h-2),h-1,h+1])
    entries = [[entry(n,m,j) for j in cols] for m in rows]
    if n in (*range(3,11),12,14):
        pure = []
        for ix in many:
            det = polynomial_determinant([entries[j] for j in ix])
            if not det:
                continue
            content, factors = det.factor()
            if abs(content)!=1 or not all(f==Z or 1<=f.is_cyclotomic()<2*n
                                         for f,_ in factors):
                continue
            pure.append({f.is_cyclotomic() for f,_ in factors
                         if f.is_cyclotomic()>=5 and f.is_cyclotomic()!=6})
        assert pure
        return dict.fromkeys(set.intersection(*pure))
    out = {}
    for d in range(5,2*n):
        if d==6:
            continue
        p,z = primitive_root_of_order(d)
        reduced = [[int(f(z)%p) for f in row] for row in entries]
        possible = [i+1 for i, ix in enumerate(many)
                    if not nmod_mat([reduced[j] for j in ix],p).det()]
        if possible:
            out[d] = possible
    return out


if __name__ == "__main__":
    # Distinct prime entries in Suzuki's printed table (pp. 233--234).
    table_primes = (2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,67,73,79,
                    89,101,139,211,271,307,487,641,769,4889,15641,37181,65537)
    assert all(fmpz(p).is_prime() and (p==2 or pow(2,p-1,p*p)!=1)
               for p in table_primes)
    candidates = set()
    for n in range(3,57):
        orders = order_candidates(n)
        candidates.update(orders)
        print(n, sorted(orders), flush=True)
    print("union", sorted(candidates))
    assert candidates == {5,7,8,10,12,14,16,18,20,24}

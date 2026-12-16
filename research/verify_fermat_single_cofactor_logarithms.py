"""Exclude unbounded multiplicities by Jacobi ideal generators and local unit logarithms."""

from functools import lru_cache
from math import lcm

import numpy as np
from flint import fmpz_mat, nmod_mat
from sympy import factorint, isprime, primitive_root


@lru_cache(None)
def odd_inverse(p):
    half = (p-1)//2
    carry = {pow(i,-1,p) for i in range(half+1,p)}
    matrix = fmpz_mat([[int(j*pow(i,-1,p) % p in carry) -
                        int(-j*pow(i,-1,p) % p in carry)
                        for i in range(1,half+1)] for j in range(1,half+1)])
    solution = matrix.solve(fmpz_mat([[int(i == 0)] for i in range(half)]))
    d = lcm(*(int(solution[i,0].q) for i in range(half)))
    w = [0]*p
    for i in range(1,half+1):
        w[i] = int(solution[i-1,0]*d)
        w[p-i] = -w[i]
    for j in range(1,p):
        assert sum(w[j*pow(s,-1,p) % p] for s in carry) == d*(int(j==1)-int(j==p-1))
    return d,w


@lru_cache(None)
def jacobi(p, ell):
    assert isprime(ell) and (ell-1) % p == 0
    g = int(primitive_root(ell))
    root = pow(g,(ell-1)//p,ell)
    index = np.empty(ell,dtype=np.int32)
    x = 1
    for k in range(ell-1):
        index[x] = k % p
        x = x*g % ell
    left = index[2:]
    counts = np.bincount((-left-left[::-1]) % p,minlength=p)
    return root,tuple(map(int,counts))


def columns_and_targets(p,q,pool):
    half = (p-1)//2
    modulus = q**3
    z = jacobi(p,q)[0]
    z = pow(z,q*q,modulus)
    assert pow(z,p,modulus) == 1 and z % q == jacobi(p,q)[0]
    roots = [pow(z,i,modulus) for i in range(p)]
    def digit(unit):
        assert unit % q
        return (pow(unit,q-1,q*q)-1)//q
    d,w = odd_inverse(p)
    families = []
    for ell in pool:
        _, counts = jacobi(p,ell)
        digits, orders = [0]*p, [0]*p
        for h in range(1,p):
            v = sum(c*roots[k*h % p] for k,c in enumerate(counts)) % modulus
            if v % q == 0:
                assert ell == q and v % (q*q)
                orders[h] = 1
                v //= q
            digits[h] = digit(v)
        logarithms = [sum(w[s]*digits[s*h % p] for s in range(1,p)) % q
                      for h in range(p)]
        for h in range(1,p):
            assert sum(w[s]*orders[s*h % p] for s in range(1,p)) == (
                d*(int(h==1)-int(h==p-1)) if ell == q else 0)
            assert (logarithms[h]+logarithms[-h]) % q == 0
        shifts = [1] if ell == q else range(1,half+1)
        families.append(np.array([[p*logarithms[j*s % p] % q for j in range(2,half+1)]
                                  for s in shifts],dtype=np.int64))
    target = np.array([[d*(digit(roots[j*t % p]-roots[t])-digit(roots[-j*t % p]-roots[t])) % q
                        for j in range(2,half+1)] for t in range(1,p)],dtype=np.int64)
    assert np.array_equal(target[:half],target[:half-1:-1])
    return families, target[:half]


def local_marks(p,q,delta):
    r = pow(int(primitive_root(q)),(q-1)//p,q)
    return [t for t in range(1,(p+1)//2)
            if pow(p**delta*(1-pow(r,t,q)),(q-1)//p,q) == 1]


def smooth_support(p,limit,delta):
    primes = [q for q in range(2*p*p+1,limit+1,2*p*p) if isprime(q)]
    marks = {q:ts for q in primes if (ts := local_marks(p,q,delta))}
    half = (p-1)//2
    counts = []
    while marks:
        q = next(iter(marks))
        pool = tuple(marks)
        families, targets = columns_and_targets(p,q,pool)
        for t in marks[q]:
            groups = [families[0]]
            for ell,family in zip(pool[1:],families[1:]):
                shifts = [t*pow(u,-1,p) % p for u in marks[ell]]
                groups.append(family[[min(s,p-s)-1 for s in shifts]])
            target = targets[t-1]
            if (p,limit,delta,q,t) == (37,450000,1,5477,4):
                assert families[0][0,:2].tolist() == [1914,3095]
                assert target[:2].tolist() == [5315,179]
                displayed = nmod_mat(np.vstack([*groups,target])[:,:15].tolist(),q)
                assert int(displayed.det()) == 4751
            def outside(rows):
                span = nmod_mat(np.vstack(rows).tolist(),q).rank()
                return nmod_mat(np.vstack([*rows,target]).tolist(),q).rank() > span
            if not outside(groups):
                # Restore the condition that each prime can supply at most one marked column.
                assert not in_span(groups, target.reshape(1,half-1),q), (p,delta,q,t)
        counts.append(len(marks[q]))
        del marks[q]
    return len(primes),len(counts),sum(counts)


def in_span(families, targets, q):
    """Existence over the field, allowing an arbitrary scalar and shift per column."""
    def eliminate(v, pivot, rows):
        column = rows[:,pivot: pivot+1]*pow(int(v[pivot]),-1,q) % q
        return (rows-column*v) % q
    def lines(rows):
        out = set()
        for row in rows:
            nz = np.flatnonzero(row)
            if nz.size:
                out.add(tuple(row*pow(int(row[nz[0]]),-1,q) % q))
        return out
    def check(groups, rhs):
        if np.any(~rhs.any(axis=1)):
            return True
        if len(groups) == 1:
            return bool(lines(groups[0]) & lines(rhs))
        if not groups:
            return False
        for v in groups[0]:
            nz = np.flatnonzero(v)
            if not nz.size:
                if check(groups[1:],rhs):
                    return True
                continue
            pivot = int(nz[0])
            rest = [eliminate(v,pivot,g) for g in groups[1:]]
            if check(rest,eliminate(v,pivot,rhs)):
                return True
        return False
    return check(families, targets)


def exclude_pool(p,pool):
    # If the first prime occurs, the other multiplicities may include zero.
    # Otherwise remove it and repeat at the new first prime.
    stats = []
    while pool:
        q = pool[0]
        families,targets = columns_and_targets(p,q,pool)
        assert not in_span(families,targets,q), (p,q,pool)
        stats.append((q,((p-1)//2)**len(pool)))
        pool = pool[1:]
    return stats


def check_binary_forms():
    # Actual cyclotomic factors of primitive integer pairs with a repeated prime.
    for p,b,c,q in ((5,-9,1,11),(7,-22,13,29),(7,27,19,29),
                    (11,-3,2,23),(11,29,12,67)):
        factors = factorint((b**p+c**p)//(b+c))
        assert factors[q] >= 2
        pool = (q,*(ell for ell in factors if ell != q))
        families,targets = columns_and_targets(p,q,pool)
        def mark(ell):
            root = jacobi(p,ell)[0]
            return next(t for t in range(1,p) if (c*pow(root,t,ell)+b) % ell == 0)
        t = mark(q)
        actual = np.zeros((p-3)//2,dtype=np.int64)
        for ell,family in zip(pool,families):
            j = t*pow(mark(ell),-1,p) % p
            sign = 1 if 2*j < p else -1
            actual += sign*factors[ell]*family[min(j,p-j)-1]
        assert np.all((actual*pow(p,-1,q)-targets[min(t,p-t)-1]) % q == 0)


def check_logarithm_orders():
    checks = 0
    for p,q in ((5,101),(7,197),(11,727),(37,5477)):
        ranks = (p-3)//2
        order = p
        precision = order*ranks+1
        modulus = q**precision
        z = jacobi(p,q)[0]
        k = 1
        while k < precision:
            k = min(2*k,precision)
            m = q**k
            z = z*(1-(pow(z,p,m)-1)*pow(p,-1,m)) % m
        roots = [pow(z,i,modulus) for i in range(p)]
        indices = range(2,(p+1)//2)
        v = [(roots[i]+roots[-i]) % modulus for i in range(p)]
        logs = {}
        for j in indices:
            a = pow(roots[j]-z,-1,modulus)
            b = pow(roots[-j]-z,-1,modulus)
            # log(1+q^p a)-log(1+q^p b), exactly to the required precision.
            logs[j] = sum((-1)**(n+1)*q**(order*n)*(pow(a,n,modulus)-pow(b,n,modulus))*
                          pow(n,-1,modulus) for n in range(1,ranks+1)) % modulus
        beta = []
        for k in range(1,ranks+1):
            row = []
            for j in indices:
                denominator = roots[-j]-roots[j]
                for h in indices:
                    if h != j:
                        denominator = denominator*(v[h]-v[j]) % modulus
                row.append(pow(v[1]-v[j],k-1,modulus)*pow(denominator,-1,modulus) % modulus)
            value = sum(x*logs[j] for x,j in zip(row,indices)) % modulus
            assert value % q**(k*order) == 0 and value % q**(k*order+1)
            beta.append([x % q for x in row])
            checks += 1
        assert nmod_mat(beta,q).rank() == ranks
    return checks


if __name__ == "__main__":
    check_binary_forms()
    print("Exact local logarithm orders:",check_logarithm_orders(),flush=True)
    for p,count in ((37,5),(59,4),(157,3)):
        pool = tuple(1+2*k*p*p for k in range(1,200) if isprime(1+2*k*p*p))[:count]
        print(p, "D", odd_inverse(p)[0], "excluded", exclude_pool(p,pool),flush=True)
    for p,limit in ((37,450000),(59,1100000),(157,9000000)):
        for delta in (0,1):
            print("Smooth support",p,limit,delta,smooth_support(p,limit,delta),flush=True)

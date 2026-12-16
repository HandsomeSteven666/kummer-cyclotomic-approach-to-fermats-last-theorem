"""Check the character estimates on the finite norm-one group."""
from itertools import combinations, product
from math import prod
from flint import fq_default_ctx
from sympy import n_order, primerange


def root(field, p):
    quotient = (int(field.order()) - 1) // p
    for j in range(int(field.characteristic())):
        candidate = (field.gen() + j) ** quotient
        if not candidate.is_zero() and not candidate.is_one():
            assert (candidate ** p).is_one()
            return candidate
    raise AssertionError("generator search did not hit the order-p group")


def sign(v):
    return 0 if v.is_zero() else (1 if v.is_square() else -1)


def rank(rows):
    basis = {}
    for row in rows:
        while row:
            pivot = row.bit_length()-1
            if pivot not in basis:
                basis[pivot] = row
                break
            row ^= basis[pivot]
    return len(basis)


def torus_sums():
    checks = 0
    examples = [(19,37,2), (31,61,2), (17,67,2), (61,11,4),
                (181,19,4), (53,23,4), (157,13,6), (547,41,6)]
    for p, q, f in examples:
        assert int(n_order(q,p)) == f
        R = q**(f//2)
        d = (R+1)//p
        assert d%2 == 0 and 4*R <= p*p
        field = fq_default_ctx(q,f,"a")
        z = root(field,p)
        roots = [z**i for i in range(p)]
        params = [(2,0),(2,1),(2,7),(3,0),(4,2)]
        for k in [1,2,3]:
            for selected in combinations(params,k):
                aa = [field(t)*z**i for t,i in selected]
                if len({tuple(a.to_list()) for a in aa+[a**(-R) for a in aa]}) != 2*k:
                    continue
                total = sum(prod(sign(1-a*x) for a in aa) for x in roots)
                assert (d*total)**2 <= (2*k*d-2)**2*R
                if k==1:
                    assert abs(total) < p
                checks += 1
    return checks


def exceptional_slopes():
    count = 0
    for q in primerange(11,504):
        for b in range(1,q-1):
            abc = (1,b,(-1-b)%q)
            vals = [(4*prod(abc)*pow(a,-3,q))%q for a in abc]
            assert sum(t in (1,q-1) for t in vals) <= 1
            if len(set(abc)) == 3 and q%3 == 2 and q>13:
                good = [t for t in vals if t not in (1,q-1)]
                assert any(x!=y and (x*y)%q!=1 for x,y in combinations(good,2))
            count += 1
    return count


def marked_words():
    count = 0
    for p in primerange(5,50):
        for q in primerange(3,60):
            if q==p:
                continue
            f = int(n_order(q,p))
            if f>12:
                continue
            field = fq_default_ctx(q,f,"a")
            z = root(field,p) if f>1 else next(
                field(i) for i in range(2,q) if pow(i,p,q)==1)
            words = [sign(field(p))] + [sign(1-z**i) for i in range(1,p)]
            if f%2==0:
                eps = 1 if q**(f//2)%4==1 else -1
                assert words == [1] + [-eps]*(p-1)
            elif q%4==3:
                assert all(words[j]==-words[-j] for j in range(1,p))
                rows = [sum((words[(i-j)%p]<0) << j for j in range(p)) for i in range(p)]
                rho = rank(rows)
                assert rho >= (p-1)//2
                if int(n_order(2,p))%2==0:
                    assert rho==p-1
            count += 1
    return count


def joint_counts():
    p,q = 1531,64301
    assert q%(21*p)==21*p-1 and 36*q<p*p and q%8==5
    field = fq_default_ctx(q,2,"a")
    z = root(field,p)
    roots = [z**i for i in range(p)]
    inv = pow(p,-1,q-1)
    checked = 0
    for b in [2,3,5,7]:
        abc = (1,b,-1-b)
        ts = [pow(4*prod(abc)*pow(a,-3,q)%q,inv,q) for a in abc]
        rows = [[sign(1-t*x) for x in roots] for t in ts]
        for bits in product([-1,1],repeat=3):
            n = sum(all(r[i]==bit for r,bit in zip(rows,bits)) for i in range(1,(p+1)//2))
            target = p-8*int(bits==(1,1,1))
            assert (16*n-target)**2 <= 24**2*q
            assert n>0
            checked += 1
    return checked


if __name__ == "__main__":
    print("Norm-one torus character sums:",torus_sums())
    print("Projective exceptional-axis tests:",exceptional_slopes())
    print("Marked Frobenius words:",marked_words())
    print("Joint distributions in degree two:",joint_counts())

"""Finite cyclic quotients, marked Frobenius cancellation, and tame base change."""

from itertools import combinations, product
from math import gcd

from sympy import Matrix, ZZ, isprime, primitive_root, symbols, expand, rem
from sympy.matrices.normalforms import smith_normal_form


def solve_mod(matrix, values, modulus):
    """Solve a square system by unit pivots in the prime-power residue ring."""
    a = [list(row)+[v] for row,v in zip(matrix,values)]
    for i in range(len(a)):
        pivot = next(j for j in range(i,len(a)) if gcd(a[j][i],modulus)==1)
        a[pivot],a[i] = a[i],a[pivot]
        inv = pow(a[i][i],-1,modulus)
        a[i] = [x*inv%modulus for x in a[i]]
        for j,row in enumerate(a):
            if j!=i:
                coeff = row[i]
                a[j] = [(x-coeff*y)%modulus for x,y in zip(row,a[i])]
    return [row[-1] for row in a]


def check_marked_fields():
    p,n = 7,49
    vectors = [[(j+i)%5+1 for j in range(5)] for i in range(5)]
    assert gcd(int(Matrix(vectors).det()),n)==1
    primes = [n*i+1 for i in range(1,1000) if isprime(n*i+1)][:35]
    assert len(primes)==35
    rows = vectors*7
    frobenius = []
    for ell,row in zip(primes,rows):
        gen = int(primitive_root(ell))
        root = pow(gen,(ell-1)//n,ell)
        dlog = {pow(root,i,ell):i for i in range(n)}
        assert len(dlog)==n
        values = [pow(root,x,ell) for x in row]+[1]
        assert all(int((values[i]*pow(values[j],-1,ell))%ell) not in
                   {pow(root,p*k,ell) for k in range(p)} for i,j in combinations(range(6),2))
        frobenius.append(dlog[pow(2,(ell-1)//n,ell)])
    # Choose five independent Frobenius-weighted columns using repeated basis rows.
    pivots = [next(j for j in range(len(rows)) if rows[j]==row and frobenius[j]%p)
              for row in vectors]
    cols = [[x*f%n for x in row] for row,f in zip(rows,frobenius)]
    target = [-sum(col[i] for j,col in enumerate(cols) if j not in pivots)
              for i in range(5)]
    matrix = [[cols[j][i] for j in pivots] for i in range(5)]
    coeffs = solve_mod(matrix,target,n)
    weights = [1]*len(rows)
    for j,c in zip(pivots,coeffs):
        weights[j]=c
    assert all(sum(c*col[i] for c,col in zip(weights,cols))%n==0 for i in range(5))
    assert {tuple(row) for j,row in enumerate(rows) if j not in pivots}==set(map(tuple,vectors))
    # Test every cyclic degree-seven subfield, identifying proportional functionals.
    count = 0
    minimum = len(rows)
    for first in range(5):
        for tail in product(range(p),repeat=4-first):
            form = (0,)*first+(1,)+tail
            ramified = sum(c*sum(a*b for a,b in zip(row,form))%p!=0
                           for c,row in zip(weights,rows))
            minimum = min(ramified,minimum)
            count += 1
    assert count==(p**5-1)//(p-1) and minimum>=6
    return p,n,vectors,primes,count,minimum


def check_tame_quotients(p,n,vectors,primes):
    k_types = (1,7,49,1,7)
    S = 1
    for i,ell in enumerate(primes):
        S *= ell**k_types[i%5]
    output = []
    for j in range(1,5):
        relations = []
        for i,ell in enumerate(primes):
            k = 0
            local = S
            while local%ell==0:
                k += 1
                local //= ell
            e = p**j // gcd(p**j,k)
            relations.append([e*x for x in vectors[i%5]])
        relations.extend((n*Matrix.eye(5)).tolist())
        diagonal = smith_normal_form(Matrix(relations),domain=ZZ).diagonal()
        shape = sorted(abs(int(x)) for x in diagonal if abs(x)>1)
        expected = sorted(min(n,p**j//gcd(p**j,k)) for k in k_types
                          if p**j//gcd(p**j,k)>1)
        assert shape==expected
        output.append(shape)
    return output


def check_axis_product():
    a,b,c,r = symbols("a b c r")
    lhs = b*b-a*c-r*(c*c-a*b)
    rhs = (b-r*r*c)*(b+r*r*c+r*a)
    assert rem(expand(lhs-rhs),r*r+r+1,r)==0
    assert rem(expand((b+r*r*c+r*a)*(b+r*c+r*r*a)
                      -((a+b+c)**2-3*(a*b+a*c+b*c))),r*r+r+1,r)==0


if __name__ == "__main__":
    p,n,vectors,primes,count,minimum = check_marked_fields()
    print("Cyclic degree-seven quotients:",count,"minimum fully ramified primes:",minimum)
    print("Fixed-level Smith factors at j=1,2,3,4:",check_tame_quotients(p,n,vectors,primes))
    check_axis_product()
    print("Eisenstein factor and norm identities: verified")

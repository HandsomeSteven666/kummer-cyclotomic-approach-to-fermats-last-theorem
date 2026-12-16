"""Exact finite-field checks for the three edges of the Eisenstein successor."""
from itertools import product

import sympy as sp
from sympy.polys.matrices import DomainMatrix


def verify_rational_identities():
    x,y,X,Y = sp.symbols("x y X Y")
    def coefficients(a,b):
        den = (a-b)*(a+2*b)*(2*a+b)
        return (a**3+3*a*a*b-b**3)/den,(a*a+a*b+b*b)/den,den
    b,c,den = coefficients(x,y)
    B,C,Den = coefficients(X,Y)
    expr = (b+B-1)*den*Den
    assert sp.factor(expr-3*(X*x-Y*y)*(X*x+X*y+Y*x)*(X*y+Y*x+Y*y)) == 0
    z = -x-y
    assert sp.cancel((y-x)*(b-z*c)+x)==0
    assert sp.cancel((z-y)*(b-x*c)+y)==0
    assert sp.cancel(c+coefficients(y,x)[1])==0


def generic(first,second,p):
    x,y,z = first
    X,Y,Z = second
    return (len(set(first))==len(set(second))==3 and
            all((a+b)%p for a in first for b in second) and
            (x-X-y+Y)%p and (x*x+x*y+y*y)%p and (X*X+X*Y+Y*Y)%p)


def finite_coefficients(first,p):
    x,y,z = first
    inv = pow((x-y)*(x+2*y)*(2*x+y),-1,p)
    return ((x**3+3*x*x*y-y**3)*inv % p,(x*x+x*y+y*y)*inv % p)


def verify_classification(p):
    rows = [(x,y,(-x-y)%p) for x,y in product(range(p),repeat=2)]
    rows = [v for v in rows if len(set(v))==3]
    coeff = {v: finite_coefficients(v,p) for v in rows}
    good, exceptions = 0,0
    for a,b in product(rows,repeat=2):
        A,C = coeff[a]
        B,D = coeff[b]
        if generic(a,b,p):
            good += 1
            assert ((A+B-1)%p or (C-D)%p)
        elif C and C==D and (A+B)%p==1:
            assert any(n==(-m)%p for n in a for m in b)
            exceptions += 1
    return good,exceptions


def direct_linear_rank(p,a,b):
    # Variables are the p function values, including f(0), followed by the root-of-unity reading.
    rows = []
    def new_row(terms,last=0):
        row = [0]*(p+1)
        for j,c in terms:
            row[j%p] += c
        row[-1]=last
        rows.append(row)
    new_row([(0,1)])
    for e,(x,X) in enumerate(zip(a,b)):
        for j in range(p):
            new_row([(x+j,1),(x-j,1),(x,-2),(-X+j,-1),(-X-j,-1),(-X,2)])
        y,Y = a[(e+1)%3],b[(e+1)%3]
        new_row([(y,1),(x,-1)],x)
        new_row([(-Y,1),(-X,-1)],Y)
    return DomainMatrix.from_list(rows,sp.GF(p)).rank()


def check_actual_residues(p,ell):
    gen = int(sp.primitive_root(ell))
    xi = pow(gen,(ell-1)//p,ell)
    rho = pow(gen,(ell-1)//3,ell)
    logs = {pow(xi,j,ell):j for j in range(p)}
    def read(value):
        return logs[pow(value%ell,(ell-1)//p,ell)]
    def root_ratio(unit,edge,j):
        w = unit*pow(xi,edge%p,ell)
        t = (1+w*pow(xi,j%p,ell))*(1+unit)
        d = (1+w)*(1+unit*pow(xi,j%p,ell))
        return t*pow(d,-1,ell)%ell
    f=[read(1+rho*pow(xi,j,ell)) for j in range(p)]
    tested=0
    for x,X in product(range(p),repeat=2):
        for j in range(p):
            obs = (read(root_ratio(rho,x,j))+read(root_ratio(rho,x,-j))
                  -read(root_ratio(rho*rho,X,j))-read(root_ratio(rho*rho,X,-j)))%p
            expected = (f[(x+j)%p]+f[(x-j)%p]-2*f[x]
                       -f[(-X+j)%p]-f[(-X-j)%p]+2*f[-X%p])%p
            assert obs==expected
            tested+=1
    return tested,read(xi),len(set(f))


if __name__=="__main__":
    verify_rational_identities()
    counts = [verify_classification(p) for p in (7,11,13,17)]
    print("Generic phase pairs and nonsingular exceptional pairs:",counts)
    n=0
    for p in (11,13,17,19):
        rows = [(x,y,(-x-y)%p) for x,y in product(range(p),repeat=2)]
        examples = ((a,b) for a,b in product(rows,repeat=2) if generic(a,b,p))
        for _,(a,b) in zip(range(12),examples):
            assert direct_linear_rank(p,a,b)==p+1
            n+=1
    print("Complete function-plus-scalar matrices of full column rank:",n)
    for p,ell in ((7,43),(7,883),(11,67),(11,727),(13,79)):
        assert sp.isprime(ell) and (ell-1)%(3*p)==0
        print("Local symbols (p, ell, checks, root reading, distinct mixed-unit readings):",
              p,ell,*check_actual_residues(p,ell))

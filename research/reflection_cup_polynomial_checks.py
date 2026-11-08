"""Integer column transforms and reflection certificates for uniform polynomial independence."""
from pathlib import Path
from math import comb,isqrt
import hashlib
import json
import sympy as sp

ROOT=Path(__file__).resolve().parent
t,X,Y=sp.symbols('t X Y')

def choose(a,b):
    return comb(a,b) if 0<=b<=a else 0

def coefficient(n,i,j):
    N=2*n;l=2*j
    return (-1)**i*(choose(l,N-i)-choose(l,i))-int(i==N-l)+int(i==l)

def matrix(n):
    return sp.Matrix([[coefficient(n,i,j) for j in range(1,n)] for i in range(1,n)])

def det_mod(rows,p):
    A=[[int(x)%p for x in r] for r in rows]
    result=1
    for j in range(len(A)):
        i=next((i for i in range(j,len(A)) if A[i][j]),None)
        if i is None:return 0
        if i!=j:A[i],A[j]=A[j],A[i];result=-result%p
        pivot=A[j][j]
        result=result*pivot%p
        inv=pow(pivot,-1,p)
        for i in range(j+1,len(A)):
            c=A[i][j]*inv%p
            A[i]=[(x-c*y)%p for x,y in zip(A[i],A[j])]
    return result

integer_profiles=[]
for n in range(2,19):
    N=2*n
    C=matrix(n)
    original=[]
    for j in range(1,n):
        P=sp.Poly(sp.expand((t**(N-2*j)-1)*((1-t)**(2*j)-t**(2*j)-1)),t)
        original.append(P)
    assert C==sp.Matrix([[P.nth(i) for P in original] for i in range(1,n)])
    U=sp.Matrix([[(-1)**(k-j)*choose(k,j) if j<=k else 0 for k in range(1,n)] for j in range(1,n)])
    assert U.det()==1
    Bs=[sp.Poly(sp.expand((t*t-1)**k-(t*t-2*t)**k),t) for k in range(1,n)]
    D=sp.Matrix([[B.nth(i)-B.nth(N-i) for B in Bs] for i in range(1,n)])
    assert C*U==D
    for k,B in enumerate(Bs,1):
        assert B.degree()==2*k-1 and B.LC()==2*k
        assert sp.expand(B.as_expr().subs(t,1-t)+B.as_expr())==0
    F0=(X-Y)**N-X**N
    assert sp.expand(F0.subs({X:Y-X},simultaneous=True)+F0)==0
    assert sp.expand(F0.subs({X:Y,Y:X},simultaneous=True)-F0-(X**N-Y**N))==0
    assert sp.Poly(F0,X,Y).coeff_monomial(X**(N-1)*Y)==-N
    det=int(C.det(method='domain-ge'))
    assert det
    integer_profiles.append(dict(n=n,size=n-1,exact_determinant=det,
                                 integer_column_transform_verified=True,reflection_basis_verified=True))

S=sp.Matrix([[0,1],[1,0]])
R=sp.Matrix([[-1,1],[0,1]])
assert S*S==sp.eye(2) and R*R==sp.eye(2)
assert (S*R)**3==-sp.eye(2) and (R*S)**3==-sp.eye(2)

finite_profiles=[]
for p in (3,5,7,11,17,37):
    assert all(p%d for d in range(2,isqrt(p)+1))
    for n in range(2,p):
        C=matrix(n)
        d=det_mod(C.tolist(),p)
        assert d
        finite_profiles.append(dict(p=p,n=n,determinant_mod_p=d))
bad=[]
for p,n in ((3,3),(5,5)):
    d=det_mod(matrix(n).tolist(),p)
    assert d==0
    bad.append(dict(p=p,n=n,determinant_mod_p=d))

evaluation=[]
for p in (7,11):
    N=p+1
    P=sp.expand((X**(N-2)-Y**(N-2))*((Y-X)**2-X**2-Y**2))
    assert sp.expand(P+2*X*Y*(X**(p-1)-Y**(p-1)))==0
    assert sp.Poly(P,X,Y).total_degree()==N
    for a in range(p):
        for b in range(p):
            assert -2*a*b*(pow(a,p-1,p)-pow(b,p-1,p))%p==0
    evaluation.append(dict(p=p,N=N,polynomial_nonzero=True,all_p_squared_evaluations_zero=True))

names=['REFLECTION_PROOF_OF_CUP_POLYNOMIAL_INDEPENDENCE.md','reflection_cup_polynomial_checks.py',
       'CYCLIC_CUP_ELIMINATION_AND_ISOTROPIC_DEEP_SPACE.md',
       'GLOBAL_CUP_CONSTRAINT_FROM_FERMAT_STATE.md']
report=dict(scope='General written invertibility theorem in characteristic zero and p>n; exact determinant closed form remains unproved',
            integer_profiles=integer_profiles,finite_profiles=finite_profiles,
            small_characteristic_degeneracies=bad,polynomial_evaluation_controls=evaluation,
            uniform_polynomial_independence_proved=True,exact_determinant_formula_proved=False,
            all_wrapped_finite_field_modes_excluded=False,actual_cup_values_computed=False,
            all_exponents_proved=False,
            sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'reflection_cup_polynomial_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(integer_transforms=len(integer_profiles),modular_invertibility_cases=len(finite_profiles),
                      small_characteristic_controls=len(bad),evaluation_controls=len(evaluation),
                      uniform_invertibility_proved=True,exact_determinant_formula_proved=False,
                      full_FLT_proved=False)))

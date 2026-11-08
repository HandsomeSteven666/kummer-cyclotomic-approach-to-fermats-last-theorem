from pathlib import Path
from fractions import Fraction
from math import comb,isqrt,factorial
import hashlib,json
from exact_cyclotomic_checks import determinant
from first_case_log_checks import log_one

ROOT=Path(__file__).resolve().parent

def prime(n):
    return n>1 and all(n%d for d in range(2,isqrt(n)+1))

def bernoullis(n):
    B=[Fraction(1)]
    for k in range(1,n+1):
        B.append(-sum(Fraction(comb(k+1,j))*B[j] for j in range(k))/Fraction(k+1))
    return B

def rank(A,p):
    A=[[x%p for x in row] for row in A]; t=0
    for j in range(len(A[0])):
        i=next((i for i in range(t,len(A)) if A[i][j]),None)
        if i is None:continue
        A[t],A[i]=A[i],A[t]; c=pow(A[t][j],-1,p)
        A[t]=[x*c%p for x in A[t]]
        for i in range(t+1,len(A)):
            c=A[i][j];A[i]=[(x-c*y)%p for x,y in zip(A[i],A[t])]
        t+=1
    return t

def sample(p,q,g):
    assert prime(p) and prime(q) and (q-1)%p==0
    e=(q-1)//p;h=(p-1)//2;r=h-1
    assert len({pow(g,k,q) for k in range(q-1)})==q-1
    z=pow(g,e,q);dl={pow(z,j,q):j for j in range(p)}
    H={pow(g,p*k,q) for k in range(e)}
    assert len(H)==e and not (H & {(1-x)%q for x in H}) and e%p
    def eta(w,a):
        return pow(w,((1-a)*pow(2,-1,p))%p,q)*(1-pow(w,a,q))*pow(1-w,-1,q)%q
    d={a:dl[pow(eta(z,a),e,q)] for a in range(1,p)}
    assert d[1]==0 and all(d[p-a]==d[a] for a in range(1,p))
    K=list(range(2,p-1,2))
    D={k:sum(pow(a,-k,p)*d[a] for a in range(2,h+1))%p for k in K}
    T=[]
    for b in range(1,h+1):
        row=[(d[a*b%p]-d[b])%p for a in range(2,h+1)]
        direct=[dl[pow(eta(pow(z,b,q),a),e,q)] for a in range(2,h+1)]
        assert direct==row
        for k in K:
            assert sum(row[a-2]*pow(a,-k,p) for a in range(2,h+1))%p==pow(b,k,p)*D[k]%p
        # Different primitive root, with the corresponding logarithm base.
        assert all(sum(pow(a,-k,p)*row[a-2]*pow(b,-1,p) for a in range(2,h+1))%p
                   ==pow(b,k-1,p)*D[k]%p for k in K)
        T.append(row)
    rk=rank(T,p)
    assert rk==sum(bool(v) for v in D.values())
    return dict(p=p,q=q,g=g,z=z,e=e,additive_intersection=[],H=sorted(H),
                symbol_rows_fixed_base=T,Fourier=D,rank=rk,
                missing_characters=[k for k,v in D.items() if not v])

rows=[sample(37,149,2),sample(37,1481,3),sample(103,1031,14),sample(103,49853,2)]
assert rows[1]['missing_characters']==[30]
assert rows[0]['Fourier'][32]==13 and rows[1]['Fourier'][32]==25
assert rows[2]['rank']==50 and rows[3]['Fourier'][24]==0
B=bernoullis(100)
J=[k for k in range(2,102,2) if B[k].numerator%103==0]
assert J==[24] and B[24]==Fraction(-236364091,2730)
coefficient_checks=0
for p in (37,103):
    h=(p-1)//2
    for a in range(2,h+1):
        phase=((1-a)*pow(2,-1,p))%p
        # Geometric-sum unit construction, independent of the Bernoulli formula.
        coeff=[sum(pow((phase+j)%p,n,p) for j in range(a))*pow(factorial(n),-1,p)%p
               for n in range(p-1)]
        normalized=[x*pow(a,-1,p)%p for x in coeff]
        L=[-x%p for x in log_one(normalized,p)]
        expected=[0]*(p-1)
        for n in range(2,p-1,2):
            expected[n]=-B[n].numerator*pow(B[n].denominator*n*factorial(n),-1,p)*(pow(a,n,p)-1)%p
        assert L==expected
        coefficient_checks+=len(L)
assert rows[2]['Fourier'][24]
minor=rows[2]['symbol_rows_fixed_base'][:50]
det=determinant(minor)
assert det%103
theta3=sum(pow(a,-3,103) for a in range(52,103))%103
assert theta3==97
M=json.loads((ROOT/'generic_unit_log_37.json').read_text())['full_log_matrix']
J37=[k for k in range(2,36,2) if all(sum(row[a-2]*pow(a,-k,37) for a in range(2,19))%37==0 for row in M)]
assert J37==[32]
names=['AUXILIARY_CHARACTER_COVERAGE.md','auxiliary_character_checks.py',
       'FINITE_AUXILIARY_SPAN_CRITERION.md','generic_unit_log_37.json',
       'SECOND_CASE_CIRCULAR_RESIDUE_CRITERION.md','FIRST_CASE_LOCAL_LOG.md',
       'first_case_log_checks.py']
report=dict(scope='Finite field, Fourier, Bernoulli and determinant certificates; class-field implications remain the explicit written proof',
            examples=rows,irregular103=J,local_null37=J37,
            bernoulli24=[B[24].numerator,B[24].denominator],
            local_unit_log_coefficient_checks=coefficient_checks,
            index103_minor_det=det,index103_minor_mod_p=det%103,
            theta3_103=theta3,
            sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'auxiliary_character_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(examples=len(rows),irregular103=J,
                     coefficient_checks=coefficient_checks,
                     good103_D24=rows[2]['Fourier'][24],bad103_D24=rows[3]['Fourier'][24],
                     index103_minor_mod_p=det%103,theta3_103=theta3,all_p_coverage=False)))

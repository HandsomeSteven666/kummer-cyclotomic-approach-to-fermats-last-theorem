from pathlib import Path
from math import factorial
import hashlib, json
import sympy as s
from exact_cyclotomic_checks import determinant

root=Path(__file__).resolve().parent
t=s.symbols('t'); k=t; cases=[]
for n in range(1,16):
    if n>=3 and n%2:
        f=s.Poly(s.cancel(k/(t*(1-t))),t); d=n-2
        g=s.Poly(sum(f.nth(j)*t**(d-j) for j in range(d+1)),t)
        fc,gc=[int(x) for x in f.all_coeffs()],[int(x) for x in g.all_coeffs()]
        matrix=[[0]*i+fc+[0]*(d-1-i) for i in range(d)]
        matrix += [[0]*i+gc+[0]*(d-1-i) for i in range(d)]
        r=int(s.resultant(f,g)); independent=determinant(matrix)
        bound=factorial(n-1)**(2*(n-2))
        assert r==independent and 0<abs(r)<bound
        assert abs(f.LC())==factorial(n-1) and f.nth(0)==1
        cases.append({'n':n,'resultant':r,'strict_upper_bound':bound,'Bareiss_matches':True})
    k=s.expand(t*(1-t)*s.diff(k,t))
names=['UNIFORM_ODD_RESULTANT_BOUND.md','uniform_odd_resultant_checks.py','exact_cyclotomic_checks.py']
report={'scope':'Finite arithmetic cross-checks of a separately proved general bound; not a full FLT proof',
        'cases':cases,'sha256':{n:hashlib.sha256((root/n).read_bytes()).hexdigest() for n in names}}
(root/'uniform_odd_resultant_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps({'odd_degrees_checked':[c['n'] for c in cases],'all_independent_determinants_and_strict_bounds_pass':True}))

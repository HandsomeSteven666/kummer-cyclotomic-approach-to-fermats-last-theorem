"""Exact resultant certificates for seventh/ninth cumulants; no FLT input."""
from pathlib import Path
from math import isqrt
import hashlib, json
import sympy as s
from exact_cyclotomic_checks import determinant

root = Path(__file__).resolve().parent
t = s.symbols('t')
k = t
cases = []
for n in range(1, 10):
    if n in (7, 9):
        f = s.Poly(s.cancel(k / (t * (1-t))), t)
        d = f.degree()
        g = s.Poly(sum(f.nth(j)*t**(d-j) for j in range(d+1)), t)
        h = s.Poly(sum(f.nth(j)*(1-t)**(d-j) for j in range(d+1)), t)
        resultant = int(s.resultant(f,g))
        fc, gc = [int(x) for x in f.all_coeffs()], [int(x) for x in g.all_coeffs()]
        sylvester = [[0]*i+fc+[0]*(d-1-i) for i in range(d)]
        sylvester += [[0]*i+gc+[0]*(d-1-i) for i in range(d)]
        assert determinant(sylvester) == resultant
        factors = {int(p): int(e) for p,e in s.factorint(resultant).items()}
        assert resultant == s.prod(p**e for p,e in factors.items())
        rows = []
        for p in factors:
            assert all(p % a for a in range(2,isqrt(p)+1))
            if p < n+2:
                continue
            q = s.gcd(s.gcd(s.Poly(f,t,modulus=p),s.Poly(g,t,modulus=p)),s.Poly(h,t,modulus=p))
            # Identify actual F_p roots by gcd with X^p-X using modular binary exponentiation.
            x = s.Poly(t,t,modulus=p)
            value = s.Poly(1,t,modulus=p)
            base = x.rem(q) if q.degree() else value
            exponent = p
            if q.degree():
                while exponent:
                    if exponent & 1: value = (value*base).rem(q)
                    base = (base*base).rem(q)
                    exponent >>= 1
                fp_roots = s.gcd(q,value-x)
            else:
                fp_roots = q
            chi3 = None
            if fp_roots.degree():
                chi3 = sum(pow(a,-3,p) for a in range((p+1)//2,p)) % p
                assert chi3 != 0
            rows.append({'p':p,'three_transform_gcd':str(q.as_expr()),
                         'Fp_root_polynomial':str(fp_roots.as_expr()),'theta2_chi3_if_needed':chi3})
        cases.append({'n':n,'F_n':str(f.as_expr()),'resultant':resultant,
                      'prime_factorization':factors,'exceptions':rows})
    k = s.expand(t*(1-t)*s.diff(k,t))
names=['HIGHER_ODD_CUMULANT_CRITERIA.md','higher_odd_cumulant_checks.py','exact_cyclotomic_checks.py']
report={'scope':'Exact finite algebra plus explicit exceptional-prime sums; not a complete FLT proof',
        'cases':cases,'sha256':{name:hashlib.sha256((root/name).read_bytes()).hexdigest() for name in names}}
(root/'higher_odd_cumulant_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(cases))

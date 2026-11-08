"""Independent p=37 circular-unit and high-Bernoulli arithmetic certificates."""
from pathlib import Path
from math import isqrt
import json
from exact_cyclotomic_checks import determinant, determinant_by_fractions


def invert(matrix, p):
    n=len(matrix)
    a=[row[:]+[int(i==j) for j in range(n)] for i,row in enumerate(matrix)]
    for k in range(n):
        r=next(i for i in range(k,n) if a[i][k]%p)
        a[k],a[r]=a[r],a[k]
        factor=pow(a[k][k],-1,p)
        a[k]=[x*factor%p for x in a[k]]
        for i in range(n):
            if i!=k:
                factor=a[i][k]
                a[i]=[(x-factor*y)%p for x,y in zip(a[i],a[k])]
    return [row[n:] for row in a]


def product(a,b,p):
    n=len(a)
    return [[sum(a[i][k]*b[k][j] for k in range(n))%p
             for j in range(n)] for i in range(n)]


def make():
    p,q,g=37,149,2
    for v in [p,q]:assert all(v%d for d in range(2,isqrt(v)+1))
    assert pow(g,74,q)!=1 and pow(g,4,q)!=1
    tau=pow(g,4,q)
    assert pow(tau,p,q)==1 and tau!=1
    logs={pow(tau,j,q):j for j in range(p)}
    rows=[];residues=[]
    for b in range(1,19):
        t=pow(tau,b,q);row=[];raw=[]
        for a in range(2,19):
            phase=((1-a)*pow(2,-1,p))%p
            eta=pow(t,phase,q)*(1-pow(t,a,q))*pow((1-t)%q,-1,q)%q
            geometric=pow(t,phase,q)*sum(pow(t,j,q) for j in range(a))%q
            assert eta==geometric and eta!=0
            tc=pow(tau,p-b,q)
            conjugate=pow(tc,phase,q)*sum(pow(tc,j,q) for j in range(a))%q
            assert eta==conjugate
            symbol=pow(eta,4,q)
            exponent=logs[symbol]
            assert pow(tau,exponent,q)==symbol
            row.append(exponent);raw.append(eta)
        rows.append(row);residues.append(raw)
    matrix=rows[:17]
    det=determinant(matrix)
    assert determinant_by_fractions(matrix)==det
    inv=invert(matrix,p)
    identity=[[int(i==j) for j in range(17)] for i in range(17)]
    assert product(matrix,inv,p)==identity==product(inv,matrix,p)
    assert det%p==36
    assert all(sum(row[j] for row in rows)%p==0 for j in range(17))
    n=1184
    powers=[pow(a,n,p**4) for a in range(p)]
    residue=sum(powers)%p**4
    assert residue==2*p**3==101306
    return {'scope':'Exact finite inputs; class-number and Bernoulli deductions require the explicitly stated mathematical foundations',
            'p':p,'q':q,'g':g,'tau':tau,'rows_b':list(range(1,18)),
            'columns_a':list(range(2,19)),'real_circular_unit_residues':residues[:17],
            'residue_log_matrix':matrix,'inverse_mod_37':inv,
            'integer_determinant':det,'determinant_mod_37':det%p,
            'all_18_rows':rows,
            'high_bernoulli':{'index':n,'power_sum_modulus':p**4,
                              'individual_power_residues':powers,'power_sum_residue':residue,
                              'deduced_B1184_mod_37_cubed':2*p*p,
                              'deduced_37_adic_valuation':2}}


def list_lean(rows):
    return '[\n'+',\n'.join('  ['+', '.join(map(str,row))+']' for row in rows)+'\n]'


if __name__=='__main__':
    root=Path(__file__).resolve().parent
    cert=make()
    (root/'global37_certificates.json').write_text(json.dumps(cert,indent=2)+'\n',encoding='utf-8')
    target=root/'lean'
    target.mkdir(exist_ok=True)
    text='''import Std

set_option maxRecDepth 200000
set_option maxHeartbeats 0
set_option exponentiation.threshold 2000

namespace Global37Arithmetic

def matrix : List (List Nat) := MATRIX
def inverse : List (List Nat) := INVERSE

def entry (m : List (List Nat)) (i j : Nat) : Nat :=
  (m.getD i []).getD j 0

def dot (i j : Nat) : Nat :=
  ((List.range 17).map (fun k => entry matrix i k * entry inverse k j)).sum % 37

theorem inverse_product : forall i j : Fin 17,
    dot i.val j.val = if i = j then 1 else 0 := by decide

def tau (b : Nat) : Nat := 16 ^ b % 149
def eta (b a : Nat) : Nat :=
  let t := tau b
  let phase := ((38 - a) * 19) % 37
  (t ^ phase % 149) * (150 - t ^ a % 149) *
    ((150 - t) ^ 147 % 149) % 149

theorem residue_entries : forall i j : Fin 17,
    16 ^ (entry matrix i.val j.val) % 149 =
      (eta (i.val + 1) (j.val + 2)) ^ 4 % 149 := by decide

def powerSum : Nat :=
  ((List.range 37).map (fun a => a ^ 1184 % (37 ^ 4))).sum % (37 ^ 4)

theorem high_power_sum : powerSum = 101306 := by decide

#print axioms inverse_product
#print axioms residue_entries
#print axioms high_power_sum

end Global37Arithmetic
'''.replace('MATRIX',list_lean(cert['residue_log_matrix'])).replace('INVERSE',list_lean(cert['inverse_mod_37']))
    (target/'Global37Arithmetic.lean').write_text(text,encoding='utf-8')
    print('Circular-unit matrix determinant mod37:',cert['determinant_mod_37'])
    print('Power sum mod37^4:',cert['high_bernoulli']['power_sum_residue'])
    print('Independent arithmetic and Lean input generated.')

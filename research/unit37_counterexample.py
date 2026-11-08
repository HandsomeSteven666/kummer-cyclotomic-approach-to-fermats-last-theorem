"""An explicit real cyclotomic unit disproving the broad unit premise at p=37.

No FLT conclusion, class number formula, or floating point arithmetic is used.
"""
from pathlib import Path
from math import comb
import json
from first_case_log_checks import mul, log_one
from exact_cyclotomic_checks import rref_mod, one_null_vector

P, N = 37, 36
ONE = [1]+[0]*(N-1)


def power(a, n):
    out=ONE[:]
    while n:
        if n&1: out=mul(out,a,P)
        a=mul(a,a,P)
        n//=2
    return out


def eta_polynomial(a):
    phase=((1-a)*19)%P
    # zeta=1-T in F_37[T]/T^36.
    return [sum((-1)**k*comb(phase+j,k) for j in range(a))%P
            for k in range(N)]


def make():
    eta=[eta_polynomial(a) for a in range(2,19)]
    zeta=[1,P-1]+[0]*(N-2)
    for a,actual in zip(range(2,19),eta):
        phase=((1-a)*19)%P
        expected=[0]*N
        for j in range(a):
            term=power(zeta,phase+j)
            expected=[(x+y)%P for x,y in zip(expected,term)]
        assert actual==expected
    logs=[log_one([x*pow(a,-1,P)%P for x in poly],P)
          for a,poly in zip(range(2,19),eta)]
    matrix=[[logs[j][i] for j in range(17)] for i in range(1,N)]
    _,pivots=rref_mod(matrix,P)
    assert len(pivots)==16
    exponents=one_null_vector(matrix,P)
    assert any(exponents)
    assert all(sum(x*y for x,y in zip(row,exponents))%P==0 for row in matrix)
    value=ONE[:]
    for poly,e in zip(eta,exponents):value=mul(value,power(poly,e),P)
    assert not any(value[1:]) and value[0]
    normalized=power(value,36)
    assert normalized==ONE
    q,t=149,16
    residues=[]
    for a in range(2,19):
        phase=((1-a)*19)%P
        residues.append(pow(t,phase,q)*sum(pow(t,j,q) for j in range(a))%q)
    u0=1
    for r,e in zip(residues,exponents):u0=u0*pow(r,e,q)%q
    u=pow(u0,36,q)
    symbol=pow(u,4,q)
    assert symbol!=1
    global_cert=json.loads((Path(__file__).parent/'global37_certificates.json').read_text(encoding='utf-8'))
    phi0=sum(x*y for x,y in zip(global_cert['residue_log_matrix'][0],exponents))%P
    assert pow(t,phi0,q)==pow(u0,4,q)
    return {'scope':'Explicit counterexample to the broad unit premise, not to FLT',
            'p':P,'quotient_ring':'F_37[T]/(T^36), zeta=1-T',
            'a_values':list(range(2,19)),
            'eta_phases':[((1-a)*19)%P for a in range(2,19)],
            'eta_polynomials':eta,'logarithm_matrix_rank':len(pivots),
            'exponents_u0':exponents,'u0_reduction':value,
            'u_definition':'u=(product eta_a^exponent_a)^36',
            'u_reduction':normalized,'residue_prime':q,'zeta_residue':t,
            'eta_residues':residues,'u0_residue':u0,'u_residue':u,
            'u_residue_fourth_power':symbol,'phi1_u0':phi0}


if __name__=='__main__':
    cert=make()
    path=Path(__file__).with_name('unit37_counterexample.json')
    path.write_text(json.dumps(cert,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({k:cert[k] for k in ['exponents_u0','u0_reduction','u0_residue','u_residue','u_residue_fourth_power','phi1_u0']}))

"""Check full quadratic-character profiles and their regular-symbol repair."""

import hashlib
import json
from fractions import Fraction
from itertools import product
from math import gcd
from pathlib import Path
from random import Random

from flint import fmpz_mod_poly_ctx
from sympy import primerange

from verify_second_case_involution_descent import bernoulli_indices


def complete_matrix(p,V,t_values,corrections):
    """Two discrete transforms of actual completed rows; no top-row shortcut."""
    n = p-1
    powers = [[pow(i,-j,p) for i in range(1,p)] for j in range(n)]
    values = [sum(v*pow(x,j,p) for j,v in V.items()) % p for x in range(p)]
    C = [[0]*n for _ in range(n)]
    for column,b in enumerate(range(1,p)):
        t,L = t_values[b],corrections[b]
        assert t != 0
        raw = [(values[b*(i-t) % p]-values[b*i % p]+L*int(i == t)) % p
               for i in range(1,p)]
        mean = -sum(raw) % p
        centered = [(v-mean) % p for v in raw]
        for j in range(n):
            C[j][column] = -sum(x*y for x,y in zip(centered,powers[j])) % p
    return [[-sum(x*y for x,y in zip(row,powers[k])) % p for k in range(n)]
            for row in C]


def check_full_profiles():
    rng = Random(20261111)
    cases = []
    for p in (19,23,43,47,59):
        n,h,d = p-1,(p-1)//2,p-3
        k = h+3
        even,odd = {d,k},{3,h-2}
        assert n//gcd(n,h-5) > 3
        for singular in (False,True):
            tau,vk = rng.randrange(1,p),rng.randrange(p)
            q0,q1 = (rng.randrange(1,p),rng.randrange(1,p)) if singular else (0,0)
            V = {0:(-1-vk) % p,k:vk,d:1}
            t = {b:tau*pow(b,h,p) % p for b in range(1,p)}
            q = {b:(q0*pow(b,d,p)+q1*pow(b,k,p)) % p for b in range(1,p)}
            L = {b:-q[b]*pow(tau,-2,p) % p for b in range(1,p)}
            spectra = complete_matrix(p,V,t,L)
            for j,row in enumerate(spectra):
                allowed = set() if j == 0 else even if j % 2 == 0 else odd
                assert all(not value or exponent in allowed for exponent,value in enumerate(row))
            V[2] = 1
            V[0] = (V[0]-1) % p
            repaired = complete_matrix(p,V,t,L)
            forbidden = (h+2) % n
            assert forbidden not in odd and repaired[1][forbidden] == -2*tau % p != 0
            for j,row in enumerate(repaired):
                allowed = set() if j == 0 else even if j % 2 == 0 else odd
                assert all(not value or exponent in allowed or (j,exponent) == (1,forbidden)
                           for exponent,value in enumerate(row))
            cases.append({"p":p,"enclosing_even_spectrum":sorted(even),
                          "enclosing_odd_spectrum":sorted(odd),"tau":tau,
                          "correction_nonzero":singular,"V_k":vk,
                          "q_coefficients":[q0,q1],"forbidden_weight_after_V2":forbidden,
                          "forbidden_coefficient":repaired[1][forbidden]})
    return cases


def check_linear_polynomial_lemma():
    results = []
    for p in (5,7,11):
        ring = fmpz_mod_poly_ctx(p)
        Y = ring([0,1])
        linear = [ring([a,b]) for a,b in product(range(p),repeat=2) if a or b]
        passed = tested = 0
        for A,Q in product(linear,repeat=2):
            tested += 1
            C,remainder = divmod(Q*(Q-Y),A)
            if remainder or C.degree() > 1:
                continue
            W,remainder = divmod(Q*Q*(Q-2*Y),A*A)
            if remainder or W.degree() > 1:
                continue
            assert (int(A[0])*int(Q[1])-int(A[1])*int(Q[0])) % p == 0
            assert A*C == Q*(Q-Y) and A*A*W == Q*Q*(Q-2*Y)
            passed += 1
        results.append({"p":p,"tested_nonzero_linear_pairs":tested,"solutions":passed})
    return results


def check_low_weight_unit():
    for i in range(2,61):
        exponent = Fraction(1-i,2)
        linear = -i*exponent-i*(i-1)//2
        quadratic = (i*exponent*(exponent-1)/2
                     +Fraction(i*(i-1),2)*exponent
                     +Fraction(i*(i-1)*(i-2),6))
        assert linear == 0 and quadratic == Fraction(i*(i*i-1),24)
    rows = []
    for p in primerange(7,202):
        h = (p-1)//2
        inverse_square_sum = sum(pow(i,-2,p) for i in range(1,h+1)) % p
        assert inverse_square_sum == 0
        coefficient = sum(pow(i,-2,p)*(i*i-1)*pow(24,-1,p)
                          for i in range(1,h+1)) % p
        assert coefficient == -pow(48,-1,p) % p != 0
        rows.append({"p":p,"lambda_squared_coefficient":coefficient})
    return rows


def main():
    profiles = check_full_profiles()
    polynomial = check_linear_polynomial_lemma()
    low_weight = check_low_weight_unit()
    small_orders = []
    for p in primerange(19,1001):
        if p % 4 == 3:
            M = (p-1)//gcd(p-1,(p-1)//2-5)
            if M <= 3:
                small_orders.append([p,M])
    assert small_orders == [[31,3]] and bernoulli_indices(31) == []
    actual = {"p":16843,"irregular_indices":bernoulli_indices(16843)}
    assert actual["irregular_indices"] == [16840]
    assert (16843+5)//2 not in actual["irregular_indices"]
    result = {
        "source_sha256":{name:hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
                         for name in (Path(__file__).name,"verify_second_case_involution_descent.py")},
        "formal_full_profiles":profiles,"linear_polynomial_checks":polynomial,
        "low_weight_local_checks":low_weight,
        "small_quotient_orders_through_1000":small_orders,
        "actual_wolstenholme_spectrum_check":actual,
        "scope":"Formal matrix profiles and conditional retention; no Fermat counterexample or new exponent coverage.",
    }
    path = Path(__file__).with_name("second_case_quadratic_character_checks.json")
    path.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(f"Checked {len(profiles)} full profiles, {sum(r['tested_nonzero_linear_pairs'] for r in polynomial)} polynomial pairs and {len(low_weight)} local coefficients.")


if __name__ == "__main__":
    main()

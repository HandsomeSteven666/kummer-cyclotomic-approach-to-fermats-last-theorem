"""Audit nonzero-completion reduction and full two-weight support retention."""

import hashlib
import json
from itertools import combinations, product
from math import comb
from pathlib import Path

from flint import fmpz_mod_poly_ctx, nmod_mat
from sympy import divisors, isprime, primerange

from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_quadratic_character import complete_matrix
from verify_second_case_sparse_dilation_seed import circular_symbols, relative_sum
from verify_second_case_support_matrix import check_relative_class_number


def coordinates_visible(rows,p,coordinates,dimension):
    rank = nmod_mat(rows,p).rank()
    for column in coordinates:
        unit = [0]*dimension
        unit[column] = 1
        if nmod_mat(rows+[unit],p).rank() == rank:
            return False
    return True


def fibre_correction_possible(p,N,k):
    n,d = p-1,p-3
    m = (1-k) % N
    u,v = (k-m) % N,(2*m-k) % N
    rows = []
    for j in (n-1,d,d-1,d-2):
        terms = {}
        if d > j:
            terms.setdefault((d+u*(d-j)) % N,[0,0])[0] += (-1)**(d-j)*comb(d,j)
        terms.setdefault((v-u*j) % N,[0,0])[1] -= 1
        rows.extend(row for frequency,row in terms.items()
                    if frequency != (k % N if j % 2 == 0 else m))
    return coordinates_visible(rows,p,(0,1),2)


def check_fibres():
    count = 0
    for p in primerange(7,102):
        for N in divisors(p-1):
            for k in range(N):
                possible = fibre_correction_possible(p,N,k)
                assert possible == (10 % N == 0 and (k+2) % N == 0),(p,N,k)
                count += 1
    return count


def check_cyclic_arcs():
    count = single = 0
    p = 7
    for M in range(5,42):
        arcs = [{(s+j) % M for j in range(3)} for s in range(M)]
        for r in range(M):
            if r:
                allowed = [s for s,arc in enumerate(arcs) if {0,r} <= arc]
                expected = {1:[M-1,0],M-1:[M-2,M-1],2:[0],M-2:[M-2]}.get(r,[])
                assert sorted(allowed) == sorted(expected)
                single += 1
            for x,y in product(range(1,p),repeat=2):
                values = [0]*M
                for j,value in ((0,x*x),(1,2*x*y),(2,y*y),(r,-x),((r+1) % M,-y)):
                    values[j] = (values[j]+value) % p
                support = {j for j,value in enumerate(values) if value}
                fits = any(support <= arc for arc in arcs)
                assert fits == (r in (0,1)),(M,r,x,y,support)
                count += 1
    return {"two_term_tests":count,"single_term_arc_tests":single}


def check_ordinary_polynomials():
    result = []
    for p in (5,7,11):
        ring = fmpz_mod_poly_ctx(p)
        Y = ring([0,1])
        linear = [ring([a,b]) for a,b in product(range(p),repeat=2) if a or b]
        tested = solutions = 0
        for x,y in product(range(1,p),repeat=2):
            Q = ring([x,y])
            for A in linear:
                tested += 1
                C,rem = divmod(Q*(Q-1),A)
                if rem or C.degree() > 1:
                    continue
                W,rem = divmod(Q*Q*(Q-2),A*A)
                if rem or W.degree() > 1:
                    continue
                assert (int(A[0])*y-int(A[1])*x) % p == 0
                solutions += 1
        single_cases = []
        for r,s in ((1,0),(1,-1),(-1,-1),(-1,-2),(2,0),(-2,-2)):
            found = 0
            for q,A in product(range(1,p),linear):
                if r == 1:
                    R1,R2 = q*(q-Y),q*q*(q-2*Y)
                    if s == -1:
                        R1,R2 = Y*R1,Y*R2
                elif r == -1:
                    R1,R2 = q*(q*Y-1),q*q*(q*Y-2)
                    if s == -2:
                        R1,R2 = Y*R1,Y*R2
                elif r == 2:
                    R1,R2 = q*(q-Y*Y),q*q*(q-2*Y*Y)
                else:
                    R1,R2 = q*(q*Y*Y-1),q*q*(q*Y*Y-2)
                C,rem = divmod(R1,A)
                if rem or C.degree() > 1:
                    continue
                W,rem = divmod(R2,A*A)
                if rem or W.degree() > 1:
                    continue
                assert (r,s) in ((1,0),(-1,-1)) and A.degree() == 0
                found += 1
            single_cases.append({"r":r,"s":s,"solutions":found})
        r0_solutions = 0
        for q,A,j in product(range(1,p),linear,range(4)):
            C,rem = divmod(q*(q-1)*Y**j,A)
            if rem or C.degree() > 1:
                continue
            W,rem = divmod(q*q*(q-2)*Y**j,A*A)
            if rem or W.degree() > 1:
                continue
            assert sum(int(a) != 0 for a in A) == 1
            r0_solutions += 1
        result.append({"p":p,"two_term_pairs":tested,"two_term_solutions":solutions,
                       "single_term_cases":single_cases,"r_zero_monomial_solutions":r0_solutions})
    return result


def top_six_possible(p,even,k,m):
    n,d = p-1,p-3
    odd = {p-x for x in even}
    u,v = (k-m) % n,(2*m-k) % n
    rows = []
    for j in (n-1,d,d-1,d-2,d-3,d-4):
        terms = {}
        for column,s in enumerate((d-2,d)):
            if s > j:
                frequency = (s+u*(s-j)) % n
                terms.setdefault(frequency,[0,0,0])[column] += (-1)**(s-j)*comb(s,j)
        terms.setdefault((v-u*j) % n,[0,0,0])[2] -= 1
        rows.extend(row for frequency,row in terms.items()
                    if frequency not in (even if j % 2 == 0 else odd))
    return coordinates_visible(rows,p,(1,2),3)


def check_top_six():
    tested,models = 0,[]
    for p in primerange(53,152):
        n,h,d = p-1,(p-1)//2,p-3
        for pair in combinations(range(6,d+1,2),2):
            even = set(pair)
            for k,m in product(pair,{p-x for x in pair}):
                possible = top_six_possible(p,even,k,m)
                expected = p % 4 == 3 and even == {d,h+3} and (k-m) % n == h
                assert possible == expected,(p,pair,k,m)
                if possible:
                    models.append({"p":p,"even_spectrum":pair,"q_weight":k,"a_weight":m})
                tested += 1
    return tested,models


def check_q_zeros():
    rows = []
    for p in (59,67,71):
        h,d = (p-1)//2,p-3
        k = h+3
        even,odd = {d,k},{3,h-2}
        tau = 3
        V = {0:-3,k:2,d:1}
        t = {b:tau*pow(b,h,p) % p for b in range(1,p)}
        q = {b:(pow(b,d,p)-pow(b,k,p)) % p for b in range(1,p)}
        L = {b:-q[b]*pow(tau,-2,p) % p for b in range(1,p)}
        assert q[1] == 0 and all(t.values())
        spectra = complete_matrix(p,V,t,L)
        for j,row in enumerate(spectra):
            allowed = set() if j == 0 else even if j % 2 == 0 else odd
            assert all(not value or frequency in allowed for frequency,value in enumerate(row))
        V[2],V[0] = 1,V[0]-1
        repaired = complete_matrix(p,V,t,L)
        assert repaired[1][h+2] == -2*tau % p != 0
        rows.append({"p":p,"q_zero_positions":sum(value == 0 for value in q.values()),
                     "V2_forbidden_frequency":h+2,"V2_forbidden_coefficient":repaired[1][h+2]})
    return rows


def check_929_descent():
    p,ell,e,xi = 929,7433,8,6561
    assert isprime(p) and isprime(ell) and ell == e*p+1 and pow(xi,p,ell) == 1 and xi != 1
    indices = bernoulli_indices(p)
    assert indices == [520,820]
    ring = fmpz_mod_poly_ctx(ell)
    X = ring([0,1])
    assert (X**e-1).gcd((1-X)**e-1).degree() == 0
    symbols = circular_symbols(p,ell,xi,(-2,-926,-520,-820))
    assert [digit for _,digit in symbols] == [519,181,797,834]
    relative = [relative_sum(p,k) for k in indices]
    class_number = check_relative_class_number(p,indices)
    assert class_number["relative_class_number_valuation"] == 2
    assert relative == [class_number["irregular_sums"][k] for k in indices]
    return {"p":p,"ell":ell,"e":e,"xi":xi,"indices":indices,
            "wendt_gcd_degree":0,"symbols":symbols,
            "relative_sums_mod_p_cubed":relative,"class_number":class_number}


def main():
    fibres = check_fibres()
    arcs = check_cyclic_arcs()
    polynomial = check_ordinary_polynomials()
    top_six,models = check_top_six()
    zeros = check_q_zeros()
    descent = check_929_descent()
    older_symbols = circular_symbols(157,419191,278049,(-2,-154))
    assert [digit for _,digit in older_symbols] == [0,131]
    names = (Path(__file__).name,"verify_second_case_involution_descent.py",
             "verify_second_case_quadratic_character.py","verify_second_case_sparse_dilation_seed.py",
             "verify_second_case_support_matrix.py")
    result = {
        "source_sha256":{name:hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest() for name in names},
        "fibre_correction_systems":fibres,"cyclic_arc_checks":arcs,
        "ordinary_polynomial_checks":polynomial,"top_six_systems":top_six,
        "surviving_monomial_correction_patterns":models,"q_zero_profile_checks":zeros,
        "descent_929":descent,
        "older_auxiliary_not_passing_double_symbol":{"p":157,"ell":419191,
                                                       "D2":0,"D_p_minus_3":131},
        "scope":"Full two-weight support retention with two nonzero circular symbols; no general seed theorem or complete FLT proof.",
    }
    path = Path(__file__).with_name("second_case_two_weight_correction_checks.json")
    path.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(f"Checked {fibres} fibre systems, {top_six} top-six systems, polynomial reductions and the 929 descent.")


if __name__ == "__main__":
    main()

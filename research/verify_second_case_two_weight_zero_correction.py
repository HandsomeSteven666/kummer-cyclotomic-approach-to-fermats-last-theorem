"""Audit the two-weight classification when the completion correction vanishes."""

import hashlib
import json
from itertools import combinations
from math import comb, gcd
from pathlib import Path

from flint import nmod_mat
from sympy import primerange

from verify_second_case_involution_descent import bernoulli_indices


def monomial_system(p,even,u):
    n,d = p-1,p-3
    odd = {p-k for k in even}
    degrees = list(range(2,d+1,2))
    rows = []
    for j in range(1,p-1):
        frequencies = {}
        for column,s in enumerate(degrees):
            if s > j:
                frequency = (s+u*(s-j)) % n
                frequencies.setdefault(frequency,[0]*len(degrees))[column] += (-1)**(s-j)*comb(s,j)
        rows.extend(row for frequency,row in frequencies.items()
                    if frequency not in (even if j % 2 == 0 else odd))
    return degrees,rows


def can_be_nonzero(rows,column,p,dimension,rank):
    unit = [0]*dimension
    unit[column] = 1
    return nmod_mat(rows+[unit],p).rank() > rank


def degree_blocks(p,u):
    n,d = p-1,p-3
    N = n//gcd(n,u+1)
    groups = {}
    for s in range(2,d+1,2):
        groups.setdefault(s % N,[]).append(s)
    return list(groups.values())


def block_rows(p,even,u,degrees):
    n = p-1
    odd = {p-k for k in even}
    rows = []
    for j in range(1,max(degrees)):
        frequency = (degrees[0]*(u+1)-u*j) % n
        if frequency not in (even if j % 2 == 0 else odd):
            rows.append([(-1)**(s-j)*comb(s,j) if s > j else 0 for s in degrees])
    return rows


def check_dense_block_equivalence():
    checked = 0
    for p in (53,59,61):
        pairs = list(combinations(range(6,p-2,2),2))[:5]
        if p % 4 == 3:
            pairs.append(((p+5)//2,p-3))
        for pair in pairs:
            for weight in pair:
                u = (3-weight) % (p-1)
                degrees,rows = monomial_system(p,set(pair),u)
                dense_rank = nmod_mat(rows,p).rank()
                dense_top = can_be_nonzero(rows,len(degrees)-1,p,len(degrees),dense_rank)
                total_rank = 0
                for block in degree_blocks(p,u):
                    local = block_rows(p,set(pair),u,block)
                    rank = nmod_mat(local,p).rank()
                    total_rank += rank
                    if p-3 in block:
                        block_top = can_be_nonzero(local,block.index(p-3),p,len(block),rank)
                assert total_rank == dense_rank and block_top == dense_top
                checked += 1
    return checked


def check_all_two_weight_monomials():
    systems,top_models,antipodal = 0,[],0
    for p in primerange(53,152):
        n,d,h = p-1,p-3,(p-1)//2
        for pair in combinations(range(6,d+1,2),2):
            even = set(pair)
            if pair[1]-pair[0] == h:
                assert h > 16
                antipodal += 1
            for weight in even:
                u = (3-weight) % n
                groups = degree_blocks(p,u)
                degrees = next(block for block in groups if d in block)
                rows = block_rows(p,even,u,degrees)
                rank = nmod_mat(rows,p).rank()
                top = can_be_nonzero(rows,degrees.index(d),p,len(degrees),rank)
                expected = p % 4 == 3 and even == {d,h+3} and u == h
                assert top == expected,(p,pair,u,top)
                if top:
                    free,dimension = [],0
                    for block in groups:
                        local = block_rows(p,even,u,block)
                        local_rank = nmod_mat(local,p).rank()
                        dimension += len(block)-local_rank
                        free.extend(s for j,s in enumerate(block)
                                    if can_be_nonzero(local,j,p,len(block),local_rank))
                    assert sorted(free) == sorted(even) and dimension == 2
                    top_models.append({"p":p,"even_spectrum":pair,"t_exponent":u,
                                       "allowed_V_coefficients":sorted(free),"kernel_dimension":2})
                systems += 1
    return systems,antipodal,top_models


def check_small_dilation_orders():
    rows = []
    for p in primerange(53,1001):
        n,h,d = p-1,(p-1)//2,p-3
        for u in range(1,n,2):
            N = n//gcd(n,u+1)
            L = N if N % 2 == 0 else 2*N
            if L > 4:
                continue
            if N == 1:
                assert (3-u) % n == 4
                continue
            first,second = (3-u) % n,(d+2*u) % n
            even = {first,second}
            odd = {(p-k) % n for k in even}
            if N == 2:
                assert u == h-1 and h % 2 == 0
                allowed = {j for j in range(1,n)
                           if (j-(h*j)) % n in (even if j % 2 == 0 else odd)}
                assert allowed == {n-4,n-3,h+4,h+5}
                assert 2*(min(allowed)-1) > n-4
            else:
                assert N == 4 and n % 8 == 0
                r = n//4
                assert r > 12
                allowed = {j for j in range(1,n)
                           if (2*r-u*j) % n in (even if j % 2 == 0 else odd)}
                assert allowed in ({n-4,n-3,r+4,r+5},{n-4,n-3,3*r+4,3*r+5})
                assert n-5 not in allowed and n-6 not in allowed
                D = n-3
                assert (-D*(D-1)*(D-2)*pow(12,-1,p)) % p != 0
            rows.append({"p":p,"t_exponent":u,"dilation_order":N,
                         "allowed_positive_shift_coefficients":sorted(allowed)})
    return rows


def check_reflection_coefficients():
    checks = 0
    for p in primerange(53,202):
        D = p-4
        leading,following = 1,-D*pow(2,-1,p) % p
        # Expand the two leading terms under X -> 1-X directly.
        at_next_even = (comb(D,D-3)*leading+comb(D-1,D-3)*following) % p
        assert at_next_even == -D*(D-1)*(D-2)*pow(12,-1,p) % p != 0
        checks += 1
    return checks


def main():
    small_actual = [{"p":p,"indices":bernoulli_indices(p)} for p in primerange(7,53)]
    assert [(r["p"],r["indices"]) for r in small_actual if r["indices"]] == [(37,[32])]
    dense_checks = check_dense_block_equivalence()
    systems,antipodal,models = check_all_two_weight_monomials()
    dilation = check_small_dilation_orders()
    reflection = check_reflection_coefficients()
    result = {
        "source_sha256":{name:hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
                         for name in (Path(__file__).name,"verify_second_case_involution_descent.py")},
        "two_weight_monomial_systems":systems,
        "dense_and_block_system_comparisons":dense_checks,
        "antipodal_spectra":antipodal,
        "nonhigh_top_coefficient_models":models,
        "small_dilation_order_checks":dilation,
        "reflection_coefficient_checks":reflection,
        "actual_small_prime_spectra":small_actual,
        "scope":"Classification conditional on vanishing zero-numerator correction; the correction branch and integer seed remain separate.",
    }
    path = Path(__file__).with_name("second_case_two_weight_zero_correction_checks.json")
    path.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(f"Checked {systems} complete monomial systems, {len(dilation)} small-order cases and {reflection} reflection coefficients.")


if __name__ == "__main__":
    main()

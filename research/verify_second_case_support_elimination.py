"""Explore support certificates for the completed cyclotomic symbol matrix."""

import hashlib
import json
from collections import Counter
from itertools import combinations, combinations_with_replacement, product
from math import comb, gcd
from pathlib import Path
from random import Random

from flint import nmod_mat
from sympy import divisors, primerange

from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_support_matrix import completed_coefficients, sumsets


def nonempty_subsets(values):
    values = sorted(values)
    for size in range(1, len(values)+1):
        yield from combinations(values,size)


def power_terms(values, degree, modulus, shift=0):
    result = {}
    for indices in combinations_with_replacement(values,degree):
        frequency = (sum(indices)+shift) % modulus
        result.setdefault(frequency,[]).append(indices)
    return result


def sumset(A,B,n):
    return {(a+b) % n for a in A for b in B}


def correction_witness(p, even, support):
    """A unique nonzero q-monomial outside the other side's spectrum."""
    n, d = p-1,p-3
    odd = {(p-k) % n for k in even}
    oo = sumset(odd,odd,n)
    square_allowed = sumset(oo,even,n)
    square = power_terms(support,2,n,d)
    if set(square).isdisjoint(square_allowed):
        return {"kind":"square_disjoint","degree":2}
    for frequency,terms in sorted(square.items()):
        if len(terms) == 1 and frequency not in square_allowed:
            return {"kind":"square_unique","degree":2,"frequency":frequency,
                    "indices":terms[0]}
    targets = [oo,sumset(oo,even,n)]
    for degree,allowed in zip((2,3),targets):
        counts = Counter({k:len(v) for k,v in power_terms(support,degree,n).items()})
        counts.update({k:len(v) for k,v in power_terms(support,degree-1,n,d).items()})
        for frequency,count in sorted(counts.items()):
            if count == 1 and frequency not in allowed:
                return {"kind":"mixed_unique","degree":degree,"frequency":frequency}
    return None


def regular_witness(p, even, support, max_degree=6):
    """A unique highest-power c monomial outside every lower contribution."""
    n, d = p-1,p-3
    odd = {(p-k) % n for k in even}
    for degree in range(2,min(max_degree,d-1)+1):
        blocked = set(even if degree % 2 == 0 else odd)
        for r in range(1,(degree-1)//2+1):
            blocked.update(power_terms(support,degree-2*r,n,2*degree-2-6*r))
        top = power_terms(support,degree,n,2*degree-2)
        if set(top).isdisjoint(blocked):
            return {"kind":"power_disjoint","degree":degree}
        for frequency,terms in sorted(top.items()):
            if len(terms) == 1 and frequency not in blocked:
                return {"kind":"power_unique","degree":degree,"frequency":frequency,"indices":terms[0]}
    return None


def certificate(p, even):
    singular = [(support,correction_witness(p,even,support))
                for support in nonempty_subsets(even)]
    odd = {(p-k) % (p-1) for k in even}
    regular = [(support,regular_witness(p,even,support))
               for support in nonempty_subsets(odd)]
    return {
        "correction_survivors":[s for s,w in singular if w is None],
        "regular_survivors":[s for s,w in regular if w is None],
        "correction_witnesses":[{"support":s,**w} for s,w in singular if w is not None],
        "regular_witnesses":[{"support":s,**w} for s,w in regular if w is not None],
    }


def congruence_exceptions(N,k):
    return (10 % N == 0 and (k+2) % N == 0,
            (3*k-4) % N == 0 and (2*k-8) % N == 0)


def congruence_certificate(p, even):
    N = p-1
    for k in even[1:]:
        N = gcd(N,k-even[0])
    k = even[0] % N
    exceptions = congruence_exceptions(N,k)
    return {"modulus":N,"residue":k,"exceptions":exceptions,
            "passes":not any(exceptions)}


def critical_fibre_possible(p,N,k,singular):
    """A necessary linear system after fixing the proof-forced fibre pattern."""
    d, m = p-3,(p-k) % N
    u = (k-m if singular else m-d) % N
    v = (2*m-k) % N
    degrees = [d-2,d]
    count = 2+int(singular)
    rows = []
    for j in (p-2,d,d-1,d-2,d-3):
        terms = {}
        for column,s in enumerate(degrees):
            if s > j:
                frequency = (s+u*(s-j)) % N
                terms.setdefault(frequency,[0]*count)[column] += (-1)**(s-j)*comb(s,j)
        if singular:
            frequency = (v-u*j) % N
            terms.setdefault(frequency,[0]*count)[-1] -= 1
        allowed = k % N if j % 2 == 0 else m
        rows.extend(row for f,row in terms.items() if f != allowed)
    top = [0,1]+[0]*int(singular)
    return nmod_mat(rows+[top],p).rank() > nmod_mat(rows,p).rank()


def ordered_terms(values,degree,n,shift=0):
    """Reference expansion by ordered words, independent of multiset enumeration."""
    terms = {}
    for word in product(values,repeat=degree):
        frequency = (sum(word)+shift) % n
        terms.setdefault(frequency,Counter())[tuple(sorted(word))] += 1
    return terms


def validate_witness(p,even,witness,correction):
    n,d = p-1,p-3
    odd = {(p-k) % n for k in even}
    support,degree = witness["support"],witness["degree"]
    if correction and witness["kind"].startswith("square_"):
        allowed = sumset(sumset(odd,odd,n),even,n)
        top = ordered_terms(support,2,n,d)
    elif correction:
        allowed = sumset(odd,odd,n)
        if degree == 3:
            allowed = sumset(allowed,even,n)
        top = ordered_terms(support,degree,n)
        lower = ordered_terms(support,degree-1,n,d)
        top = {f:{("top",mon):v for mon,v in mons.items()} for f,mons in top.items()}
        for f,mons in lower.items():
            top.setdefault(f,{}).update({("lower",mon):v for mon,v in mons.items()})
    else:
        allowed = set(even if degree % 2 == 0 else odd)
        for r in range(1,(degree-1)//2+1):
            allowed.update(ordered_terms(support,degree-2*r,n,2*degree-2-6*r))
        top = ordered_terms(support,degree,n,2*degree-2)
    if witness["kind"].endswith("disjoint"):
        assert set(top).isdisjoint(allowed)
    else:
        f = witness["frequency"]
        assert f not in allowed and len(top[f]) == 1
        assert next(iter(top[f].values())) % p != 0


def check_algebra():
    rng = Random(20261111)
    checked = 0
    for p in (7,11,17,29):
        d,n = p-3,p-1
        for _ in range(25):
            V = [rng.randrange(p) if j % 2 == 0 else 0 for j in range(p-2)]
            V[d] = rng.randrange(1,p)
            b,t,L = rng.randrange(1,p),rng.randrange(1,p),rng.randrange(p)
            C = completed_coefficients(p,V,b,t,L)
            a,q,c,z = [C[j] for j in (p-2,d,d-1,d-2)]
            D = d*V[d]*pow(b,d,p) % p
            assert (a*a*z-q*q*(q-2*D)) % p == 0
            assert (D*q*q-a*c*q+a*a*z) % p == 0
            R = completed_coefficients(p,V,b,t,0)
            c = R[d-1]
            for h in range(2,min(6,d-1)+1):
                rhs = sum(comb(d-2*r,h-2*r)*V[d-2*r]
                          *pow(d*V[d],-(h-2*r),p)
                          *pow(b,2*h-2-6*r,p)*pow(c,h-2*r,p)
                          for r in range((h-1)//2+1)) % p
                assert R[d-h] == rhs
            checked += 1
    return checked


def main():
    algebra_checks = check_algebra()
    fibre_checks = 0
    for p in primerange(7,102):
        for N in divisors(p-1):
            for k in range(N):
                if any(congruence_exceptions(N,k)):
                    continue
                for singular in (False,True):
                    assert not critical_fibre_possible(p,N,k,singular),(p,N,k,singular)
                    fibre_checks += 1
    improved,rows = [],[]
    irregular_count = single_count = witness_count = 0
    for p in primerange(7,10001):
        even = bernoulli_indices(p)
        if not even:
            continue
        irregular_count += 1
        coset = congruence_certificate(p,even)
        if len(even) < 2:
            assert coset["passes"]
            single_count += 1
            continue
        result = certificate(p,even)
        for key,correction in (("correction_witnesses",True),("regular_witnesses",False)):
            for witness in result[key]:
                validate_witness(p,even,witness,correction)
                witness_count += 1
        passed = not result["correction_survivors"] and not result["regular_survivors"]
        assert passed,(p,even,result)
        old = sumsets(p,even)
        if not old["disjoint"]:
            improved.append(p)
        rows.append({"p":p,"indices":even,"old_sumsets":old,
                     "congruence_certificate":coset,**result})
    assert improved == [929]
    synthetic = [{"p":p,"indices":J,**certificate(p,J)}
                 for p,J in ((19,[12,16]),(29,[6,20]),(29,[18,24]),(41,[8,28]))]
    assert not synthetic[1]["correction_survivors"] and not synthetic[1]["regular_survivors"]
    assert not synthetic[3]["correction_survivors"] and not synthetic[3]["regular_survivors"]
    assert synthetic[0]["correction_survivors"] and synthetic[2]["regular_survivors"]
    result = {
        "source_sha256":{name:hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
                         for name in (Path(__file__).name,"verify_second_case_support_matrix.py",
                                      "verify_second_case_involution_descent.py")},
        "algebra_checks":algebra_checks,"critical_fibre_system_checks":fibre_checks,
        "irregular_spectra_through_10000":irregular_count,
        "single_index_spectra":single_count,"multiple_index_spectra":len(rows),
        "independently_expanded_witnesses":witness_count,
        "multiple_spectra_passing_congruence_theorem":sum(r["congruence_certificate"]["passes"] for r in rows),
        "improved_actual_spectra":improved,"rows":rows,"synthetic":synthetic,
    }
    path = Path(__file__).with_name("second_case_support_elimination_checks.json")
    path.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(f"Checked {fibre_checks} fibre systems, {witness_count} witnesses, and {len(rows)} multiple-index spectra.")


if __name__ == "__main__":
    main()

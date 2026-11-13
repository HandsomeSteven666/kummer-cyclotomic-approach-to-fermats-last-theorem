"""Certify reflection rigidity for the three non-high Fermat cofactors."""

import json
from fractions import Fraction
from itertools import islice
from math import comb, factorial, gcd
from pathlib import Path

from sympy import bernoulli

from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_wendt_translation import complementary_residue, prime_factors


def rank_mod(rows, p):
    pivots = {}
    for row in rows:
        reduced = [x % p for x in row]
        for j in range(len(reduced)):
            coefficient = reduced[j]
            if not coefficient:
                continue
            if j in pivots:
                reduced = [(x-coefficient*y) % p for x,y in zip(reduced,pivots[j])]
            else:
                inverse = pow(coefficient,-1,p)
                pivots[j] = [x*inverse % p for x in reduced]
                break
    return len(pivots)


def reflection_rank(p, indices, center, sign):
    spectrum = sorted(set(indices) | {p-k for k in indices})
    if not spectrum:
        return 0,0
    matrix = [
        [((-1)**j*comb(d,j)*pow(center,d-j,p) if d >= j else 0)
         -sign*int(d == j) for d in spectrum] for j in range(spectrum[-1]+1)
    ]
    return rank_mod(matrix,p),len(spectrum)


def check_complement(p, k):
    assert 2 <= k <= p-3 and k % 2 == 0
    bases = list(islice((g for g in range(2,p) if pow(g,k,p) != 1),2))
    assert len(bases) == 2
    values = [complementary_residue(p,k,g) for g in bases]
    total = sum(pow(a,k,p*p) for a in range(1,p)) % (p*p)
    assert total % p == 0 and values[0] == values[1] == total//p
    return {"complement":k,"bases":bases,"residue":values[0]}


def main():
    limit = 10
    max_degree = (2*limit)*(2*limit+1)//2-1
    single_even_degree = (limit+1)*(limit+2)//2-1
    numbers = {k:Fraction(bernoulli(k)) for k in range(2,max_degree+1,2)}
    recurrence = {0:Fraction(1),1:Fraction(-1,2)}
    for k,value in numbers.items():
        recurrence[k] = -sum(comb(k+1,j)*b for j,b in recurrence.items())/(k+1)
        assert recurrence[k] == value
    nums = {k:abs(value.numerator) for k,value in numbers.items()}
    multiple = set()
    for k in nums:
        for j in range(2,k,2):
            multiple.update(p for p in prime_factors(gcd(nums[k],nums[j])) if p >= k+3)
    assert sorted(multiple) == [157,379,467,587,617,691,4003]
    ranks = []
    for p in sorted(multiple):
        indices = bernoulli_indices(p)
        odd = reflection_rank(p,indices,1,-1)
        even = reflection_rank(p,indices,2,1)
        assert odd[0] == odd[1] and even[0] == even[1]
        ranks.append({"p":p,"indices":indices,"odd_rank":odd[0],"even_rank":even[0]})

    odd_pairs = {(p,k) for k in range(2,2*limit+1,2)
                 for p in prime_factors(nums[k]) if p >= k+3 and p not in multiple}
    even_pairs = {(p,k) for k in range(2,2*limit+3,2)
                  for p in prime_factors(nums[k]) if p >= k+3 and p not in multiple}
    tanh = [Fraction(2**k*(2**k-1),factorial(k))*numbers[k]
            for k in range(2,2*limit+3,2)]
    shared = {(p,k) for k in range(2*limit+4,single_even_degree+1,2)
              for c in tanh for p in prime_factors(gcd(nums[k],abs(c.numerator)))
              if p >= k+3 and p not in multiple}
    assert shared == {(683,32)}
    results = []
    for mode,pairs in [("odd",odd_pairs),("even",even_pairs|shared)]:
        for p,k in sorted(pairs):
            complement = p-1-k if mode == "odd" else p+1-k
            row = check_complement(p,complement)
            assert row["residue"] != 0
            results.append({"mode":mode,"p":p,"k":k,**row})
    # Formal nonzero profiles show the spectral criterion is not automatic.
    synthetic = [reflection_rank(29, list(range(4,27,2)), c, e) for c,e in [(1,-1),(2,1)]]
    assert all(r < n for r,n in synthetic)
    record = {"irregularity_limit":limit,"max_degree":max_degree,
              "single_even_max_degree":single_even_degree,"exceptional_ranks":ranks,
              "complementary_residues":results,"synthetic_rank_and_dimension":synthetic}
    path = Path(__file__).with_name("second_case_cofactor_spectra_checks.json")
    path.write_text(json.dumps(record,indent=2)+"\n",encoding="utf-8")
    print(f"Checked seven full spectra and {len(results)} complementary residues.")


if __name__ == "__main__":
    main()

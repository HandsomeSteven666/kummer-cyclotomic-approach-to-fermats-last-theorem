"""Check completed symbol rows and size-free support retention."""

import hashlib
import json
from math import comb
from pathlib import Path
from random import Random

from flint import fmpz_mod_poly_ctx, nmod_mat
from sympy import isprime, primerange, primitive_root

from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_sparse_dilation_seed import circular_symbols, relative_sum


def completed_coefficients(p, V, b, t, correction):
    """Compare finite interpolation with the coefficient formula."""
    def value(x):
        return sum(a*pow(x,j,p) for j,a in enumerate(V)) % p

    raw = [(value(b*(i-t))-value(b*i)+correction*int(i == t)) % p for i in range(1,p)]
    mean = -sum(raw) % p
    centered = [(x-mean) % p for x in raw]
    direct = [-sum(y*pow(i,-j,p) for i,y in enumerate(centered,1)) % p
              for j in range(p-1)]
    formula = [0]+[
        (pow(b,j,p)*sum(comb(k,j)*a*pow(-b*t,k-j,p)
                       for k,a in enumerate(V) if k > j)
         -correction*pow(t,-j,p)) % p for j in range(1,p-1)
    ]
    assert formula == direct
    d = p-3
    a,b1,c,d1 = [direct[j] for j in (p-2,p-3,p-4,p-5)]
    assert (b1*b1-a*c-d*V[d]*pow(b,d,p)*b1) % p == 0
    return direct


def pattern_possible(p, k, singular):
    n, d, m = p-1, p-3, p-k
    degrees = list(range(2,d+1,2))
    u = (k-m if singular else m-d) % n
    v = (2*m-k) % n
    count = len(degrees)+int(singular)
    rows = []
    for j in range(1,p-1):
        frequencies = {}
        for column,s in enumerate(degrees):
            if s > j:
                freq = (s+u*(s-j)) % n
                frequencies.setdefault(freq,[0]*count)[column] += (-1)**(s-j)*comb(s,j)
        if singular:
            freq = (v-u*j) % n
            frequencies.setdefault(freq,[0]*count)[-1] -= 1
        allowed = k if j % 2 == 0 else m
        rows.extend(row for freq,row in frequencies.items() if freq != allowed)
    top = [int(j == len(degrees)-1) for j in range(count)]
    rank = nmod_mat(rows,p).rank()
    return nmod_mat(rows+[top],p).rank() > rank


def check_small_models():
    exceptions = []
    tests = 0
    for p in primerange(7,102):
        for k in range(4,p-2,2):
            for singular in (False,True):
                result = pattern_possible(p,k,singular)
                if result:
                    exceptions.append([p,k,singular])
                if p not in (11,17):
                    assert not result
                tests += 1
    assert all(bernoulli_indices(p) == [] for p in (5,7,11,13,17))
    return tests,exceptions


def sumsets(p, indices):
    n = p-1
    even = set(indices)
    odd = {p-k for k in indices}
    def add(A,B):
        return {(a+b) % n for a in A for b in B}
    shifted = {(k-2) % n for k in indices}
    return {
        "shifted_even":sorted(shifted),
        "even_plus_even":sorted(add(even,even)),
        "odd_plus_odd":sorted(add(odd,odd)),
        "disjoint":not shifted & (add(even,even)|add(odd,odd)),
    }


def check_actual_symbols(p, ell, xi, indices, symbols):
    """Interpolate individual eta symbols, independently of product formulas."""
    e, h = (ell-1)//p, (p-1)//2
    logs = {pow(xi,j,ell):j for j in range(p)}
    values = {}
    for i in range(1,p):
        eta = (pow(xi, (1-i)*pow(2,-1,p) % p, ell)
               *(1-pow(xi,i,ell))*pow(1-xi,-1,ell)) % ell
        values[i] = logs[pow(eta,e,ell)]
    assert values[1] == 0
    assert all(values[i] == values[p-i] for i in values)
    coefficients = [-sum(values[i]*pow(i,-j,p) for i in values) % p
                    for j in range(p-1)]
    assert all(coefficients[j] == 0 for j in range(1,p-1,2))
    weights = indices+[p-3]
    digits = [sum(pow(i,-k,p)*values[i] for i in range(1,h+1)) % p
              for k in weights]
    assert digits == [digit for _,digit in symbols]
    assert coefficients[p-3] == -2*digits[-1] % p != 0
    matrix = [[digit*pow(b,k,p) % p for k,digit in zip(indices,digits)]
              for b in range(1,p)]
    assert nmod_mat(matrix,p).rank() == len(indices)
    return {"top_even_coefficient":coefficients[p-3],
            "conjugate_detection_rank":len(indices)}


def check_relative_class_number(p, indices):
    """Check every odd character sum, including the root-of-unity term."""
    modulus = p**3
    teich = [pow(a,p*p,modulus) for a in range(1,p)]
    valuations = {}
    irregular_sums = {}
    for k in range(2,p,2):
        value = sum(a*pow(w,k-p,modulus)
                    for a,w in enumerate(teich,1)) % modulus
        assert value != 0
        valuation = 0
        while value % p**(valuation+1) == 0:
            valuation += 1
        valuations[k] = valuation
        assert valuation == (0 if k == p-1 else 1+int(k in indices))
        if k in indices:
            irregular_sums[k] = value
    class_valuation = 1+sum(v-1 for v in valuations.values())
    assert class_valuation == len(indices)
    return {"odd_character_count":len(valuations),
            "relative_class_number_valuation":class_valuation,
            "irregular_sums":irregular_sums}


def main():
    rng = Random(20261111)
    interpolation_tests = 0
    for p in (7,11,17,29,37):
        for _ in range(50):
            V = [rng.randrange(p) if j % 2 == 0 else 0 for j in range(p-2)]
            V[-1] = rng.randrange(1,p)
            b,t,correction = rng.randrange(1,p),rng.randrange(1,p),rng.randrange(p)
            completed_coefficients(p,V,b,t,correction)
            interpolation_tests += 1
    model_tests,exceptions = check_small_models()
    p,ell,e = 157,419191,2670
    assert isprime(p) and isprime(ell) and ell == e*p+1 and e % p
    indices = bernoulli_indices(p)
    assert indices == [62,110]
    sets = sumsets(p,indices)
    assert sets["disjoint"]
    g = int(primitive_root(ell))
    xi = pow(g,e,ell)
    power_root = pow(g,p,ell)
    H = {pow(power_root,i,ell) for i in range(e)}
    assert len(H) == e
    pairs = [(a,(1-a) % ell) for a in sorted(H) if (1-a) % ell in H]
    assert all(a == ell-1 or b == ell-1 or a*b % ell == 1 for a,b in pairs)
    ring = fmpz_mod_poly_ctx(ell)
    X = ring([0,1])
    gcd = (X**e-1).gcd((1-X)**e-1).monic()
    assert gcd == X*X-X+1
    assert len(pairs) == gcd.degree() == 2
    symbols = circular_symbols(p,ell,xi,(-62,-110,-154))
    assert all(d for _,d in symbols)
    actual_symbols = check_actual_symbols(p,ell,xi,indices,symbols)
    relative = [relative_sum(p,k) for k in indices]
    assert all(x % (p*p) == 0 and x != 0 for x in relative)
    class_number = check_relative_class_number(p,indices)
    assert [class_number["irregular_sums"][k] for k in indices] == relative
    assert 108*p*e >= (p-2)**3
    result = {
        "source_sha256":{
            name:hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
            for name in (Path(__file__).name,
                         "verify_second_case_involution_descent.py",
                         "verify_second_case_sparse_dilation_seed.py")},
        "interpolation_checks":interpolation_tests,
        "single_character_pattern_checks":model_tests,
        "synthetic_surviving_patterns":exceptions,
        "descent":{"p":p,"ell":ell,"e":e,"xi":xi,"irregular_indices":indices,
                   "spectrum_sumsets":sets,"raw_wendt_pairs":pairs,
                   "wendt_gcd_coefficients":[int(c) for c in gcd],
                   "symbols":symbols,"individual_symbol_checks":actual_symbols,
                   "relative_sums_mod_p_cubed":relative,
                   "all_relative_character_checks":class_number},
    }
    path = Path(__file__).with_name("second_case_support_matrix_checks.json")
    path.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(f"Checked {interpolation_tests} completed rows, {model_tests} spectra and the 157 descent.")


if __name__ == "__main__":
    main()

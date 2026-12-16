"""Integer certificates for equal-degree products, residue phases, and height bounds."""

from fractions import Fraction
from math import comb, factorial, gcd, isqrt, prod

import numpy as np
from flint import fmpz_mat, nmod_poly
from sympy import bernoulli, factorint, primerange, primitive_root


def irregular_weights(p):
    # Coefficients of Z/(exp(Z)-1) mod p through degree p-3.
    reciprocal_factorials = [1]
    for n in range(1, p):
        reciprocal_factorials.append(reciprocal_factorials[-1]*pow(n, -1, p) % p)
    series = nmod_poly(reciprocal_factorials[1:], p).inverse_series_trunc(p-2)
    return {w for w in range(2, p-1, 2) if not series[w]}


def power_sum_weights(p):
    """Faulhaber gives sum(a**w, 1<=a<p) = p B_w mod p^2 for the even indices used here."""
    assert p < 10000  # int64 products of two reduced residues fit in this range.
    modulus = p*p
    x = np.arange(1,p,dtype=np.int64)
    squares = x*x % modulus
    powers = np.ones_like(x)
    found = set()
    for w in range(2,p-1,2):
        powers = powers*squares % modulus
        total = int(powers.sum()) % modulus
        assert total % p == 0
        if total == 0:
            found.add(w)
    return found


def collision_degree(labels, conditions, p, max_degree):
    """First D with more degree-D multisets than p**conditions signatures."""
    if labels < 2 or max_degree < 1:
        return None
    threshold = p**conditions
    low, high = 0, min(1, max_degree)
    while comb(labels+high-1, high) <= threshold:
        if high == max_degree:
            return None
        low, high = high, min(2*high, max_degree)
    while high-low > 1:
        mid = (low+high)//2
        if comb(labels+mid-1, mid) <= threshold:
            low = mid
        else:
            high = mid
    return high


SHORT_PAIRS = {
    59: ((1,9,10), (2,2,4)),
    149: ((1,48,50), (2,35,36)),
    233: ((1,37,51), (2,23,64)),
    257: ((1,), (16,)),
    263: ((2,16), (7,25)),
    293: ((1,16,103), (2,17,105)),
    347: ((1,17), (4,20)),
    389: ((1,46,160), (2,45,158)),
}


def split_cost(p, spectrum):
    g = (p-1)//2
    weights = set(range(2, p-1, 2))
    all_bad = {w for w in weights if gcd(w-1, p-1) > 1}
    options = []
    degree = collision_degree(g, len(spectrum | all_bad), p, p-1)
    if degree is not None:
        options.append(degree)
    odd_primes = [int(q) for q in factorint(g) if q != 2]
    subtotal = 0
    for q in odd_primes:
        local = {w for w in weights if (w-1) % q == 0}
        direct = collision_degree(g, len(spectrum | local), p, p-1)
        coset = collision_degree(g//q, sum(w % q == 0 for w in spectrum), p, (p-1)//q)
        costs = [v for v in (direct, q*coset if coset else None) if v is not None]
        if not costs:
            break
        subtotal += min(costs)
    else:
        if odd_primes:
            options.append(subtotal)
    if p in SHORT_PAIRS:
        left, right = SHORT_PAIRS[p]
        assert sorted(left) != sorted(right) and len(left) == len(right)
        assert all((sum(pow(i,w,p) for i in left)-sum(pow(i,w,p) for i in right)) % p == 0
                   for w in spectrum | all_bad)
        options.append(len(left))
    return min(options, default=p)


def single_prime_bound(p, spectrum):
    g = (p-1)//2
    best = (Fraction(1), 0, 0)
    for d in range(1, min(50,p-1)+1):
        n = comb(g+d-1, d)
        k = 0
        modulus = p**(len(spectrum)+1)
        while k < g and modulus < n:
            k += 1
            modulus *= p
        if k and Fraction(g*d,p*k) < best[0]:
            best = (Fraction(g*d,p*k), d, k)
    return best


def higher_order_bound(p, spectrum):
    """Search finite sufficient conditions (13), using integer comparisons throughout."""
    g = (p-1)//2
    j = len(spectrum)
    d0 = collision_degree(g,j,p,p-1)
    best = (Fraction(1), 0, 0, 0)
    if d0 is None:
        return best
    for d in range(1,min(40,p-1)+1):
        start = 0
        for w in sorted(spectrum):
            location = w//2-1
            if location >= start+2*d:
                break
            if location >= start:
                start = location+1
        valuation_bound = 2*start+4*d
        n = comb(g+d-1,d)
        for order in range(2,2+isqrt(p//(2*d))):
            if order > 2 and (valuation_bound+4 >= p or valuation_bound*comb(order,2) >= p-1):
                break
            if 6*d0*order**2*g >= (p-1)*(6*(p-d0)-4):
                break
            if order*(6*p-4) <= 6*d+4*order**2:
                continue
            fiber_bound = ((g+gcd(g,*(w//2 for w in spectrum)))//2
                           if order == 2 else (order-1)*g+1)
            modulus = fiber_bound*p**(j+1)
            k = 0
            while modulus < n and k < g:
                k += 1
                modulus *= p
            if k:
                beta = Fraction(d*g,order*p*k)
                if beta < best[0]:
                    best = (beta,d,k,order)
    return best


def check_sparse_differences(p, d):
    """Exact lambda-adic values modulo p in F_p[L]/L^(p-1), for every tested subset pair."""
    from itertools import combinations

    order = p-1
    generator = nmod_poly([1,1],p)
    powers = [nmod_poly([1],p)]
    for i in range(1,p):
        powers.append((powers[-1]*generator).truncate(order))
    units = []
    for i in range(1,(p+1)//2):
        n = pow(i,-1,p)
        geom = sum((powers[i*t%p] for t in range(n)),nmod_poly([],p))
        conj = sum((powers[-i*t%p] for t in range(n)),nmod_poly([],p))
        units.append((geom*conj).truncate(order))
    # Negative and nonnegative Laurent powers give an independent valuation prediction.
    seen = {}
    for group in combinations(range(1,len(units)+1),d):
        value = sum((units[i-1] for i in group),nmod_poly([],p))
        key = tuple(int(value[n]) for n in range(4*d+1))
        assert key not in seen
        seen[key] = group
    examples = list(seen.items())[:50]
    for (a,left),(b,right) in combinations(examples,2):
        v = next(n for n,(x,y) in enumerate(zip(a,b)) if x != y)
        moment = next(m for m in range(-1,2*d)
                      if (sum(pow(i,2*m,p) for i in left)-sum(pow(i,2*m,p) for i in right)) % p)
        assert v == 2+2*moment


def check_contact():
    """Evaluate unexpanded p-th roots mod q^10 and verify the cofactor cancellation."""
    p, order = 37, 3
    groups = ((2,3,5),(1,2,4),(1,3,6),(1,1,7))
    checked = 0
    for q in primerange(2*p+1, 5000):
        if (q-1) % p:
            continue
        modulus = q**10
        z = pow(int(primitive_root(q)), (q-1)//p*q**9,modulus)
        assert z != 1 and pow(z,p,modulus) == 1
        kappa = 2-z-pow(z,-1,modulus)
        units = {i:kappa*pow(2-pow(z,i,modulus)-pow(z,-i,modulus),-1,modulus) % modulus
                 for group in groups for i in group}
        columns, evaluations = [], []
        for group in groups:
            derivs = [1]+[0]*order
            for i in group:
                factor = [pow(units[i],n,modulus)*prod(1-h*p for h in range(n))
                          for n in range(order+1)]
                derivs = [sum(comb(n,j)*derivs[n-j]*factor[j] for j in range(n+1)) % modulus
                          for n in range(order+1)]
            columns.append(derivs)
            value = prod(1+p*units[i]*q*q for i in group) % modulus
            root = pow(value,pow(p,-1,q**9),modulus)
            assert pow(root,p,modulus) == value
            evaluations.append(root)
        coeffs = [(-1)**j*int(fmpz_mat([[col[n] for i,col in enumerate(columns) if i != j]
                                         for n in range(order)]).det()) % modulus
                  for j in range(order+1)]
        leading = sum(a*col[order] for a,col in zip(coeffs,columns))*pow(factorial(order),-1,q) % q
        if not leading:
            continue
        result = sum(a*x for a,x in zip(coeffs,evaluations)) % modulus
        assert result % q**(2*order+1) == leading*q**(2*order)
        checked += 1
        if checked == 3:
            break
    assert checked == 3


def check_phase_rule(p):
    """Check the Fourier support of the Frobenius equation on a full character basis."""
    g = (p-1)//2
    for l in range(1, p):
        for w in range(2, p-1, 2):
            v = tuple(pow(s,w,p) for s in range(1,g+1))
            residual = tuple((v[min(s*l % p, -s*l % p)-1]-l*x) % p
                             for s,x in enumerate(v,1))
            assert residual == tuple((pow(l,w,p)-l)*x % p for x in v)
            if not any(residual) and l != 1:
                assert gcd(w-1,p-1) > 1


def main():
    check_contact()
    for p in (7,13,17,37,59):
        check_phase_rule(p)
    for p,d in ((37,2),(59,3),(67,2)):
        check_sparse_differences(p,d)
    total = two = majority = 0
    higher_counts = {}
    for p in primerange(7, 10000):
        spectrum = irregular_weights(p)
        if p <= 257:
            assert spectrum == {w for w in range(2,p-1,2) if bernoulli(w).p % p == 0}
        if p in (37,59,149,157,263,347,839,1283,3617,9923):
            assert power_sum_weights(p) == spectrum
        if not spectrum:
            continue
        total += 1
        cost = split_cost(p,spectrum)
        fraction = Fraction(p-cost,p)
        bound,d,k = single_prime_bound(p,spectrum)
        beta,hd,hk,order = higher_order_bound(p,spectrum)
        final_bound = min(bound,beta)
        guaranteed = max(1, int(fraction//final_bound)+1)
        higher_counts[guaranteed] = higher_counts.get(guaranteed,0)+1
        majority += fraction > Fraction(1,2)
        if fraction >= bound and bound < 1:
            two += 1
        if p in (37,59,149,157,263,347,839,1283,3617,9923):
            print(f"p={p}, weights={sorted(spectrum)}, cost={cost}, single={bound} (D={d}, k={k}), "
                  f"higher={beta} (D={hd}, k={hk}, K={order}); primes >= {guaranteed}")
    print(f"{total} irregular primes below 10000; split fraction >1/2: {majority}; "
          f"first-order test gives two primes for {two} exponents.")
    print(f"After higher-order tests, at least two fully split primes for "
          f"{sum(n for lower,n in higher_counts.items() if lower >= 2)} exponents.")
    assert total == majority == 497 and min(higher_counts) >= 2
    print("Guaranteed number of fully split primes using both tests (lower bound: exponents):",
          sorted(higher_counts.items()))


if __name__ == "__main__":
    main()

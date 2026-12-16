"""Certify all primitive conductor layers below the cyclotomic-norm cutoff.

Use exact arithmetic throughout. Only q(q-1) coefficients are stored for a
test, irrespective of the conductor q**e. Run with no arguments for all three
prime towers, or pass one or more of 127, 157, 197 to select towers.
"""
from sys import argv

import numpy as np
from flint import fmpz_poly, nmod_poly
from sympy import primitive_root, totient


def base_character(q, g):
    y = nmod_poly([0, 1], 5)
    divisor = y ** (q-1) - 1
    representatives = [pow(g, i, q) for i in range(q-1)]
    for box in range(10):
        coefficients = [int(s % 10 == box) for s in representatives]
        divisor = divisor.gcd(nmod_poly(coefficients, 5))
    assert divisor.degree() == 1
    root = next(t for t in range(1, 5) if divisor(t) == 0)
    assert pow(root, (q-1)//2, 5) == 4
    lifted = pow(root, 5, 25)
    b1 = sum(s * pow(lifted, i, 25) for i, s in enumerate(representatives))
    return root, b1 * pow(q, -1, 25) % 25


def trace_polynomials(q, n, teich_powers, y, exponent_positions):
    # The i,k entry is the ordinary representative of y*zeta^i*(1+k*n/q).
    # Its bottom and top digit separately determine it modulo 10.
    m = n // q
    base = [(y*t) % n for t in teich_powers]
    bottom = np.array([b % m % 10 for b in base], dtype=np.int64)[:, None]
    top = np.array([b // m for b in base], dtype=np.int64)[:, None]
    slope = np.array([b % q for b in base], dtype=np.int64)[:, None]
    digits = (top + slope*np.arange(q)) % q
    residues = (bottom + (m % 10)*digits) % 10
    u = residues % 5
    v = n % 5
    # n**r*(B_r(s/n)-B_r), with the cubic multiplied by 2.
    for weights in (u, u*(u-v), u*(u-v)*(2*u-v), u**2*(u-v)**2):
        coefficients = np.empty(q*(q-1), dtype=np.int64)
        coefficients[exponent_positions] = weights
        yield nmod_poly((coefficients % 5).tolist(), 5)


def certify_tower(q):
    g = int(primitive_root(q))
    assert pow(5, q-1, q*q) != 1
    degree = int(totient(q-1))
    bound = (2*q*(q-1)) ** degree
    last_e, n = 1, q
    while n // q <= bound:
        last_e += 1
        n *= q
    last_e -= 1
    assert q**(last_e-1) <= bound < q**last_e
    yvar = nmod_poly([0, 1], 5)
    order = q*(q-1)
    primitive_mask = (yvar**order - 1) // (yvar**(q-1) - 1)
    odd_mask = primitive_mask.gcd(yvar**(order//2) + 1)
    even_mask = primitive_mask.gcd(yvar**(order//2) - 1)
    assert odd_mask*even_mask == primitive_mask
    positions = (q*np.arange(q-1)[:, None] + (q-1)*np.arange(q)) % order
    assert len(np.unique(positions)) == order
    n, t = q, g
    for e in range(2, last_e+1):
        n *= q
        t = pow(t, q, n)
        assert t % q == g and pow(t, q-1, n) == 1
        teich_powers = [1]
        for _ in range(q-2):
            teich_powers.append(teich_powers[-1]*t % n)
        original = list(trace_polynomials(q, n, teich_powers, 1, positions))
        for r, poly in enumerate(original, 1):
            mask = odd_mask if r % 2 else even_mask
            assert poly.gcd(mask).degree() == 0, (q, e, r)
        if e >= 3:
            translated = list(trace_polynomials(q, n, teich_powers, 2, positions))
            for low, high, mask in ((0,2,odd_mask), (1,3,even_mask)):
                determinant = original[low]*translated[high] - original[high]*translated[low]
                assert determinant.gcd(mask).degree() == 0, (q, e, "pair", low, high)
    result = base_character(q, g)
    assert result == {127:(4,20), 157:(3,20), 197:(3,5)}[q]
    assert pow(2, q-1, q*q) != 1
    valuations = base_class_valuations(q, g)
    assert valuations == {127:(1,0,1,0), 157:(1,0,1,2), 197:(1,0,2,0)}[q]
    assert exact_base_class_checks(q, g) == (valuations[0], valuations[2], valuations[1]+valuations[3])
    print(f"q={q} d={degree} e=2..{last_e}: four parity gcds=1; "
          f"both trace determinants pass for e>=3; base={result}; valuations={valuations}", flush=True)


def base_class_valuations(q, g):
    # Nontrivial q-component. Split the product over odd characters by the
    # power j=0..3 of the Teichmueller character on (Z/5)^*.
    precision = 12
    modulus = 5**(precision+1)
    subgroup_order = q-1
    s_values = [pow(g, i, q) for i in range(subgroup_order)]
    y = fmpz_poly([0, 1])
    valuations = []
    for j in range(4):
        sign = -1 if j % 2 == 0 else 1
        factors = y**(subgroup_order//2) - sign
        if sign == 1:
            factors //= y - 1
        if j == 0:
            coefficients = s_values
        else:
            def numerator(s):
                return sum(a*pow(a % 5, j*5**precision, modulus)
                           for a in range(s, s+5*q, q) if a % 5)
            base = numerator(0)
            differences = [numerator(s)-base for s in s_values]
            assert all(d % 5 == 0 for d in differences)
            coefficients = [(d//5) % (modulus//5) for d in differences]
        norm = int(factors.resultant(fmpz_poly(coefficients))) % (modulus//5)
        assert norm
        valuation = 0
        while norm % 5 == 0:
            norm //= 5
            valuation += 1
        valuations.append(valuation)
    return tuple(valuations)


def exact_base_class_checks(q, g):
    # Independent Gaussian-integer character sums over the full interval
    # [1,5q), with no Teichmueller approximation and no constant subtraction.
    m = q-1
    residues = [pow(g, j, q) for j in range(m)]
    logarithms = {s:i for i,s in enumerate(residues)}
    real, imag, quadratic = ([0]*m for _ in range(3))
    for s in range(1, 5*q):
        if s % q == 0 or s % 5 == 0:
            continue
        position = logarithms[s % q]
        # Complex character sends 2 modulo 5 to i.
        coefficient = {1:(1,0), 2:(0,1), 4:(-1,0), 3:(0,-1)}[s % 5]
        real[position] += s*coefficient[0]
        imag[position] += s*coefficient[1]
        quadratic[position] += s*(1 if s % 5 in (1,4) else -1)
    y = fmpz_poly([0, 1])
    odd = y**(m//2) + 1
    even_new = (y**(m//2) - 1) // (y-1)
    gaussian_norm = fmpz_poly(real)**2 + fmpz_poly(imag)**2
    def v5(integer):
        assert integer
        exponent = 0
        while integer % 5 == 0:
            integer //= 5
            exponent += 1
        return exponent
    return (v5(odd.resultant(fmpz_poly(residues))),
            v5(odd.resultant(fmpz_poly(quadratic)))-odd.degree(),
            v5(even_new.resultant(gaussian_norm))-2*even_new.degree())


if __name__ == "__main__":
    for prime in map(int, argv[1:] or (127, 157, 197)):
        certify_tower(prime)

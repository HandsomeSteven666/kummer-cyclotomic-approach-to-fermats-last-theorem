"""Frobenius computation of the dyadic logarithm of the Gross--Rohrlich trace."""

from fractions import Fraction
from math import comb


def valuation(x):
    if not x:
        return float("inf")
    return ((x.numerator & -x.numerator).bit_length()
            - (x.denominator & -x.denominator).bit_length())


def residue(x, bits):
    """Rational representative modulo 2**bits, including nonintegral balls."""
    order = valuation(x)
    if order >= bits:
        return Fraction(0)
    scale = Fraction(2)**order
    unit = x/scale
    modulus = 1 << (bits-order)
    return scale*((unit.numerator*pow(unit.denominator, -1, modulus)) % modulus)


def step(p, a, b, nterms):
    carry_a, aa = divmod(2*a, p)
    carry_b, bb = divmod(2*b, p)
    factor, exact = [Fraction(1)], [Fraction(0)]
    for k in range(2*nterms+2):
        denom = aa+bb+p*k
        ratio = Fraction(aa+p*k, denom)
        trace = 2 if (aa+2*bb+p*k) % 3 == 0 else -1
        trace *= (-1)**(aa+bb+k)
        factor.append(ratio*factor[-1])
        exact.append(ratio*exact[-1] - Fraction(trace, denom))
    coefficient = Fraction(2)
    f = c = Fraction(0)
    for n in range(nterms):
        for j in range(n+carry_b+1):
            k = n+carry_a+j
            weight = (-1)**j * comb(n+carry_b, j) * coefficient
            f += weight*factor[k]
            c += weight*exact[k]
        coefficient *= Fraction(2*(a+b+p*n), p*(n+1))
    # For n>=nterms, the term valuation is >= n+1-2 floor(log2(p*(2n+5))).
    # Bound the infinite tail uniformly using blocks nterms+l and log2(1+l/(nterms+2)).
    bits = nterms-1-2*(p*(2*nterms+5)).bit_length()
    return residue(f, bits), residue(c, bits), bits


def add(x, y):
    a, n = x
    b, m = y
    bits = min(n, m)
    return residue(a+b, bits), bits


def mul(x, y):
    a, n = x
    b, m = y
    bits = min(n+min(valuation(b), m), m+min(valuation(a), n))
    return residue(a*b, bits), bits


def bernstein_step(p, a, b, nterms):
    """Alternative reduction retaining the two powers t^r (1-t)^s separately."""
    i, aa = divmod(2*a, p)
    j, bb = divmod(2*b, p)
    memo = {(0, 0): (Fraction(1), Fraction(0))}

    def reduce(r, s):
        if (r, s) in memo:
            return memo[r, s]
        D = aa+bb+p*(r+s-1)
        if s:
            rr, ss = r, s-1
            multiplier, sign = bb+p*ss, 1
        else:
            rr, ss = r-1, s
            multiplier, sign = aa+p*rr, -1
        x, y = aa+p*rr, bb+p*ss
        trace = (2 if (x+2*y) % 3 == 0 else -1) * (-1)**(x+y)
        f, c = reduce(rr, ss)
        memo[r, s] = multiplier*f/D, (multiplier*c + sign*trace)/D
        return memo[r, s]

    fsum = csum = Fraction(0)
    coeff = Fraction(2)
    for n in range(nterms):
        f, c = reduce(n+i, n+j)
        fsum += coeff*f
        csum += coeff*c
        coeff *= Fraction(2*(a+b+p*n), p*(n+1))
    bits = nterms-1-2*(p*(2*nterms+5)).bit_length()
    return residue(fsum, bits), residue(csum, bits), bits


def cycle(p, a, b, nterms, reduction=step):
    pairs = []
    x, y = a, b
    while not pairs or (x, y) != (a, b):
        pairs.append((x, y))
        x, y = 2*x % p, 2*y % p
    steps = [reduction(p, x, y, nterms) for x, y in pairs]
    C, F = (Fraction(0), 1000), (Fraction(1), 1000)
    for f, c, bits in steps:
        C = add(C, mul(F, (c, bits)))
        F = mul(F, (f, bits))
    assert valuation(F[0]) > 0 and F[1] > 0
    denominator = 1-F[0]
    value = mul(C, (residue(1/denominator, F[1]), F[1]))
    results = {}
    # Traverse backwards from the solved initial value.
    for pair, (f, c, bits) in reversed(list(zip(pairs, steps))):
        value = add(mul((f, bits), value), (c, bits))
        results[pair] = value
    return results


def trace_coordinates(p, u, v, nterms=56):
    values = {}
    coords = {}
    for k in range(1, p):
        a, b, c = (k*t % p for t in (u, v, -u-v))
        if a+b+c != p:
            continue
        if (a, b) not in values:
            values.update(cycle(p, a, b, nterms))
        val, bits = values[a, b]
        val *= -3 if (a+b-p) % 2 else 3
        key = tuple(sorted((a, b, c)))
        if key in coords:
            older, precision = coords[key]
            assert valuation(val-older) >= min(bits, precision)
        coords[key] = residue(val, bits), bits
    return sorted(coords.items())


def certify_class_group_37():
    """Real circular unit index mod 37 and the exact relative class number."""
    from sympy import Matrix, Symbol, bernoulli, numer, resultant

    p, ell, z = 37, 149, 16
    logs = {pow(z, i, ell): i for i in range(p)}
    assert len(logs) == p and pow(z, p, ell) == 1
    rows = []
    for i in range(1, 18):
        q = pow(z, i, ell)
        row = []
        for a in range(2, 19):
            real_unit = pow(q, (1-a)*19 % p, ell)*(1-pow(q, a, ell))*pow(1-q, -1, ell)
            row.append(logs[pow(real_unit, 4, ell)])
        rows.append(row)
    assert Matrix(rows).det() % p == 36
    t = Symbol("T")
    values = [pow(2, i, p) for i in range(36)]
    assert len(set(values)) == 36
    character_sum = sum(a*t**i for i, a in enumerate(values))
    assert abs(resultant(t**18+1, character_sum, t)) == 37*74**17
    assert [k for k in range(2, 36, 2) if numer(bernoulli(k)) % p == 0] == [32]


if __name__ == "__main__":
    p = 37
    direct = cycle(p, 1, 4, 56)
    alternative = cycle(p, 1, 4, 62, bernstein_step)
    expected = [2, 8, 2, 12, 4, 14, 0, 8, 6, 2, 8, 4, 8, 12, 8, 12, 4, 10]
    output, pivots = [], []
    for k in range(1, p):
        a, b, c = k, 4*k % p, -5*k % p
        if a+b+c != p:
            continue
        l, bits = direct[a, b]
        other, other_bits = alternative[a, b]
        assert min(bits, other_bits) >= 12
        assert valuation(l-other) >= min(bits, other_bits)
        output.append(int(residue(l*(-1 if (a+b-p)%2 else 1), 4)))
        if min(a, b, c) <= 2:
            pivots.append(k)
    assert output == expected and pivots == [1, 2, 7, 19, 22, 28]
    certify_class_group_37()
    q = sum(t*((pow(t,36,37**2)-1)//37) for t in (1,4,-5)) % 37
    assert q == 21 and 40*q % 37 == 26 == 10**2 % 37
    print("Full quotient trace mod 16:", output)
    for triple, (value, bits) in trace_coordinates(37, 3, 4):
        assert bits >= 8 and valuation(value) >= 0
        print(triple, int(residue(value, 8)), bits)

"""Arithmetic checks for the six norm forms and their real signatures."""

from fractions import Fraction
from math import comb, factorial, isqrt, prod

from flint import nmod_poly
from sympy import factorint, primitive_root, resultant, symbols

from verify_fermat_joint_jacobi_weights import missing_weights


def moments(p, t):
    return [pow(i, -t, p)*pow(p-1, -1, p) % p for i in range(1, p)]


def check_residues(p, ell):
    generator = int(primitive_root(ell))
    z = pow(generator, (ell-1)//p, ell)
    log = {pow(z, i, ell): i for i in range(p)}
    beta = next(i for i in range(1, ell) if pow(i, p, ell) == 2)
    passed = 0
    for j in range(p):
        roots = [(1-beta*pow(z, j+i, ell)) % ell for i in range(p)]
        table = [log[pow(x, (ell-1)//p, ell)] for x in roots]
        good = True
        for t in range(3, p-1, 2):
            if t in missing_weights(p):
                continue
            coefficients = moments(p, t)
            radical = prod(pow(unit, a, ell) for unit, a in zip(roots[1:], coefficients)) % ell
            symbol = log[pow(radical, (ell-1)//p, ell)]
            for k in (0, -1, 4):
                odd = sum(a*(table[i]-table[-i]+k*i*log[pow(z, (ell-1)//p, ell)])
                          for i, a in enumerate(coefficients, 1))
                assert (odd-2*symbol) % p == 0
            good &= not symbol
        passed += good
    return passed


def check_truncations(p):
    pi = nmod_poly([0, 1], p)
    modulus = pi**(p-1)
    units = [(1-2*(1+pi).pow_mod(i, modulus)) % modulus for i in range(p)]
    for t in range(3, p-1, 2):
        coefficients = moments(p, t)
        delta = [sum(a*comb(i, k) for i, a in enumerate(coefficients, 1)) % p
                 for k in range(t+1)]
        assert delta == [0]*t+[pow(factorial(t), -1, p)]
        digit = 2*sum(pow(i, t-1, p)*pow(2, -i, p) for i in range(1, p)) % p
        for j in (0, 1, p-1):
            unit = nmod_poly([1], p)
            # Divide out the constant term before choosing unsigned exponent representatives.
            for i, a in enumerate(coefficients, 1):
                unit = unit*(-units[(j+i) % p]).pow_mod(a, modulus) % modulus
            expected = (1+digit*pow(factorial(t), -1, p)*pi**t) % modulus
            assert (unit-expected) % (pi**(t+1)) == 0


def rank(p):
    missing = missing_weights(p)
    q = (pow(2, p-1, p*p)-1)//p
    if q:
        assert 3 not in missing
        return (p-1)//2-2-len(missing)
    weights = [pow(2, -j, p) for j in range(1, p)]
    steps = [j*j % p for j in range(1, p)]
    surviving = set()
    for t in range(1, p-1, 2):
        if t > 1 and sum(weights) % p:
            surviving.add(t)
        weights = [a*b % p for a, b in zip(weights, steps)]
    count = len(surviving-missing)
    bound = (isqrt(1+4*(p-3))-1)//2
    assert count >= bound-1-len(missing)
    return count


def logarithmic_digits(p, argument):
    """Euler derivatives of log(1-argument*exp(T)) modulo p, through degree p-2."""
    factorials = [1]
    for k in range(1, p-1):
        factorials.append(factorials[-1]*k % p)
    exponential = nmod_poly([pow(f, -1, p) for f in factorials], p)
    unit = 1-argument*exponential
    derivative = (unit.derivative()*unit.inverse_series_trunc(p-2)).truncate(p-2)
    return [0]+[int(derivative[k-1])*factorials[k-1] % p for k in range(1, p-1)]


def local_vector(p, slope):
    if slope % p == 0:
        raise ValueError("A projective unit slope is required")
    first = logarithmic_digits(p, 2)
    if (slope+2) % p:
        second = logarithmic_digits(p, -2*pow(slope, -1, p) % p)
    else:
        factorials = [1]
        for k in range(1, p):
            factorials.append(factorials[-1]*k % p)
        quotient = nmod_poly([pow(f, -1, p) for f in factorials[1:]], p)
        derivative = (quotient.derivative()*quotient.inverse_series_trunc(p-3)).truncate(p-3)
        second = [0]+[int(derivative[k-1])*factorials[k-1] % p for k in range(1, p-2)]
    # Extract all binomial shifts in one polynomial composition.
    polynomial = nmod_poly([0, 0]+[(-1)**k*first[k]*second[p-k] if k >= 3 else 0
                                   for k in range(2, p-1)], p)
    shifted = polynomial.compose(nmod_poly([1, 1], p))
    missing = missing_weights(p)
    return {t: int(shifted[t]) for t in range(3, p-1, 2) if first[t] and t not in missing}


def check_tame_reciprocity(p):
    """Pair two projections of 1-2*zeta using only primes dividing 2^p-1."""
    first = logarithmic_digits(p, 2)
    pairs = range(2, p-1)
    tame = dict.fromkeys(pairs, 0)
    for prime, multiplicity in factorint(2**p-1).items():
        ell = int(prime)
        z = pow(2, -1, ell)
        logs = {pow(z, i, ell): i for i in range(p)}
        for j in range(1, p):
            xi = pow(z, pow(j, -1, p), ell)
            symbols_at_prime = {h: j*logs[pow((1-2*pow(xi, h, ell)) % ell,
                                                (ell-1)//p, ell)]
                                for h in range(1, p) if h != j}
            for k in pairs:
                a, b = moments(p, k), moments(p, p-k)
                value = sum(digit*(a[h-1]*b[j-1]-b[h-1]*a[j-1])
                            for h, digit in symbols_at_prime.items())
                tame[k] += multiplicity*value
    constants = set()
    for k, value in tame.items():
        wild = (-1)**k*first[k]*first[p-k] % p
        if wild:
            constants.add(value*pow(wild, -1, p) % p)
        else:
            assert value % p == 0
    assert len(constants) == 1 and 0 not in constants
    return constants.pop()


def independent_fifth_digit(p):
    """Recompute the weight-five digit without formal series or polynomial shifts."""
    terms = [pow(2, -j, p) for j in range(1, p)]
    digits = [0, 0]
    for k in range(2, p-1):
        terms = [value*j % p for j, value in enumerate(terms, 1)]
        digits.append((-1)**(k+1)*2*sum(terms) % p)
    return sum((-1)**k*comb(k, 5)*digits[k]*digits[p-k] for k in range(5, p-1)) % p


def surviving_unit_slopes(p):
    digits = logarithmic_digits(p, 2)
    missing = missing_weights(p)
    weights = [t for t in range(p-2, 2, -2) if digits[t] and t not in missing]
    h = nmod_poly([0, 1], p)
    candidates = h**p-h
    derivatives = [None, h]
    tested = []
    reduced = []
    for t in weights:
        while len(derivatives) <= p-t:
            derivatives.append(h*(1-h)*derivatives[-1].derivative())
        poly = sum((-1)**k*(comb(k, t) % p)*digits[k]*derivatives[p-k]
                   for k in range(t, p-1))
        assert poly.degree() == p-t
        quotient, remainder = divmod(poly, h*(1-h))
        assert not remainder
        reduced.append(quotient)
        candidates = candidates.gcd(poly)
        tested.append(t)
        if candidates.degree() == 2:
            break
    regular = [a for a in range(1, p) if a != p-2 and
               not candidates(2*pow(a+2, -1, p) % p)]
    if not any(local_vector(p, -2).values()):
        regular.append(p-2)
    return tested, regular, reduced


def check_real_signatures():
    for n in (3, 5, 11, 37):
        for a in (Fraction(1, 2), Fraction(2, 3)):
            s = [-a, -a]+[Fraction(3)]*(n-2)
            u = [Fraction(1)]*n
            v = [Fraction(2)]*n
            t = [sum(values) for values in zip(s, u, v)]
            assert all(x > 0 for x in t+u+v)
            assert sum(x < 0 for x in s) == 2
            assert prod(t) == (3-a)**2*6**(n-2)
            assert prod(s) == a*a*3**(n-2)
        # Bracket the IVT solution for positive data with T=S+U+V.
        S, U, V = 1, 1, 1
        b = 100
        a = Fraction(1, b**(n-2))
        assert (2-a)**2*(2+b*b)**(n-2) > S+U+V
        a = Fraction(2)-Fraction(1, 100)**n
        # c+(1/a^2)^(1/(n-2)) <=3 for a>=1.
        assert (2-a)**2*3**(n-2) < S+U+V


if __name__ == "__main__":
    X, W, U = symbols("X W U")
    for p in (5, 7, 11):
        assert resultant(X**p-2, W+X*U, X).expand() == W**p+2*U**p
    samples = ((5, 151), (5, 185951), (7, 631), (11, 331), (37, 11471))
    counts = {pair: check_residues(*pair) for pair in samples}
    assert 0 < sum(counts.values()) < sum(p for p, _ in samples)
    for p in (5, 7, 11, 37, 59):
        check_truncations(p)
    print("Independent tame reciprocity multipliers:",
          {p: check_tame_reciprocity(p) for p in (5, 7, 11, 13, 17, 19, 31, 37)})
    ranks = {p: rank(p) for p in (37, 59, 157, 257, 1093, 3511)}
    assert ranks[37] == 15
    for p in (1093, 3511):
        tested, regular, reduced = surviving_unit_slopes(p)
        assert tested == [p-4, p-6] and not regular
        assert reduced[0].gcd(reduced[1]).is_one()
        print("Unit slope certificate:", p, tested, [v.coeffs() for v in reduced], regular)
        for slope in (-1, -2, 1):
            vector = local_vector(p, slope)
            assert len(vector) == ranks[p]
            if slope == -1:
                assert [t for t, v in vector.items() if not v] == [3]
                assert vector[5] == independent_fifth_digit(p) == {1093: 979, 3511: 18}[p]
            if slope == -2:
                assert vector[3] == {1093: 872, 3511: 1898}[p]
            first = next(((t, v) for t, v in vector.items() if v), None)
            print("Local vector (p, slope, nonzero, first):", p, slope,
                  sum(bool(v) for v in vector.values()), first)
    check_real_signatures()
    print("Passing residue embeddings by (p, ell):", counts)
    print("Certified ranks:", ranks)
    print("Norm resultants, three translated expansions, and real signature checks passed.")

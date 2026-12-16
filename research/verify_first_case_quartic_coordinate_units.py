"""Verify the two marked quartics, local Lucas identity, and finite sieve."""

from flint import fmpz_poly, nmod_poly
from sympy import primerange


X = fmpz_poly([0, 1])
EISENSTEIN = X**4 - 3*X**3 + 5*X**2 - 3*X + 1
TENTH = X**4 - X**3 + X**2 - X + 1


def check_norms():
    for f, expected, q, marks in (
        (EISENSTEIN, (19, 9, 19), 19, (4, 5)),
        (TENTH, (11, 25, 11), 11, (7, 8)),
    ):
        numerators = (X**2 + X - 1, (1-X)**2-X, 1+X-X**2)
        assert f.resultant(X) == f.resultant(1-X) == 1
        assert tuple(f.resultant(g) for g in numerators) == expected
        for i, b in enumerate(marks):
            assert f(b) % q == 0 and numerators[2*i](b) % q == 0
            assert numerators[2-2*i](b) % q != 0
    assert TENTH(2) % 11 == 0
    assert all(h(2) % 11 for h in (X**2+X-1, 1+X-X**2))
    assert 2*3*5*7*11*3*7**2 == 339570


def hensel_lift(polynomial, root, prime, precision):
    derivative = polynomial.derivative()
    modulus = prime
    for _ in range(1, precision):
        modulus *= prime
        root = (root - int(polynomial(root))*pow(int(derivative(root)), -1, modulus)) % modulus
    return root


def lucas_pair(n, coefficient, modulus):
    """Return U_n and U_(n+1) for U_(n+2)=coefficient*U_(n+1)+U_n."""
    a, b = 0, 1
    for bit in bin(n)[2:]:
        even = a*(2*b-coefficient*a) % modulus
        odd = (a*a+b*b) % modulus
        if bit == "0":
            a, b = even, odd
        else:
            a, b = odd, (coefficient*odd+even) % modulus
    return a, b


def check_local_formula():
    cases = 0
    for p in primerange(59, 4000):
        if p % 3 != 1:
            continue
        for value, _ in nmod_poly(EISENSTEIN.coeffs(), p).roots():
            t = int(value)
            for depth in (2, 5):
                modulus = p**depth
                z = hensel_lift(EISENSTEIN, t, p, depth)
                w = (z+pow(z, -1, modulus)-1) % modulus
                eta = (1-z)*pow(w, -1, modulus) % modulus
                assert (w*w-w+1) % modulus == 0
                assert eta*eta % modulus == z
                assert (eta*eta+w*eta-1) % modulus == 0
                s = pow(eta, p-1, modulus)
                lucas, _ = lucas_pair(p-1, -w, modulus)
                assert lucas*(eta+pow(eta,-1,modulus)) % modulus == (s-pow(s,-1,modulus)) % modulus
                lift_exponent = p**(depth-1)
                teich_sum = (pow(t,lift_exponent,modulus)+pow(1-t,lift_exponent,modulus)-1) % modulus
                assert (teich_sum == 0) == (lucas == 0)
                cases += 1
    return cases


def check_finite_sieve():
    counted = 0
    survivors = []
    for p in primerange(7, 3_000_001):
        if p % 3 != 1:
            continue
        modulus = p*p
        for value, _ in nmod_poly(EISENSTEIN.coeffs(), p).roots():
            t = int(value)
            counted += 1
            if (pow(t,p,modulus) + pow(1-t,p,modulus)-1) % modulus == 0:
                survivors.append((p,t))
    assert counted == 216565 and not survivors
    return counted


if __name__ == "__main__":
    check_norms()
    print("Exact norms and distinct prime-ideal markings verified.")
    print("Direct Teichmuller and Lucas comparisons:", check_local_formula())
    print("Quartic roots through 3000000 tested at precision two:", check_finite_sieve())

"""Check the Kummer classes of the external cofactor on local Fermat branches."""

from fractions import Fraction
from itertools import product
from math import gcd, prod

from sympy import Poly, Symbol, factorint
from sympy.ntheory.modular import crt

from verify_second_case_central_derivative_circular_unit import is_prime, residues
from verify_second_case_central_root_height_from_marked_high_primes import (
    principal_root, root_labels, valuation,
)


def residue(x, modulus):
    x = Fraction(x)
    return x.numerator * pow(x.denominator, -1, modulus) % modulus


def unit_read(x, q, symbol):
    x = Fraction(x)
    v = valuation(abs(x.numerator), q) - valuation(x.denominator, q)
    return v, symbol(residue(x / Fraction(q)**v, q))


def homogeneous_phi(p, x, y, modulus):
    return sum(pow(x, i, modulus)*pow(y, p-1-i, modulus) for i in range(p)) % modulus


def local_branches(p, q, w):
    precision = 4*w + 8
    modulus = q**precision
    t = 3*q**w if q != 3 else 2*q**w
    alpha = 2 if q != 2 else 3
    a, c = alpha**p, alpha**p*t
    z = principal_root(1+t**p, p, q, precision)
    average = sum(pow(z, k, modulus) for k in range(p))*pow(p, -1, modulus)
    U = principal_root(average, p, q, precision)
    m = alpha*principal_root(1+t, p, q, precision)
    v0 = alpha*principal_root(z-t, p, q, precision)
    labels = root_labels(p, q, precision)
    symbol = residues(p, q)[2] if len(labels) > 1 else lambda x: 0
    M = (p-1)*(2*p-1)//3
    gamma = 2 if q == 2 else 1
    h = 3
    for eps, rho in product(labels, repeat=2):
        v = -eps*v0 % modulus
        R = rho*alpha**(p-1)*U % modulus
        n = Fraction(-c, R)
        assert (pow(a, p, modulus)+pow(-a*z, p, modulus)+pow(c, p, modulus)) % modulus == 0
        assert (pow(m, p, modulus)-a-c) % modulus == 0
        assert (pow(v, p, modulus)+a*z-c) % modulus == 0
        assert (pow(residue(n, modulus), p, modulus)-p*a*(1-z)) % modulus == 0
        # Pick the other support factors as local units, imposing n=p^h ABD.
        A = 7 if q != 7 else 3
        B = 3 if q != 3 else 7
        if eps % q == 1:
            if rho % q == 1:
                A *= q**w
            else:
                B *= q**w
        D = n / (p**h*A*B)
        Y = -2*D/gamma
        X = (m+v)*D*p/(gamma*n)
        period = q**(2*w+1)
        P = homogeneous_phi(p, residue(X, period), residue(Y, period), period)*pow(p, -1, period) % period
        W = Fraction(P, B**2)
        w_val, w_sym = unit_read(W, q, symbol)
        assert w_val == 0
        if eps % q != 1:
            target = 1 / (p*X*B**2)
            alternative = Fraction(gamma*A*R*p**(h-2), B*rho*(1-eps))
            assert unit_read(alternative/target, q, symbol) == (0, 0)
        elif rho % q == 1:
            target = 1 / (Y*B**2)
        else:
            target = Fraction(M, 2*p**2)*Fraction(c, B)**2 / (Y*(rho-1))
            singular_v, singular_s = unit_read(X/Y-rho, q, symbol)
            predicted_v, predicted_s = unit_read(Fraction(rho*M*c*c, 2*p*p), q, symbol)
            assert (singular_v, singular_s) == (predicted_v, predicted_s) == (2*w, predicted_s)
        assert unit_read(target, q, symbol) == (0, w_sym)
        if p % 4 == 3 and q == 2 and w == 1:
            phi8 = homogeneous_phi(p, residue(X, 8), residue(Y, 8), 8)
            assert phi8 * pow(p*B*B, -1, 8) % 8 == 5
    return len(labels)**2


def oriented_test(p, q, Y):
    z, roots, symbol, values = residues(p, q)
    delta = (q-1)//p % p
    even = {k: -sum(values[i]*pow(i, -k, p) for i in range(1, p)) % p
            for k in range(2, p-1, 2)}
    accepted = []
    for j in range(1, p):
        value_E = (p-1)*values[j]-symbol(p)
        for i in range(2, p):
            value_E += pow(i, -1, p)*(values[(i-1)*j % p]-values[i*j % p])
        direct = (value_E+symbol(p*Y*(1-roots[j]))) % p
        fourier = (symbol(Y)+delta*j*pow(2,-1,p)
                   +sum((k+1)*c*pow(j,k,p) for k,c in even.items())) % p
        assert direct == fourier
        # Independent product at the marked pole with a varying local C.
        C = (j+1)**2 if (j+1) % q else 1
        raw = pow(z,-1,q)
        for k in range(1, p):
            base = roots[j]*C*pow(p,-1,q) if k == j else roots[j]-roots[k]
            raw = raw*pow(base, (-2*pow(k,-1,p)) % p, q) % q
        assert (j*symbol(raw)+2*(value_E+symbol(C))) % p == 0
        if direct == 0:
            accepted.append(j)
    if delta:
        assert all(p-j not in accepted for j in accepted)
        if not any(even.values()):
            unique = -2*symbol(Y)*pow(delta,-1,p) % p
            assert accepted == ([unique] if unique else [])
    return accepted


def wild_checks():
    samples = 0
    for p, h, k in product((5,7,11,13), (3,4,6), (1,2)):
        e = 2*h-2
        mod = p**(e+2)
        for beta, delta in product(range(4), repeat=2):
            B, D = 1+p*beta, 1+p*delta
            Y = -k*D
            X = Y*(1+3*p**e)
            phi = homogeneous_phi(p, X, Y, p*mod)
            assert phi % p == 0
            P = phi//p
            assert valuation((P-pow(Y,p-1,mod)) % mod, p) == e
            W = P*pow(B,-2,mod) % mod
            mismatch = (delta+2*beta-(k**(p-1)-1)//p) % p
            assert (W-1) % (p*p) == (-p*mismatch) % (p*p)
            samples += 1
    return samples


def check_axis_resultants():
    u = Symbol("u")
    examples = {5: ((41,32),(593,0),(821,482)), 7: ((17,0),(31,0)),
                11: ((23,5),(24421,19147),(30757,5684))}
    for p, roots in examples.items():
        first = Poly((1-u**p)**p-1, u)
        second = Poly(p**(p-1)*(1+u)**p-2**p*(1-u**p), u)
        # The ideal combination is an independent integer certificate for
        # every prime power modulus, without dividing at the common root.
        s, t, common = first.gcdex(second)
        H = abs(int(first.resultant(second)))
        assert H % p and common == Poly(1, u, domain="QQ")
        left = (H*s).set_domain("ZZ")
        right = (H*t).set_domain("ZZ")
        assert left*first+right*second == Poly(H, u)
        for q, root in roots:
            assert H % q == first.eval(root) % q == second.eval(root) % q == 0
            assert q % (p*p) != 1
    return sum(map(len, examples.values()))


def translated_pairs():
    total = 0
    for p, ell, w, D in ((5,11,1,31),(5,11,5,31),(7,29,2,43),(11,23,1,67)):
        e, B, Y = 4, ell**w, -2*D
        modulus = ell**(2*w+1)
        rho = root_labels(p,ell,2*w+1)[1]
        X = int(crt((modulus,p**(e+1),D,2),
                    (Y*rho*(1+ell**(2*w)),Y+p**e,1,1))[0])
        gap = X-Y
        s = 2*p*B**3*prod(q for q in factorint(D*abs(gap)) if q != p)
        digits = set()
        for t in range(p):
            U, V = X+t*s, Y+t*s
            assert gcd(U,V) == 1 and U-V == gap
            phi = sum(U**i*V**(p-1-i) for i in range(p))
            W, remainder = divmod(phi,p*B**2)
            assert remainder == 0 and gcd(W, 2*p*B*D) == 1
            digits.add(W % (p*p))
            total += 1
        assert digits == {1+p*i for i in range(p)}
    return total


def main():
    cases = [(5,2),(5,11),(5,101),(7,2),(7,29),(7,197),(11,23),(11,727)]
    tame = sum(local_branches(p,q,w) for p,q in cases for w in (1,2,p))
    labels = 0
    for p in (5,7,11,13):
        for q in range(p+1, 1000, p):
            if is_prime(q):
                for Y in (-1,-2,-7):
                    if Y % q:
                        oriented_test(p,q,Y)
                        labels += p-1
    special = 211
    assert is_prime(special) and (special-1) % 25
    z, _, symbol, _ = residues(5, special)
    assert symbol((1+z)**2*pow(z,-1,special)) == 0
    assert oriented_test(5,special,-1) == [] and oriented_test(5,special,-2) == [4]
    print(f"{tame} local Fermat branches, {wild_checks()} wild comparisons, "
          f"{labels} Fourier orientations checked.")
    print(f"Three integer resultant identities and {check_axis_resultants()} common roots checked.")
    print(f"{translated_pairs()} integral translates checked, including w=p and w prime to p.")
    print(f"p=5, q={special}: Y=-1 admits no orientation; "
          f"Y=-2 admits {oriented_test(5,special,-2)}.")


if __name__ == "__main__":
    main()

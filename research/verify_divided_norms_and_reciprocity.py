"""Check integral quotients over Z[zeta_p] and their tame and wild local values."""

from math import comb, factorial, prod

from flint import fmpz_mod_poly_ctx, fmpz_mpoly_ctx, fmpz_poly
from sympy import Poly, bernoulli, cancel, resultant, symbols

from verify_fermat_linear_root_sum import power_root
from verify_fermat_ordinary_coordinate_characters import CyclotomicRing
from verify_marked_norm_fibers import lift_simple_root, root_mod_prime
from verify_six_norms_and_residual_branches import norm_form


def divided_forms(p):
    ctx = fmpz_mpoly_ctx.get(("a", "b", "c", "z"))
    a, b, c, z = ctx.gens()
    e = p - 1
    phi = sum(z**j for j in range(p))
    u, alpha = 1 + z, a + z*b
    V = alpha + u*c
    X, Y, Z = a + b, b + c, a + c
    P = sum(a**(e-j)*(-z*b)**j for j in range(p))

    def norm(x, y, xi):
        pi = 1 - xi
        numerator = (x-(1+xi)*y)**p + (x+(1+xi)*y)**p + (pi*y-x)**p
        quotient, remainder = divmod(numerator % phi, x-pi*y)
        assert remainder % phi == 0
        return quotient % phi

    # For the swapped variables Z contains a, so divide in the first
    # orientation before substituting the involution.
    L = norm(X, Y, z)
    M = L.compose(b, a, c, z**e) % phi
    forms = []
    for value in (L, M):
        quotient, remainder = divmod((value + 2**e*(c**e-u*P)) % phi, V)
        assert remainder % phi == 0
        U = quotient % phi
        difference = alpha*value - V*(alpha*U-(2*c)**e)
        assert (difference - 2**e*u*(a**p+b**p+c**p)) % phi == 0
        assert all(sum(powers[:3]) == e-1 for powers in U.to_dict())
        forms.append(U)
    cusp = (forms[0] + z*forms[1]).compose(-z*b, b, c, z) % phi
    A2_unit = z**(p-3)*(1+z+z*z)
    expected = 2**(e-2)*comb(p, 3)*u**2*(1+z**e)*A2_unit*b**(e-2)*c
    assert (cusp-expected) % phi % (c*c) == 0
    return [U.to_dict() for U in forms]


def specialise(forms, p, modulus, a, b, c):
    values = (a, b, c)
    powers = [[pow(value, i, modulus) for i in range(p)] for value in values]
    result = []
    for terms in forms:
        coeffs = [0]*p
        for (i, j, k, exponent), coefficient in terms.items():
            coeffs[exponent] += int(coefficient)*powers[0][i]*powers[1][j]*powers[2][k]
        result.append(tuple(n % modulus for n in coeffs))
    return result


def wild_check(p, h, scale, forms):
    e = p-1
    N = e*(e*h-1)+1
    digits = e*h+p+8
    ring = CyclotomicRing(p, p**digits)
    c = scale*p**h
    b = -power_root(1+c**p, p, digits)
    Uy, Uz = specialise(forms, p, ring.modulus, 1, b, c)
    assert ring.pi_valuation(Uy) == ring.pi_valuation(Uz) == e-1
    even_y = ring.mul(Uy, ring.sigma(Uy, e))
    even_z = ring.mul(Uz, ring.sigma(Uz, e))
    assert ring.pi_valuation(ring.add(even_y, even_z, -1)) == 2*(e-1)+e*h
    phi = fmpz_poly([1]*p)
    norm_difference = int(phi.resultant(fmpz_poly(list(Uy))) - phi.resultant(fmpz_poly(list(Uz))))
    assert norm_difference % p**(e-1+h) == 0 and norm_difference % p**(e+h)
    numerator = ring.mul(ring.monomial(2), ring.mul(Uy, ring.sigma(Uz, e)))
    denominator = ring.mul(Uz, ring.sigma(Uy, e))
    assert ring.pi_valuation(ring.add(numerator, denominator, -1)) == N+2*(e-1)
    # Cancel p-powers before taking another pth power, to retain precision.
    modulus = ring.modulus
    for _ in range(2):
        factor = p if all(x % p == 0 for x in numerator+denominator) else 1
        numerator, denominator = (tuple(x//factor for x in t) for t in (numerator, denominator))
        modulus //= factor
    ring = CyclotomicRing(p, modulus)
    for power in (2, p):
        difference = ring.add(ring.power(numerator, power), ring.power(denominator, power), -1)
        assert ring.pi_valuation(difference) == N+(power == p)*e+power*ring.pi_valuation(denominator)


def tame_check(p, q, w, forms):
    digits = p*w+3
    modulus = q**digits
    xi = lift_simple_root(root_mod_prime(p, q), p, 1, q, digits)
    c, b = q**w, 1
    a = lift_simple_root(-xi, p, -1-c**p, q, digits)
    vals = specialise(forms, p, modulus, a, b, c)
    Uy, Uz = [sum(v*pow(xi, j, modulus) for j, v in enumerate(t)) % modulus for t in vals]
    assert Uy % q and Uz % q
    assert (Uy+xi*Uz) % q**w == 0 and (Uy+xi*Uz) % q**(w+1)
    for U in (Uy, Uz):
        F = ((a+xi*b)*U - (2*c)**(p-1)) % modulus
        assert (-F-(2*c)**(p-1)) % q**(p*w) == 0
        assert F % q**((p-1)*w) == 0 and F % q**((p-1)*w+1)


def exterior_model(p, gamma, q, root, a0, b0):
    def evaluate(a, digits):
        modulus = q**digits
        xi = lift_simple_root(root, p, 1, q, digits)
        b = lift_simple_root(b0, p, -1-a**p, q, digits)
        X, Y, Z = a+b, b+1, a+1
        alpha, V = a+xi*b, Z+xi*Y
        den = pow(V, -1, modulus)
        L = norm_form(X, Y, xi, p, modulus)
        M = norm_form(X, Z, pow(xi, -1, modulus), p, modulus)
        U = (L*den + 2**(p-1)*pow(alpha, -1, modulus)) % modulus
        return U, -2*alpha*L*den % modulus, -2*alpha*M*den % modulus

    power = (q-1)//p
    assert all(pow(r*pow(b0+1, -1, q), power, q) == 1
               for r in (a0+1, gamma*(a0+b0)))
    U, theta_y, theta_z = evaluate(a0, 1)
    assert U == 0 and theta_y == pow(2, p, q)
    assert pow(theta_z, power, q) not in (0, 1) and pow(p, power, q) != 1
    derivative = (evaluate(a0+q, 2)[0]-evaluate(a0, 2)[0])//q % q
    assert derivative
    for w in (1, 2, 3):
        a = a0
        for j in range(1, w+1):
            value = evaluate(a, j+1)[0]
            digit = (q**w-value)//q**j * pow(derivative, -1, q) % q
            a += digit*q**j
        assert evaluate(a, w+1)[0] == q**w
    return derivative, pow(theta_z, power, q), pow(p, power, q)


def obstruction(t):
    return (2*t+1)*(6*t**3+39*t*t+17*t+2)


def first_case_resultant():
    x = symbols("x")
    A = obstruction(x*(x+1))
    B = cancel(x**8*obstruction((x+1)/x**2))
    assert abs(resultant(A, B, x)) == 2**11*3**5*5**6*241**2*601**2
    for p, linear in ((241, 90), (601, -151)):
        gcd = Poly(A, x, modulus=p).gcd(Poly(B, x, modulus=p))
        assert gcd == Poly(x*x+linear*x+1, x, modulus=p)
        roots = [v for v in range(p) if (v*v+linear*v+1) % p == 0]
        quotients = [(pow(v, p, p*p)+pow(-1-v, p, p*p)+1) % (p*p)//p for v in roots]
        assert quotients == ([135, 71] if p == 241 else [])


def first_case_cubic(p):
    ctx = fmpz_mod_poly_ctx(p)
    T = ctx([0, 1])
    precision, target = T**6, T**4
    xi = 1-T
    inverse = xi.inverse_mod(precision)

    def divided(x, zeta):
        a, b, c = -1-x, x, 1
        X, Y, Z = a+b, b+c, a+c
        alpha, V = a+zeta*b, Z+zeta*Y
        P = (a**p+b**p)*alpha.inverse_mod(precision) % precision
        def norm(y, root):
            u, pi = 1+root, 1-root
            numerator = ((X-u*y).pow_mod(p, precision)
                         + (X+u*y).pow_mod(p, precision)
                         + (pi*y-X).pow_mod(p, precision))
            return numerator*(X-pi*y).inverse_mod(precision) % precision
        common = pow(2, p-1, p)*(1-(1+zeta)*P)
        den = V.inverse_mod(precision)
        return tuple((value+common)*den % precision for value in
                     (norm(Y, zeta), norm(Z, zeta.inverse_mod(precision))))

    for x in range(1, p-1):
        Uy, Uz = divided(x, xi)
        bar_y, bar_z = divided(x, inverse)
        assert Uy[0] == Uz[0] == 0 and Uy[1] and Uz[1]
        num = (Uy*bar_z % precision) // T**2
        den = (Uz*bar_y % precision) // T**2
        ratio = num*den.inverse_mod(target) % target
        adjusted = ratio*xi.pow_mod(int(ratio[1]), target) % target
        t = x*(x+1) % p
        predicted = obstruction(t)*pow(3*t**3, -1, p) % p
        assert adjusted == 1+predicted*T**3
    return p-2


def fixed_unit(p):
    ctx = fmpz_mod_poly_ctx(p)
    T = ctx([0, 1])
    modulus = T**(p-1)
    xi = 1-T
    epsilon = ctx(1)
    for j in range(1, p):
        unit = (1-xi**j) // T
        epsilon = epsilon*unit.pow_mod(j*j, modulus) % modulus
    value = epsilon.pow_mod(p-1, modulus) - 1
    n = p-3
    a, b = map(int, bernoulli(n).as_numer_denom())
    expected = a*pow(b*n*factorial(n), -1, p) % p
    assert value % T**(n+1) == expected*T**n
    if p == 37:
        assert value == 26*T**34+35*T**35
        for q, root, symbol in ((6883, 1089, 1089), (5107, 2231, 3307)):
            eps = prod(pow((1-pow(root, j, q))*pow(1-root, -1, q), j*j, q)
                       for j in range(1, p)) % q
            assert pow(eps, (q-1)//p, q) == symbol


if __name__ == "__main__":
    first_case_resultant()
    for p in (7, 11, 13, 37, 59, 67):
        fixed_unit(p)
    print("Fixed weight-three conductor coefficient: six primes and both p=37 branch symbols")
    print("First-case cubic coefficients checked:", sum(first_case_cubic(p)
          for p in (7, 11, 13, 37, 59, 241, 601)))
    for p, q in ((5, 101), (7, 197), (11, 727), (13, 10141)):
        forms = divided_forms(p)
        for h in (2, 3, 4):
            for scale in (1, -2):
                wild_check(p, h, scale, forms)
        for w in (1, 2, 3):
            tame_check(p, q, w, forms)
        print(f"p={p}: two exact polynomial quotients, six wild and three marked tame models")
    for args in ((5, 1, 61, 20, 47, 13), (5, 5, 181, 135, 10, 41),
                 (7, 1, 1009, 935, 906, 460), (7, 7, 379, 125, 30, 245),
                 (11, 1, 1277, 1037, 715, 1047), (11, 11, 67, 62, 37, 36),
                 (37, 1, 6883, 1089, 2934, 2611), (37, 37, 5107, 2231, 4518, 1960)):
        print("Exterior model (p, multiplier, q), derivative and two symbols:",
              args[:3], exterior_model(*args))

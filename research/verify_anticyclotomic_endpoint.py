"""Compare the last odd moment with the elementary Eisenstein ray character."""

from math import isqrt

from flint import fq_default_ctx
from sympy import isprime, n_order, primerange, primitive_root


def multiply(x, y, modulus):
    a, b = x
    c, d = y
    return (a*c-b*d) % modulus, (a*d+b*c-b*d) % modulus


def power(x, n, modulus):
    y = (1, 0)
    while n:
        if n % 2:
            y = multiply(y, x, modulus)
        x = multiply(x, x, modulus)
        n //= 2
    return y


def conjugate(x):
    a, b = x
    return a-b, -b


def norm(x):
    a, b = x
    return a*a-a*b+b*b


def ray_character(x, p):
    # x/bar(x) = x^2 / N(x). In the Eisenstein basis rho-bar(rho)=1+2*rho.
    modulus = p*p
    inverse_norm = pow(norm(x), -1, modulus)
    ratio = multiply(multiply(x, x, modulus), (inverse_norm, 0), modulus)
    exponent = p-1 if p % 3 == 1 else p+1
    a, b = power(ratio, exponent, modulus)
    assert a % p == 1 and b % p == 0
    value = (a-1)//p
    assert b//p == 2*value % p
    return value


def oriented_generator(q, rho):
    # For N(a+b*rho)=q one can take b>0 and (2a-b)^2=4q-3b^2.
    for b in range(1, 2*isqrt(q)+2):
        discriminant = 4*q - 3*b*b
        if discriminant < 0:
            break
        root = isqrt(discriminant)
        if root*root != discriminant:
            continue
        for delta in (root, -root):
            if (b+delta) % 2 == 0:
                a = (b+delta)//2
                if (a+b*rho) % q == 0:
                    assert norm((a, b)) == q
                    return a, b
    raise AssertionError(f"no oriented generator at {q}")


def values(p, q, g, rho):
    e = (q-1)//p
    xi = pow(g, e, q)
    logarithms = {pow(xi, t, q): t for t in range(p)}
    moment = sum(pow(s, -1, p) * logarithms[pow((1+rho*pow(xi, s, q)) % q, e, q)]
                 for s in range(1, p)) % p
    pi = oriented_generator(q, rho)
    return moment, (2*moment+e) % p, ray_character(pi, p), pi


def check_residue_degrees():
    checked = 0
    for p in primerange(5, 20):
        for q in primerange(7, 130):
            if q % 3 != 1 or p == q:
                continue
            f = int(n_order(q, p))
            if not 2 <= f <= 6:
                continue
            field = fq_default_ctx(q, f, "x")
            e = (q**f-1)//p
            # The field generator is algebraic, not necessarily multiplicatively
            # primitive. Try field elements until their p-part has order p.
            xi = None
            for integer in range(1, q**f):
                digits, n = [], integer
                while n:
                    n, digit = divmod(n, q)
                    digits.append(digit)
                candidate = field(digits)**e
                if candidate != field.one():
                    xi = candidate
                    break
            assert xi is not None and xi**p == field.one()
            logs = {xi**j: j for j in range(p)}
            rho0 = pow(int(primitive_root(q)), (q-1)//3, q)
            scalar = (-3 if p % 3 == 1 else 3) % p
            for rho in (rho0, pow(rho0, 2, q)):
                m = sum(pow(s, -1, p) * logs[(1+rho*xi**s)**e]
                        for s in range(1, p)) % p
                ray = ray_character(oriented_generator(q, rho), p)
                assert (2*m+e) % p == scalar*f*ray % p
                checked += 1
    return checked


if __name__ == "__main__":
    # This ordinary Teichmüller triangle fails the two cubic twists.
    assert pow(3, 59, 59**2) == 298 and pow(299, 59, 59**2) == 299
    assert power((1, -298), 59, 59**2) == (3308, 2835)
    checked = 0
    for p in primerange(5, 100):
        scalar = None
        predicted = (-3 if p % 3 == 1 else 3) % p
        for e in range(6, 301, 6):
            q = 1+e*p
            if not isprime(q):
                continue
            g = int(primitive_root(q))
            rho = pow(g, (q-1)//3, q)
            m, u, ray, pi = values(p, q, g, rho)
            m2, u2, ray2, _ = values(p, q, g, pow(rho, 2, q))
            assert (m+m2+e) % p == (u+u2) % p == (ray+ray2) % p == 0
            assert u == predicted*ray % p
            assert ray_character(conjugate(pi), p) == -ray % p
            if ray:
                ratio = u*pow(ray, -1, p) % p
                assert ratio and scalar in (None, ratio)
                scalar = ratio
            else:
                assert u == 0
            if (p, q, rho) == (73, 877, 594):
                print(f"p=73,q=877: pi={pi}, M={m}, 2M+e={u}, ray={ray}, ratio={scalar}")
            checked += 2
        assert scalar == predicted
        print(f"p={p}: c_p={scalar}")
    print(f"oriented prime ideals checked = {checked}")
    print(f"additional residue-degree 2 through 6 ideals checked = {check_residue_degrees()}")

"""Cross-check the composite-modulus phase sum and its prime reciprocity formula."""

from itertools import product
from math import gcd, prod

from sympy import isprime, primitive_root
from sympy.ntheory.modular import crt


def phase(m, r, t, p):
    orbit = {}
    representatives = []
    for s in range(1, m):
        if s in orbit:
            continue
        representatives.append(s)
        position = s
        for j in range(p):
            assert position not in orbit
            orbit[position] = j
            position = position*r % m
        assert position == s
    return sum(orbit[t*s % m] for s in representatives) % p


def check_phase():
    checks = 0
    # The permutation identity only requires q=1 mod p, including at prime powers.
    for p, factors in [(3, [(7, 2), (13, 1)]), (5, [(11, 2), (31, 1)]),
                       (7, [(29, 1), (43, 1)]), (5, [(101, 1), (151, 1)])]:
        moduli = [q**e for q, e in factors]
        m = prod(moduli)
        for choices in product((1, p-1), repeat=len(factors)):
            roots = [pow(int(primitive_root(q**e)), choice*(q-1)*q**(e-1)//p, q**e)
                     for (q, e), choice in zip(factors, choices)]
            r = int(crt(moduli, roots)[0])
            for t in range(1, 19):
                if gcd(t, m) != 1:
                    continue
                local = []
                for (q, e), root in zip(factors, roots):
                    value = pow(t, (q-1)//p, q)
                    j = next(j for j in range(p) if pow(root, j, q) == value)
                    local.append(e*j)
                assert phase(m, r, t, p) == sum(local) % p
                checks += 1
    return checks


def check_prime_formula():
    checks = 0
    rows = []
    for p, generators in ((5, (-7, -24, 43)), (7, (18, -31))):
        for rho in (n*p**3+1 for n in range(2, 46, 2) if isprime(n*p**3+1)):
            g = int(primitive_root(rho))
            xi = pow(g, (rho-1)//p, rho)
            for a in generators:
                q = abs(((-a)**p-1)//(-a-1))
                assert isprime(q) and q % (p*p) == 1
                index = next(j for j in range(p) if pow(-a, j, q) == pow(rho, (q-1)//p, q))
                for e in (1, 2, 3, p):
                    value = 1
                    for d in range(1, p):
                        root = pow(xi, d, rho)
                        a_value = pow(root, e, rho) * pow((a+root) % rho, p*e, rho)
                        value = value * pow(a_value, pow(d, -p, p*p), rho) % rho
                    value = pow(value, (rho-1)//(p*p), rho)
                    assert value == pow(xi, e*index, rho)
                    if (p, rho) == (5, 251) and e == generators.index(a)+1:
                        rows.append((a, e, q, e*index % p, value))
                    checks += 1
    return checks, rows


if __name__ == "__main__":
    print("Composite phase comparisons:", check_phase())
    checks, rows = check_prime_formula()
    print("Independent prime-symbol and reciprocity comparisons:", checks)
    print("Table:", rows)

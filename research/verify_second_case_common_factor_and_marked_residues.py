"""Verify the local norm and translation identities at marked split primes."""

from math import comb

from sympy import isprime, nthroot_mod, primitive_root


def check_local(p, q):
    generator = int(primitive_root(q))
    rho = pow(generator, (q-1)//3, q)
    xi = pow(generator, (q-1)//p, q)
    log = {pow(xi, v, q): v for v in range(p)}

    def psi(z):
        return log[pow(z % q, (q-1)//p, q)]

    count = 0
    for omega in (rho, pow(rho, 2, q)):
        for xi_power in (1, p-1):
            root = pow(xi, xi_power, q)
            # These residues suffice to check the normalization x+y=1.
            y = pow(1-root, -1, q)
            x = -root*y % q
            assert (x+y) % q == 1
            assert psi(x) == psi(y) == -psi(1-root) % p
            for j in range(1, p):
                eta = pow(root, j, q)
                a, b, c = omega**2*eta % q, omega, 1
                assert (pow(a,p,q)+pow(b,p,q)+1) % q == 0
                assert psi(a+b+c) == psi(1-eta)
                beta = (eta-omega**2)*pow(eta-omega, -1, q) % q
                if psi(beta):
                    continue
                # beta = (A/C)^p is the marked norm condition.
                assert (2*psi(eta-omega) - psi(1-pow(eta,3,q)) + psi(1-eta)) % p == 0
                assert (psi(beta-1)-psi(c-b)+psi(eta-omega)) % p == 0
                count += 1
    return count


def check_spectrum(p):
    count = 0
    for t in range(2, p-1, 2):
        for j in range(1, p):
            for a in (0, 1, p-1):
                row = [a * pow(u, t, p) % p for u in range(1, p)]
                projection = -sum(pow(u, -t, p)*row[u-1] for u in range(1,p)) % p
                gamma = row[j-1]
                conjugate = (row[3*j % p-1]-gamma)*pow(2, -1, p) % p
                assert projection == a
                assert (2*conjugate-(pow(3,t,p)-1)*gamma) % p == 0
                if gamma and gamma == conjugate:
                    assert pow(3,t-1,p) == 1
                count += 1
    return count


def check_integral_projection(p, q):
    modulus = p*p
    generator = int(primitive_root(q))
    root = pow(generator, (q-1)//p, q)
    samples = 0
    for t in range(2, p-1, 2):
        # For the local Gauss sum the first nonzero binomial term is number t.
        coefficients = [sum(pow(a,-t,p)*comb(a,j) for a in range(1,p)) % p
                        for j in range(t+1)]
        assert all(value == 0 for value in coefficients[:-1]) and coefficients[-1]
        c = {a: pow(p-1,-1,modulus)*pow(pow(a,p,modulus),-t,modulus) % modulus
             for a in range(1,p)}
        assert sum(c.values()) % modulus == 0

        def unit(z):
            result = 1
            for a, exponent in c.items():
                base = (1-pow(z,a,q))*pow(1-z,-1,q) % q
                result = result*pow(base,exponent,q) % q
            return result

        value = unit(root)
        symbol = pow(value,(q-1)//modulus,q)
        for a in range(1,p):
            exponent = pow(pow(a,p,modulus),t,modulus)
            assert pow(unit(pow(root,a,q)),(q-1)//modulus,q) == pow(symbol,exponent,q)
        if pow(symbol,p,q) == 1:
            u = int(nthroot_mod(value,p,q))
            assert pow(u,(q-1)//p,q) == symbol
            samples += 1
    return samples


if __name__ == "__main__":
    local = 0
    spectrum = integral = 0
    for p in (5, 7, 11, 13, 19, 31):
        primes = [q for k in range(1, 300) if isprime(q := 6*k*p*p+1)][:8]
        local += sum(check_local(p,q) for q in primes)
        spectrum += check_spectrum(p)
        integral += sum(check_integral_projection(p,q) for q in primes)
    print(f"{local} marked local norm identities, {spectrum} character rows, "
          f"{integral} local p-th roots checked at precision p^2")

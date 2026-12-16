"""Verify the central weight-four exclusions and the simple local collision."""

from math import isqrt


def prime(q):
    return q > 1 and all(q % k for k in range(2, isqrt(q) + 1))


def root_of_order_p_squared(p, q):
    seed = next(i for i in range(2, q) if pow(i, (q-1)//p, q) != 1)
    return pow(seed, (q-1)//(p*p), q)


def verify_markers(p, q, expected, readout):
    assert prime(q) and (q-1) % (p*p) == 0
    generator = root_of_order_p_squared(p, q)
    roots = []
    for i in range(1, p*p):
        if i % p == 0:
            continue
        Z = pow(generator, i, q)
        sigma = pow(Z, p, q)
        if (pow(p, p-1, q)*pow(1-Z, p, q) + pow(2, p, q)*(1-sigma)) % q:
            continue
        roots.append(Z)
        z = pow(sigma, -1, q)
        circular = pow(p, -1, q)
        for k in range(2, p):
            circular = circular * pow(1-pow(z, k-1, q), pow(k, 3, p), q) % q
        assert pow(circular, (q-1)//p, q) == readout != 1
    assert set(roots) == {expected, pow(expected, -1, q)}
    print("exponent, prime, full marked set, regular weight-four value:",
          p, q, sorted(roots), readout)


def refine_root(value, power, residue, prime_value, digits):
    root = residue % prime_value
    assert (pow(root, power, prime_value) - value) % prime_value == 0
    inverse = pow(power * pow(root, power-1, prime_value), -1, prime_value)
    modulus = prime_value
    for _ in range(1, digits):
        larger = modulus * prime_value
        defect = (pow(root, power, larger) - value) % larger
        assert defect % modulus == 0
        root -= (defect // modulus * inverse) % prime_value * modulus
        root %= larger
        modulus = larger
    return root


def check_local_precision():
    p, q, digits = 19, 20939, 9
    modulus = q**digits
    Z = refine_root(1, p*p, 1906, q, digits)
    sigma = pow(Z, p, modulus)
    eta = sigma
    n_residue = -p * (1-Z) * pow(2*eta, -1, q) % q
    n_zero = refine_root(p*(1-sigma), p, n_residue, q, digits)
    derivative = -(1+Z*pow(sigma, -1, q))*pow(2*n_zero, -1, q) % q

    def curve_value(t):
        b = -sigma * refine_root(1+pow(t, p, modulus), p, 1, q, digits) % modulus
        m = refine_root(1+t, p, 1, q, digits)
        v = refine_root(b+t, p, -Z, q, digits)
        n = refine_root(p*(1+b), p, n_residue, q, digits)
        assert (1+pow(b, p, modulus)+pow(t, p, modulus)) % modulus == 0
        return -p * (m+v) * pow(2*n, -1, modulus) % modulus

    center = 0
    precision = q
    for _ in range(1, digits):
        defect = (curve_value(center) - eta) % (q * precision)
        assert defect % precision == 0
        center -= (defect // precision * pow(derivative, -1, q)) % q * precision
        center %= q * precision
        precision *= q
    assert center % q == 0 and center % (q*q) != 0
    observed = []
    for depth in range(2, digits-1):
        t = (center + q**depth) % modulus
        x = curve_value(t)
        defect = (pow(x, p, modulus)-1) % modulus
        assert t % q == 0 and t % (q*q) != 0 and x % q != 1
        assert defect % q**depth == 0 and defect % q**(depth+1) != 0
        observed.append(depth)
    print("q-adic center modulo q^2, derivative modulo q, observed full depths:",
          center % (q*q), derivative, observed)


def check_axis_character_values():
    counts = {"central": 0, "side": 0}
    nonzero = {"central": 0, "side": 0}
    for p, q in ((5, 101), (5, 251), (5, 1151), (5, 13451),
                 (7, 197), (7, 30577), (11, 1453)):
        root = {pow(x, p, q): x for x in range(1, q)}
        generator = root_of_order_p_squared(p, q)
        for i in range(1, p*p):
            if i % p == 0:
                continue
            Z = pow(generator, i, q)
            sigma = pow(Z, p, q)
            for axis in counts:
                if axis == "central":
                    radicand = p*(1-sigma) % q
                    if radicand not in root:
                        continue
                    v = -Z
                    n = root[radicand]
                    unit = (1-sigma)*pow(pow(1-Z, p, q), -1, q) % q
                    omega = p**(p-1)*pow(unit, -1, q) + 2**p
                else:
                    if (1-sigma) % q not in root or (-p*sigma) % q not in root:
                        continue
                    v = root[(1-sigma) % q]
                    n = root[(-p*sigma) % q]
                    omega = (p**(p-1)*pow(1+v, p, q)-2**p*sigma)*pow(sigma, -1, q)
                x = -p*(1+v)*pow(2*n, -1, q) % q
                if (pow(x, p, q)-1) % q == 0:
                    continue
                Y, B = 2, 3
                d = Y*(x-1) % q
                W = (pow(Y, p-1, q)*(pow(x, p, q)-1) *
                     pow((x-1)*p*B**2, -1, q)) % q
                observed = pow(W, (q-1)//p, q)
                predicted = pow(omega*pow(p*B**2*d, -1, q), (q-1)//p, q)
                assert observed == predicted
                counts[axis] += 1
                nonzero[axis] += observed != 1
    assert all(nonzero.values())
    print("actual finite-field evaluations for the cofactor characters:", counts, nonzero)


if __name__ == "__main__":
    for inputs in ((19, 20939, 1906, 15133), (37, 5477, 2801, 820),
                   (101, 2142211, 340126, 1039412), (103, 5962259, 4799126, 5135801)):
        verify_markers(*inputs)
    check_local_precision()
    check_axis_character_values()

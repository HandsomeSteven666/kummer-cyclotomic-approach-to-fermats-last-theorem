"""Check the weight -1 relation, its local polynomials, and the auxiliary tests."""

from math import comb

from flint import nmod_poly
from sympy import primerange, primitive_root


def polynomials(p):
    harmonic = 0
    digit = [0]
    log = [0]
    for k in range(1, p):
        inverse = pow(k, -1, p)
        harmonic = (harmonic+inverse) % p
        digit.append(harmonic*inverse % p)
        log.append(inverse)
    return nmod_poly(digit, p), nmod_poly(log, p)


def local_tests(p):
    f, log = polynomials(p)
    values = [int(f(x)) for x in range(p)]
    logs = [int(log(x)) for x in range(p)]
    inverses = [0]+[pow(x, -1, p) for x in range(1, p)]

    def divide(a, b):
        assert b % p
        return a*inverses[b % p] % p

    H_roots = {h for h in range(p)
               if (values[2*h % p]+values[(2*h-1) % p]-values[h]) % p == 0}
    allowed, reordered = [], []
    for r in range(1, p-1):
        z = divide(r, 1+r)
        expected = logs[-r] == values[z] == 0
        all_zero = True
        for s in range(1, p-1):
            if s == r:
                continue
            x, y = divide(1+s, s-r), divide(-(1+s)*r, s-r)
            k, h = divide(s, 1+s), divide(s, s-r)
            difference = values[x]-values[y]+values[k]-values[h]
            factor = logs[x]-logs[y]
            actual = (2*(1+s)*difference+logs[-s]*factor) % p
            predicted = (1+s)*(2*values[z]+divide(logs[-r], 1+r)*factor) % p
            assert actual == predicted
            all_zero &= not actual
            # For the two large examples stop only after a rejecting witness is known.
            if p > 300 and not all_zero:
                break
        assert all_zero == expected
        if all_zero:
            allowed.append(r)
        triple = [1, r, -r-1]
        if all((u-v) % p == 0 or divide(u, u-v) in H_roots
               for u, v in zip(triple, triple[1:]+triple[:1])):
            reordered.append(r)
    if p in (1093, 3511):
        assert allowed == reordered == [1, (p-1)//2, p-2]
        assert not any((r*r+r+1) % p == 0 for r in allowed)
        print("p, all H roots, admissible slopes:", p, sorted(H_roots), allowed)
    if p <= 67:
        X = nmod_poly([0, 1], p)
        derivative = X
        for _ in range(2, p-1):
            derivative = X*(1-X)*derivative.derivative()
        assert derivative == f
        assert X*(1-X)*derivative.derivative() == log


def check_full_residues(p, ell):
    """At a split prime compare the full weighted products with actual symbols."""
    generator = int(primitive_root(ell))
    power = (ell-1)//p
    xi = pow(generator, power, ell)
    roots = [pow(xi, j, ell) for j in range(p)]
    first = next(x for x in range(2, ell) if pow(x, p, ell) == 2)
    beta_values = [first*root % ell for root in roots]
    for beta in beta_values:
        weighted = 1
        for j, root in enumerate(roots):
            weighted = weighted*pow(1-beta*root, j, ell) % ell
        assert pow(weighted, power, ell) == 1
    # Finite-field Fermat points retain the five-term relation with the original
    # coordinate digit D(-r). This digit need not vanish on a local point.
    pth_roots = {}
    for x in range(1, ell):
        pth_roots.setdefault(pow(x, p, ell), x)
    checked = 0
    for v in range(1, min(ell, 800)):
        w = pth_roots.get((-1-pow(v, p, ell)) % ell)
        if w is None or pow(v, p, ell) == 1:
            continue
        def dilog(value):
            result = 1
            for j, root in enumerate(roots):
                result = result*pow(1-value*root, j, ell) % ell
            return result
        beta = beta_values[checked % p]
        B = dilog(-beta*pow(w, -1, ell))*pow(dilog(-beta*v*pow(w, -1, ell)), -1, ell)
        quotient = B*dilog(-1)*pow(dilog(pow(v, -1, ell))*dilog(-v), -1, ell) % ell
        assert pow(quotient, power, ell) == 1
        a = [1]
        for i in range(1, p):
            a.append(-a[-1]*(1+roots[i-1]*v)*pow(w*(1+roots[i]), -1, ell) % ell)
        assert (2*w+2*(1+roots[-1]*v)*a[-1]) % ell == 0
        def z_at(b):
            return sum(c*pow(b, i, ell) for i, c in enumerate(a)) % ell
        assert ((w+beta*v)*z_at(beta*xi)+(w+beta)*z_at(beta)) % ell == 0
        norm_z = 1
        for conjugate in beta_values:
            norm_z = norm_z*z_at(conjugate) % ell
        assert norm_z and (B*norm_z-(-1)**((p-1)//2)*pow(z_at(beta), p, ell)) % ell == 0
        reverse = [1]
        for i in range(1, p):
            reverse.append(-reverse[-1]*(v+roots[i-1])*pow(w*(1+roots[i]), -1, ell) % ell)
        for i in range(1, p):
            pair = roots[i]*(1+v)*pow((1+roots[i])*(v+roots[i]), -1, ell)
            assert (reverse[i]*a[p-i]-pair) % ell == 0
        phi = (1-pow(v, p, ell))*pow(1-v, -1, ell) % ell
        coefficient = 1+2*sum(reverse[i]*a[p-i] for i in range(1, p))
        assert (coefficient*(1+pow(v, p, ell))-p*(1+v)*phi) % ell == 0
        checked += 1
        if checked == 12:
            break
    return checked


def lift_root(value, p, ell, digits, initial):
    root, modulus = initial, ell
    inverse = pow(p*pow(root, p-1, ell), -1, ell)
    for _ in range(1, digits):
        next_modulus = modulus*ell
        error = (pow(root, p, next_modulus)-value) % next_modulus
        root = (root-modulus*(error//modulus)*inverse) % next_modulus
        modulus = next_modulus
    assert (pow(root, p, modulus)-value) % modulus == 0
    return root


def valuation(value, prime):
    assert value
    count = 0
    while value % prime == 0:
        value //= prime
        count += 1
    return count


def check_prime_powers(p, ell):
    generator = int(primitive_root(ell))
    z = pow(generator, (ell-1)//p, ell)
    b = next(x for x in range(1, ell) if pow(x, p, ell) == 2)
    modulus = ell**4
    xi = lift_root(1, p, ell, 4, z)
    beta = lift_root(2, p, ell, 4, b)
    roots = [pow(xi, j, modulus) for j in range(p)]
    count = 0
    for m in (1, 2, 3):
        for d in range(p):
            v = roots[d]*(1+ell**m) % modulus
            w = lift_root(-1-pow(v, p, modulus), p, ell, 4, -b % ell)
            a_val = sum(j*valuation((v-roots[j]) % modulus, ell) for j in range(1, p))
            for h in range(p):
                marked = beta*roots[-h] % modulus
                b_val = sum(j*(valuation((w+marked*roots[j]) % modulus, ell)
                               -valuation((w+marked*v*roots[j]) % modulus, ell))
                            for j in range(1, p))
                assert a_val-b_val == p*m*(h < d)
                count += 1
    for e in (1, 2):
        digits = p*e+1
        modulus = ell**digits
        xi = lift_root(1, p, ell, digits, z)
        for d in range(p):
            w = ell**e
            v = lift_root(-1-w**p, p, ell, digits, -pow(z, d, ell) % ell)
            increments = [0]
            for i in range(1, p):
                num = (v+pow(xi, i-1, modulus)) % modulus
                increments.append(increments[-1]+valuation(num, ell)-e)
            floor = min(increments)
            assert [x-floor for x in increments] == [e*(d-i+p*(i > d)) for i in range(p)]
    return count


if __name__ == "__main__":
    for p in primerange(7, 300):
        local_tests(p)
    for p in (1093, 3511):
        local_tests(p)
    points = 0
    for p, ell in ((5, 151), (5, 185951), (7, 631), (11, 331), (37, 11471)):
        points += check_full_residues(p, ell)
        moments = [sum(j*comb(j, k) for j in range(p)) % p for k in range(p-1)]
        assert moments[:-1] == [0]*(p-2) and moments[-1]
        for d in range(p):
            for h in range(p):
                assert (h-(h-d) % p-d) % p == 0
    assert points > 0
    profiles = sum(check_prime_powers(*pair) for pair in ((5, 151), (7, 631), (11, 331)))
    print("Verified local recurrence points:", points, "prime-power valuation profiles:", profiles)

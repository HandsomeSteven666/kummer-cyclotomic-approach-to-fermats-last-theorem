"""Arithmetic checks for the rotated norm factors and the cusp calculation."""

from fractions import Fraction
from math import comb, gcd

from flint import fmpz_poly
from sympy import Poly, Symbol, n_order, primerange


def forms(p):
    x = fmpz_poly([0, 1])
    t = x**p
    d = fmpz_poly([1]*p)
    linear = d-2-t
    w = linear**p+(1+t)*d**p
    r, remainder = divmod(w, x*(x+1)*(t+2)*(2*t+1))
    assert remainder.is_zero()
    generic = r//(x*x+x+1) if p % 3 == 1 else r
    return d, linear, r, generic


def check_cusp(p, generic):
    # Work modulo h^(p+1), with h^(p-1)=-p and z^(p-1)=2/3.
    # The unramified lift z used here agrees with its Teichmuller lift mod p.
    assert generic[0] == p
    assert all(generic[i] % p == 0 for i in range(p-1))
    assert (2*generic[p-1]-3) % p == 0
    coefficients = [Fraction(0) for _ in range(p-1)]
    for j in range(p+1):
        for k in range(min(j, p-j)+1):
            power, index = divmod(j+k, p-1)
            coefficients[index] += (int(generic[j])*comb(j, k)*(-1)**k
                                    * Fraction(-2*p, 3)**power)
    for index, coefficient in enumerate(coefficients):
        required = (p+1-index+p-2)//(p-1)
        assert coefficient.numerator % p**required == 0
    # Check the first-unit coefficients under both phase changes symbolically.
    z, u, v = map(Symbol, ("z", "u", "v"))
    x_linear, x_quadratic = z, -z*z
    twisted_x = (x_linear, x_quadratic+u*x_linear)
    twisted_y = (2*z-v, -2*z*z+2*v*z-v*v/2)
    r_one_first = 2*twisted_x[0]+twisted_y[0]
    r_two_second = twisted_y[1]-twisted_y[0]*twisted_x[0]
    assert (r_one_first-(4*z-v)).expand() == 0
    assert (r_two_second-(2*z-v)*(v/2-2*z)).expand() == 0
    for delta_a, delta_b, delta_c in ((0, 0, 0), (1, 0, 0), (0, 0, 1)):
        determinant_twice = -delta_a+delta_c-2*(1-delta_b+delta_c)
        assert determinant_twice % p != 0


def phi(a, b, p):
    return sum(a**j * b**(p-1-j) for j in range(p))


def quotient_mod(poly, x, y, modulus):
    return int(poly(x*pow(y, -1, modulus) % modulus)) % modulus


def check_tame(p, d, linear, reduced):
    checks = simultaneous = 0
    for q in primerange(2*p+1, 20000):
        if (q-1) % p:
            continue
        for x in range(2, q-1):
            if reduced(x) % q:
                continue
            derivative = int(reduced.derivative()(x)) % q
            if not derivative or int(d(x)) % q == 0:
                continue
            modulus = q*q
            x = (x - q*((int(reduced(x))//q)*pow(derivative, -1, q) % q)) % modulus
            d_x = int(d(x)) % modulus
            marked_y = int(linear(x))*pow(d_x, -1, modulus) % modulus
            if not marked_y or (1+x**p+marked_y**p) % modulus:
                continue
            root_q = next(z for a in range(2, q)
                          if (z := pow(a, (q-1)//p, q)) != 1)
            zeta = pow(root_q, q, modulus)
            assert pow(zeta, p, modulus) == 1
            for phase in range(1, p):
                y = marked_y*pow(zeta, phase, modulus) % modulus
                assert (1+x**p+y**p) % modulus == 0
                assert phi(int(linear(x)) % modulus, y*d_x % modulus, p) % modulus == 0
                assert quotient_mod(reduced, marked_y, 1, modulus) == 0
                if any(s % q == 0 for s in (1+x, 1+y, x+y)):
                    continue
                denominator = pow(1+x, -1, modulus)
                ratios = [s*denominator % modulus for s in (x+y, 1+y)]
                if all(pow(s, (q-1)//p, q) == 1 for s in ratios):
                    # Unit roots modulo q lift to the full modulus q^2.
                    for value in ratios:
                        root = next(a for a in range(1, q) if pow(a, p, q) == value % q)
                        root -= q*((root**p-value)//q * pow(p*root**(p-1), -1, q) % q)
                        assert pow(root, p, modulus) == value
                    simultaneous += 1
                checks += 1
            if checks >= 60 and simultaneous:
                return checks, simultaneous
    assert checks and simultaneous
    return checks, simultaneous


def check_primitive_gcd(p):
    for a in range(1, 13):
        for b in range(a+1, 18):
            if gcd(a, b) != 1:
                continue
            c_ab = phi(a, b, p)
            linear = a*c_ab-2*a**p-b**p
            # For arbitrary a,b use c^p=-(a^p+b^p) on the norm support.
            norm = a**p+b**p
            assert gcd(linear, c_ab) == 1
            for q in primerange(2, 150):
                if norm % q or q in (2, p):
                    continue
                assert (linear % q == 0) == ((a+b) % q == 0)


def check_difference_identity(p):
    # Verify the exact polynomial identity on the Fermat curve over Q.
    x, y = map(Symbol, ("x", "y"))
    d, linear, r, _ = forms(p)
    d_x = sum(int(c)*x**j for j, c in enumerate(d))
    l_x = sum(int(c)*x**j for j, c in enumerate(linear))
    r_x = sum(int(c)*x**j for j, c in enumerate(r))
    h = sum(x**i*y**j for i in range(p-1) for j in range(p-1-i))
    # Evaluate at more x-values than the maximum coefficient degree after reduction.
    # Reduction replaces y^p by -(1+x^p), preserving total degree.
    bound = p*p+p
    for point in range(1, bound+2):
        context = Poly(y**p+1+point**p, y)
        left = (point*(1+point)*r_x.subs(x, point)
                * Poly(phi(point, y, p), y)*Poly(phi(y, 1, p), y))
        right = Poly(h.subs(x, point), y) * Poly(
            phi(l_x.subs(x, point), y*d_x.subs(x, point), p), y)
        assert (left-right).rem(context).is_zero
        z = fmpz_poly([0, 1])
        m_at_point = fmpz_poly([sum(point**i for i in range(p-1-j))
                                for j in range(p-1)])
        assert (z**p+1+point**p).resultant(m_at_point) == point*(1+point)*r(point)


def check_class_rows(p):
    # Use two boundary rows first; a third independent row is checked
    # directly against their signed minors at each nontrivial weight.
    directions = [(1, t, (-1-t) % p) for t in range(p)] + [(0, 1, p-1)]
    for weight in range(p-1):
        rows = [tuple(pow(s, weight, p) if s else 0 for s in direction)
                for direction in directions]
        a, b, c = rows[0]
        d, e, f = rows[-1]
        normal = (b*f-c*e, c*d-a*f, a*e-b*d)
        values = [sum(u*v for u, v in zip(normal, row)) % p for row in rows]
        assert any(n % p for n in normal)
        assert any(values) == (weight != 1)
        if weight >= 2:
            assert sum(bool(v) for v in values) >= p+1-weight
        if weight >= 3 and weight % 2 == 1:
            assert sum(bool(sum(row) % p) for row in rows) >= p-weight+1


def check_all_phase_lines(p):
    d, linear, _, generic = forms(p)
    for q in primerange(2*p+1, 20000):
        if (q-1) % p:
            continue
        roots = [a for a in range(1, q) if generic(a) % q == 0]
        powers = [pow(a, p, q) for a in roots]
        if len(roots) < 6 or len(set(powers)) != len(roots):
            continue
        if any(int(d(a)) % q == 0 for a in roots):
            continue
        zeta = next(z for a in range(2, q) if (z := pow(a, (q-1)//p, q)) != 1)
        directions = [(1, t) for t in range(p)] + [(0, 1)]
        seen = set()
        lifted = 0
        for u, v in directions:
            marked = set()
            for x in roots:
                y = int(linear(x))*pow(int(d(x)), -1, q) % q
                assert y and (1+x**p+y**p) % q == 0
                for j in range(1, p):
                    b = x*pow(zeta, -u*j, q) % q
                    c = y*pow(zeta, -v*j, q) % q
                    assert (1+b**p+c**p) % q == 0
                    t = pow(b, p, q)
                    # On the generic branch the p-th powers identify the
                    # original marked root, then both unit ratios give the line.
                    recovered = roots[powers.index(t)]
                    other = int(linear(recovered))*pow(int(d(recovered)), -1, q) % q
                    assert recovered*pow(b, -1, q) % q == pow(zeta, u*j, q)
                    assert other*pow(c, -1, q) % q == pow(zeta, v*j, q)
                    assert (b, c) not in marked
                    marked.add((b, c))
                    if (1+b)*(1+c)*(b+c) % q:
                        denominator = pow(1+b, -1, q)
                        if all(pow(s*denominator % q, (q-1)//p, q) == 1
                               for s in (1+c, b+c)):
                            lifted += 1
            assert not seen.intersection(marked)
            seen.update(marked)
        assert len(seen) == len(roots)*(p*p-1)
        if lifted:
            return q, len(roots), len(seen), lifted
    raise AssertionError("no split example with root lifts")


def check_coordinate_marks(p):
    # a=q^k, b=1, c=-zeta^j modulo q^(2k), so c^p+b^p=0 there.
    q = next(q for q in primerange(2*p, 10*p*p) if (q-1) % p == 0)
    z = next(z for s in range(2, q) if (z := pow(s, (q-1)//p, q)) != 1)
    for k in (1, 2):
        modulus = q**(2*k)
        zeta = pow(z, q**(2*k-1), modulus)
        for j in range(p):
            c = -pow(zeta, j, modulus)
            for phase in range(p):
                y = c*pow(zeta, phase, modulus) % modulus
                m = sum((q**k)**r * sum(y**s for s in range(p-1-r))
                        for r in range(p-1))
                assert gcd(m, modulus) == (q**k if (phase+j) % p == 0 else 1)


if __name__ == "__main__":
    for p in (5, 7):
        check_difference_identity(p)
        d, linear, reduced, _ = forms(p)
        print("tame phase checks and simultaneous lifts:", p, *check_tame(p, d, linear, reduced))
        print("pencil example (p,q,roots,points,liftable):", p, *check_all_phase_lines(p))
    for p in primerange(5, 62):
        _, _, _, generic = forms(p)
        check_cusp(p, generic)
        check_primitive_gcd(p)
    for p in (37, 59):
        assert n_order(2*pow(3, -1, p) % p, p) == p-1
    for p in primerange(5, 100):
        check_class_rows(p)
    for p in (5, 7, 11):
        check_coordinate_marks(p)
    print("Exact norm identities at 5,7; cusp expansions and valuations through 61.")

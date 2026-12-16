"""Independent finite checks for the phase separation theorem."""

from math import comb, gcd, prod

from flint import fmpq_mat, fmpq_poly, nmod_poly
from sympy import primerange, primitive_root
from sympy.ntheory.modular import crt

from verify_fermat_rotated_shapes import forms


def check_unit_expansion(p):
    # Compute U_m by recurrence over Z/p^2 and read the coefficients of U_m^p.
    modulus = p*p
    variable = nmod_poly([0, 1], modulus)
    cutoff = variable**(2 if p == 5 else 3)
    previous = nmod_poly([], modulus)
    current = nmod_poly([1], modulus)
    for m in range(1, p):
        normalized = current * pow(m, -1, modulus)
        power = pow(normalized, p, cutoff)
        assert int(power[0]) == 1
        assert (6*int(power[1]) - p*(m*m-1)) % modulus == 0
        if p > 5:
            assert (360*int(power[2]) + p*(m*m-1)*(2*m*m+7)) % modulus == 0
        previous, current = current, ((variable+2)*current-previous) % cutoff


def certificate(p):
    # One rotated polynomial suffices in characteristic zero by Galois conjugacy.
    # Keep the leading coefficients when reducing the two polynomials.
    for q in primerange(p+1, 500*p):
        if (q-1) % p:
            continue
        x = nmod_poly([0, 1], q)
        t = x**p
        d = nmod_poly([1]*p, q)
        w = (d-2-t)**p + (1+t)*d**p
        reduced, remainder = divmod(w, x*(x+1)*(t+2)*(2*t+1))
        assert not remainder and reduced.degree() == p*(p-2)-3
        zeta = pow(int(primitive_root(q)), (q-1)//p, q)
        assert zeta != 1 and pow(zeta, p, q) == 1
        twist = nmod_poly([(int(a)*pow(zeta, i, q)) % q
                           for i, a in enumerate(reduced)], q)
        if reduced.gcd(twist).degree() == 0:
            return q, zeta
    raise AssertionError(f"No certificate for {p} in the search interval")


def local_valuation(coeffs, p, precision):
    """Read the valuation in the integral basis 1, (zeta-1), ... ."""
    values = [precision*(p-1)]
    for k in range(p-1):
        value = sum(comb(n, k)*(coeffs[n]-coeffs[-1]) for n in range(k, p-1))
        if value:
            order = 0
            while value % p == 0:
                value //= p
                order += 1
            values.append(order*(p-1)+k)
    return min(values)


def check_ramified_table(p, x, y, h):
    precision = p*h+3 if h else 3
    modulus = p**precision
    assert (1+pow(x, p, modulus)+pow(y, p, modulus)) % modulus == 0
    exceptional = 0
    for i, j in [(1, j) for j in range(p)] + [(0, 1)]:
        coeffs = [0]*p
        for b in range(p-1):
            for c in range(p-1-b):
                coeffs[(i*b+j*c) % p] += pow(x, b, modulus)*pow(y, c, modulus)
        numerator_v = local_valuation(coeffs, p, precision)
        coords = [(0, 1), (i, x), (j, y)]
        denominator_v = 0
        for k in range(3):
            pair = [0]*p
            for phase, value in (coords[k], coords[(k+1) % 3]):
                pair[phase] += value
            denominator_v += local_valuation(pair, p, precision)
        if h:
            expected = p-1
        else:
            tangent = (i*(x+2)*x+j*(x-1)*y) % p == 0
            exceptional += tangent
            expected = p*(1+int(tangent))
        assert p*numerator_v-denominator_v == expected
    if not h:
        assert exceptional == 1


def check_joint_recovery():
    p = 5
    d, linear, reduced, _ = map(fmpq_poly, forms(p))
    degree = reduced.degree()
    x = fmpq_poly([0, 1])
    powers = [fmpq_poly([1])]
    for _ in range(1, degree):
        powers.append(powers[-1]*x**p % reduced)
    divisor, inverse, _ = d.xgcd(reduced)
    assert divisor == 1
    marked_y = (linear*inverse) % reduced
    matrix = fmpq_mat([[col[k] for col in powers] for k in range(degree)])
    solution = matrix.solve(fmpq_mat([[x[k], marked_y[k]] for k in range(degree)]))
    polys = [fmpq_poly([solution[k, j] for k in range(degree)]) for j in range(2)]

    def evaluate(poly, argument, mod):
        result = 0
        for coefficient in reversed(list(poly)):
            result = (result*argument + int(coefficient.p)
                      * pow(int(coefficient.q), -1, mod)) % mod
        return result

    requested = [(0, 0), (0, 1), (1, 0), (1, 2), (2, 4)]
    models = []
    for q in primerange(11, 3000):
        if (q-1) % p or any(int(c.q) % q == 0 for f in polys for c in f):
            continue
        red = nmod_poly([int(c) % q for c in reduced], q)
        roots = [int(root) for root, multiplicity in red.roots() if multiplicity == 1]
        if red.gcd(red.derivative()).degree() or len({pow(r, p, q) for r in roots}) != len(roots):
            continue
        r = next((r for r in roots if r and evaluate(d, r, q)
                  and evaluate(linear, r, q)), None)
        if r is None:
            continue
        mod = q*q
        r = (r-q*(evaluate(reduced, r, mod)//q)*pow(int(red.derivative()(r)), -1, q)) % mod
        s = evaluate(linear, r, mod)*pow(evaluate(d, r, mod), -1, mod) % mod
        zeta = pow(int(primitive_root(q)), q*((q-1)//p), mod)
        assert zeta % q != 1 and pow(zeta, p, mod) == 1
        i, j = requested[len(models)]
        b, c = r*pow(zeta, -i, mod) % mod, s*pow(zeta, -j, mod) % mod
        assert (1+b**p+c**p) % mod == 0
        models.append((mod, i, j, b, c, zeta))
        if len(models) == len(requested):
            break
    assert len(models) == len(requested)
    moduli = [model[0] for model in models]
    combined = prod(moduli)
    b, c = [int(crt(moduli, [m[k] for m in models])[0]) for k in (3, 4)]
    t = pow(b, p, combined)
    u, v = [evaluate(poly, t, combined)*pow(coord, -1, combined) % combined
            for poly, coord in zip(polys, (b, c))]
    zero = gcd(combined, u-1, v-1)
    assert zero == moduli[0]
    for i, j in [(0, 1)]+[(1, j) for j in range(p)]:
        size = gcd(combined, pow(u, j, combined)-pow(v, i, combined))//zero
        rows = [m for m in models[1:] if (j*m[1]-i*m[2]) % p == 0]
        assert size == prod(m[0] for m in rows)
        if rows:
            oriented = (u if i else v) % size
            assert all(oriented % m[0] == pow(m[5], m[1] if i else m[2], m[0])
                       for m in rows)
    print("Joint gcd and oriented ideal recovery verified modulo", combined)


if __name__ == "__main__":
    primes = list(primerange(5, 102))
    for prime in primes:
        check_unit_expansion(prime)
        q, zeta = certificate(prime)
        print(f"p={prime:3}  q={q:5}  zeta={zeta:5}  gcd degree=0")
    for prime, x, y0 in [(7, 2, 4), (13, 3, 9)]:
        y = next(y0+k*prime for k in range(prime)
                 if (1+x**prime+(y0+k*prime)**prime) % prime**3 == 0)
        check_ramified_table(prime, x, y, 0)
    for prime in (5, 7, 13):
        for h in (1, 2):
            check_ramified_table(prime, -1-prime**(prime*h-1), prime**h, h)
    # A repeated-coordinate residue actually lifts here (2 is Wieferich).
    p = 1093
    assert (2-pow(2, p, p*p)) % (p*p) == 0
    assert sum((p-1-k)*pow(-2, k, p) for k in range(p-1)) % p == pow(-3, -1, p)
    print("Ramified norm table verified on all lines of the selected local samples.")
    check_joint_recovery()

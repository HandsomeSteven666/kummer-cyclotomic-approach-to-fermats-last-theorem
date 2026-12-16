"""Check the local multiplicities and the fixed unit fields of the original-coordinate factors."""

from math import gcd, prod

from sympy import bernoulli, factorint, integer_nthroot, isprime, primerange, primitive_root
from sympy.ntheory.residue_ntheory import nthroot_mod

from verify_fermat_wild_norms import phi_p


def lift_root(target, root, p, q, digits):
    assert (pow(root, p, q) - target) % q == 0 and root % q
    known = 1
    while known < digits:
        known = min(2 * known, digits)
        modulus = q**known
        error = (pow(root, p, modulus) - target) % modulus
        derivative = p * pow(root, p-1, modulus)
        root = (root - error * pow(derivative, -1, modulus)) % modulus
    assert (pow(root, p, q**digits) - target) % q**digits == 0
    return root


def central_multiplicities():
    tests = 0
    for p, q in ((5, 601), (7, 197), (11, 727), (13, 10141)):
        assert isprime(q) and (q-1) % (p*p) == 0
        g = int(primitive_root(q))
        theta = pow(g, (q-1)//(p*p), q)
        z = pow(theta, p, q)
        for w in (1, 2, 3):
            digits = p*w + 2
            modulus = q**digits
            c = q**w
            R = c
            mult = pow(R**p, -1, p-1)
            beta = mult * R**p
            assert beta % (p-1) == 1 and beta % p
            for j in range(p):
                b = lift_root(-1-c**p, -pow(z, j, q), p, q, digits)
                ma = lift_root(1+c, 1, p, q, digits)
                mb = lift_root(b+c, -pow(theta, j, q), p, q, digits)
                x = pow(b, p-2, modulus) * pow(ma * pow(mb, -1, modulus), beta, modulus)
                new_factor = phi_p(pow(x, p, modulus), p, modulus)
                old_x = b * mb * pow(ma, -1, modulus)
                old_factor = phi_p(pow(old_x, p, modulus), p, modulus)
                assert gcd(new_factor, modulus) == (q**(p*w) if j else 1)
                assert gcd(old_factor, modulus) == (q**w if j else 1)
                tests += 1
    return tests


def weight_one(p):
    # The Teichmueller lift of j modulo p^2 is j^p.
    modulus = p*p
    return [pow((p-1)*pow(j, p, modulus), -1, modulus) for j in range(1, p)]


def fixed_units(p, q, xi, alpha, d=2):
    z = pow(xi, p**(d-1), q)
    assert z != 1 and pow(z, p, q) == 1
    assert (pow(alpha, p, q) - pow(xi, p, q) + 1) % q == 0
    powers = weight_one(p)
    units = []
    for v in (1, -xi):
        terms = [(v + pow(z, j, q)*alpha) % q for j in range(p)]
        assert prod(terms) % q == (pow(xi, p, q) if v == 1 else q-1)
        unit = prod(pow(terms[j] * pow(terms[-j], -1, q) % q, powers[j-1], q)
                    for j in range(1, p)) % q
        units.append(unit)
    return z, units


def unit_witnesses(p, d=2):
    records = []
    for e in range(2, 2000, 2):
        q = 1 + e * p**d
        if not isprime(q):
            continue
        root = pow(int(primitive_root(q)), e, q)
        for j in range(1, p):
            xi = pow(root, j, q)
            target = (pow(xi, p, q)-1) % q
            if pow(target, (q-1)//p, q) != 1:
                continue
            alpha = int(nthroot_mod(target, p, q))
            z, units = fixed_units(p, q, xi, alpha, d)
            logs = {pow(z, k, q): k for k in range(p)}
            row = [logs[pow(u, (q-1)//p, q)] for u in units]
            if row == [0, 0]:
                continue
            if records:
                old = records[0][-1]
                if (row[0]*old[1]-row[1]*old[0]) % p == 0:
                    continue
            records.append((q, xi, alpha, units, row))
            if len(records) == 2:
                return records
    raise AssertionError("Two independent residue rows were not found")


def marked_valuations(p, d, record):
    q, xi, alpha, _, _ = record
    for w in (1, 2, 3):
        digits = w+2
        modulus = q**digits
        root = pow(xi, q**(digits-1), modulus)
        assert pow(root, p**d, modulus) == 1
        b = (-root + q**w) % modulus
        c = lift_root(-1-pow(b, p, modulus), alpha, p, q, digits)
        fixed = lift_root(pow(root, p, modulus)-1, alpha, p, q, digits)
        assert gcd(root+b, modulus) == gcd(c-fixed, modulus) == q**w
        assert gcd(phi_p(pow(-b, p**(d-1), modulus), p, modulus), modulus) == q**w


def add_row(basis, row, p):
    for i in range(len(row)):
        value = row[i]
        if not value:
            continue
        if i not in basis:
            scale = pow(value, -1, p)
            basis[i] = [(v*scale) % p for v in row]
            return
        row = [(x-value*y) % p for x, y in zip(row, basis[i], strict=True)]


def weight_system(p):
    irregular = {k for k in range(2, p-1, 2) if int(bernoulli(k).p) % p == 0}
    weights = sorted(set(range(1, p-1)) - irregular - {p-k for k in irregular})
    coefficients = [[pow(i, -k, p) for i in range(1, p)] for k in weights]
    return weights, coefficients


def edge_corrections(p, weights, first_case):
    """Use the actual regular circular-unit coefficients for the indicated slopes."""
    # These triples specify slopes modulo p, not integer Fermat points.
    a, b, c = (1, 2, -3) if first_case else (1, -1, 0)
    result = []
    for left, right in ((a, b), (a, c), (b, c)):
        if (left+right) % p == 0:
            result.append([int(k % 2 == 0) for k in weights])
            continue
        t = right * pow(left+right, -1, p) % p
        polynomial = [0, 1]
        values = {}
        for k in range(1, max(weights)+1):
            if k in weights and k % 2 == 0:
                cumulant = sum(v*pow(t, i, p) for i, v in enumerate(polynomial))
                number = bernoulli(k)
                values[k] = k * cumulant * int(number.q) * pow(int(number.p), -1, p) % p
            derivative = [i*v for i, v in enumerate(polynomial)]
            polynomial = [((u-v) % p) for u, v in zip(
                derivative+[0], [0]+derivative, strict=True)]
        result.append([values.get(k, 0) for k in weights])
    return result


def circular_unit_logs(p, q, z_powers, coefficients, symbol):
    t = [(2-z_powers[i]-z_powers[-i]) % q for i in range(1, (p+1)//2)]
    t_inv = pow(t[0], -1, q)
    logs = [symbol(v*t_inv) for v in t]
    return [sum(c*u for c, u in zip(row[:len(t)], logs, strict=True)) % p
            for row in coefficients]


def shifted_rows(p, coefficients, values, corrections, base_logs):
    return [[(sum(c*values[(s+i) % p] for i, c in enumerate(row, 1)) - corr*base) % p
             for row, corr, base in zip(coefficients, corrections, base_logs, strict=True)]
            for s in range(p)]


def specialization_rank(p, d, first_case):
    """Determine the two-edge rank using degree-one residue signatures."""
    weights, coefficients = weight_system(p)
    twists = edge_corrections(p, weights, first_case)
    goal = 2*len(weights)-1
    basis = {}
    for e in range(2, 2500, 2):
        q = 1 + e*p**d
        if not isprime(q):
            continue
        root = pow(int(primitive_root(q)), e, q)
        for j in range(1, p):
            xi = pow(root, j, q)
            target = (pow(xi, p, q)-1) % q
            if pow(target, (q-1)//p, q) != 1:
                continue
            alpha = int(nthroot_mod(target, p, q))
            z = pow(xi, p**(d-1), q)
            z_powers = [pow(z, i, q) for i in range(p)]
            logs = {t: i for i, t in enumerate(z_powers)}

            def symbol(value):
                return logs[pow(value % q, (q-1)//p, q)]

            base_logs = circular_unit_logs(p, q, z_powers, coefficients, symbol)
            sides = []
            for i, ratio in enumerate((alpha, -alpha*pow(xi, -1, q)), 1):
                values = [symbol(1+ratio*t) for t in z_powers]
                sides.append(shifted_rows(p, coefficients, values, twists[i], base_logs))
            # Varying the two independent Galois shifts realizes both axes.
            for s in range(p):
                for a, b in ((s, 0), (0, s)):
                    row = sides[0][a] + sides[1][b]
                    assert (row[len(weights)-1]+row[-1]) % p == 0
                    add_row(basis, row, p)
            if len(basis) == goal:
                return goal, q
    raise AssertionError(("incomplete residue rank", p, d, len(basis), goal))


def norm_field_ranks(p, d, first_case):
    """For each norm field, detect the additional radical killed upon passing to L_j."""
    weights, coefficients = weight_system(p)
    corrections = edge_corrections(p, weights, first_case)
    goal = len(weights)+1
    witnesses = {}
    for e in range(2, 4000, 2):
        q = 1 + e*p**(d-1)
        if not isprime(q):
            continue
        primitive = pow(int(primitive_root(q)), e, q)
        for j in range(1, p):
            eta = pow(primitive, j, q)
            z = pow(eta, p**(d-2), q)
            z_powers = [pow(z, i, q) for i in range(p)]
            logs = {v: i for i, v in enumerate(z_powers)}

            def symbol(value):
                return logs[pow(value % q, (q-1)//p, q)]

            base_logs = circular_unit_logs(p, q, z_powers, coefficients, symbol)
            lines = ((eta, 1-eta, -1), (eta-1, eta, 1), (1-pow(eta, -1, q), pow(eta, -1, q), -1))
            for side, (target, norm, sign) in enumerate(lines):
                if side in witnesses or not symbol(norm) or symbol(target):
                    continue
                generator = int(nthroot_mod(target % q, p, q))
                values = [symbol(1+sign*generator*t) for t in z_powers]
                assert sum(values) % p == symbol(norm)
                basis = {}
                for row in shifted_rows(p, coefficients, values, corrections[side], base_logs):
                    add_row(basis, row+[symbol(norm)], p)
                assert len(basis) == goal
                witnesses[side] = q
            if len(witnesses) == 3:
                return goal, [witnesses[i] for i in range(3)]
    raise AssertionError(("missing one-edge witnesses", p, d, witnesses))


def central_conductor_norms():
    """Multiply the actual Frobenius conjugates in F_q[X]/(X^f-eta)."""
    tests = 0
    for p, q in ((5, 101), (5, 251), (7, 197), (11, 727)):
        order = p
        while (q-1) % (order*p) == 0:
            order *= p
        assert order >= p*p and isprime(q)
        g = int(primitive_root(q))
        eta = pow(g, (q-1)//order, q)
        z = pow(eta, order//p, q)
        for f in (p, p*p):
            # X has order f*order; in these tests all f-th roots of unity are in F_q.
            ratios = []
            for i in range(f):
                exponent = pow(q, i, order*f) - 1
                assert exponent % f == 0
                ratios.append(pow(eta, exponent//f, q))
            assert len(set(ratios)) == f
            for branch in range(p):
                inverse_phase = pow(z, -branch, q)
                product = [1]
                for ratio in ratios:
                    multiple = ratio*inverse_phase
                    product = [(a-multiple*b) % q for a, b in zip(
                        product+[0], [0]+product, strict=True)]
                assert product[1:-1] == [0]*(f-1)
                assert (product[0] + eta*product[-1]) % q == (1-eta) % q
                tests += 1
    return tests


def opposite_conductor_phases():
    """Test the two necessary phase congruences in the actual residue groups."""
    tests = 0
    for p in (5, 7, 11, 13):
        primes = [e*p*p+1 for e in range(2, 48, 2) if isprime(e*p*p+1)][:2]
        assert len(primes) == 2
        allowed = []
        for side, q in enumerate(primes):
            order = p
            while (q-1) % (order*p) == 0:
                order *= p
            step = pow(int(primitive_root(q)), (q-1)//order, q)
            phases = set(range(p))
            for i in range(1, order):
                if i % p == 0:
                    continue
                z = pow(step, i, q)
                inverse = pow(z, -1, q)
                value = (z if side == 0 else 1) * pow(z-1, -1, q) % q
                paired = (inverse if side == 0 else 1) * pow(inverse-1, -1, q) % q
                ratio = value * pow(paired, -1, q) % q
                assert ratio == -(z if side == 0 else inverse) % q
                surviving = {d for d in range(p)
                             if pow(ratio*pow(z, d, q), (q-1)//p, q) == 1}
                assert surviving == ({p-1} if side == 0 else {1})
                phases &= surviving
                tests += 1
            allowed.append(phases)
        assert not allowed[0] & allowed[1]
    return tests


def prime_depth(q, p):
    depth = 1
    while pow(q, p-1, p**(depth+1)) == 1:
        depth += 1
    return depth


def integer_multiplicity_bound():
    """Test the normalized homogeneous factors themselves, without a Fermat assumption."""
    tests = 0
    for p in (3, 5, 7):
        for a in range(2, 18):
            for b in range(-a+1, a):
                if not b or gcd(a, b) != 1:
                    continue
                tagged = [(q, label) for value, label in
                          ((a, 0), (abs(b), 2), (abs(a+b), 1), (abs(a-b), 1))
                          for q in factorint(value) if q != p]
                bounds = [max(prime_depth(q1, p), prime_depth(q2, p))
                          for q1, s1 in tagged for q2, s2 in tagged if s1 != s2]
                if (a+b) % p or p >= 5:
                    phase = 2*a*pow(a+b, -1, p) % p if (a+b) % p else 1
                    bounds.extend(prime_depth(q, p) for q, label in tagged if label != phase)
                if not bounds:
                    continue
                bound = min(bounds)
                for j in (1, 2, 3):
                    x, y = a**(p**(j-1)), (-b)**(p**(j-1))
                    factor = (x**p-y**p)//(x-y)
                    normalized = factor//(p if (a+b) % p == 0 else 1)
                    assert normalized > 0 and normalized % p
                    exponent = p**(1+max(0, bound-j))
                    assert not integer_nthroot(normalized, exponent)[1]
                    tests += 1
    assert (18**3-1)//(18-1) == 7**3 and prime_depth(17, 3) == 2
    return tests


def residue_order_thresholds():
    tests = 0
    for p in (3, 5, 7, 11):
        for q in primerange(2, 120):
            if q == p:
                continue
            t = prime_depth(q, p)
            for j in (1, 2, 3):
                f = 1
                power = q % (p**j)
                while power != 1:
                    power = (power*q) % (p**j)
                    f += 1
                exponent = q**f-1
                p_part = 1
                while exponent % (p*p_part) == 0:
                    p_part *= p
                assert p_part == p**max(j, t)
                for v in (1, 2, 3, 4):
                    quotient_order = gcd(p_part, p**v)
                    root_order = quotient_order//gcd(quotient_order, p_part//(p**j))
                    assert (root_order > 1) == (v > max(0, t-j))
                    tests += 1
    return tests


def side_depth_comparison():
    tests = 0
    for p in (5, 7, 11, 13):
        for h in (3, 4, 5, 6):
            modulus = p**(h+1)
            for a in (1, p*p-1, p*p+1, 1+p**h, 1-p**h):
                b = -a+p**(p*h-1)
                for leading in (1, 2, p-1):
                    c = leading*p**h
                    sides = []
                    for coordinate in (a, b):
                        numerator = pow(coordinate, p, modulus)+pow(c, p, modulus)
                        sides.append(numerator * pow(coordinate+c, -1, modulus) % modulus)
                    ratio = sides[0]*pow(sides[1], -1, modulus) % modulus
                    assert ratio == (1-2*c*pow(a, -1, modulus)) % modulus
                    assert gcd(ratio-1, modulus) == p**h
                    tests += 1
    return tests


if __name__ == "__main__":
    print("central multiplicity tests:", central_multiplicities())
    print("central conductor Frobenius products:", central_conductor_norms())
    print("opposite conductor primitive-root phases:", opposite_conductor_phases())
    print("integer multiplicity bound:", integer_multiplicity_bound())
    print("residue-order thresholds:", residue_order_thresholds())
    print("second-case side depths:", side_depth_comparison())
    assert [prime_depth(2, p) for p in (5, 7, 11, 37, 1093, 3511)] == [1, 1, 1, 1, 2, 2]
    assert [(pow(3, p-1, p*p)-1)//p for p in (1093, 3511)] == [312, 7]
    for p, d in ((5, 2), (7, 2), (11, 2), (37, 2), (5, 3)):
        witnesses = unit_witnesses(p, d)
        for record in witnesses:
            marked_valuations(p, d, record)
        print("p, d, unit witnesses:", p, d, witnesses)
        for first_case in (False, True):
            print("p, d, case, two-edge rank, norm-field ranks and witness primes:",
                  p, d, "I" if first_case else "II", specialization_rank(p, d, first_case),
                  norm_field_ranks(p, d, first_case))

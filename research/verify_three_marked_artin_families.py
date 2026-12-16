"""Independent tame-symbol, projected-unit, and partial-descent rank computations."""

from itertools import product
from math import prod

from flint import fmpz, fmpz_mod_poly_ctx, fq_default_ctx

from verify_marked_layer_reciprocity import primitive_root_of_order, weights
from verify_three_descended_classes import rank_mod_p
from verify_first_case_weight_one_zeros import order_p


def tame_index(value, xi, q, modulus):
    target = pow(value % q, (q-1)//modulus, q)
    return next(k for k in range(modulus) if pow(xi, k, q) == target)


def eisenstein_unit(q):
    m, n = next((m, n) for m in range(1, q) for n in range(-m, m+1)
                if m*m-m*n+n*n == q)
    phase = -2*n*pow(m+n, -1, 3) % 3
    return m, n, phase


def marked_sum(a, b, j, t, conductor, triple):
    top, modulus = 3**j, 3**t
    m, n, phase = triple
    norm = a**(2*top//3) - (a*b)**(top//3) + b**(2*top//3)
    if norm % conductor == 0:
        return None
    result = 0
    factors = [(int(l), int(w)) for l, w in fmpz(norm).factor()]
    assert prod(l**w for l, w in factors) == norm
    for l, w in factors:
        if l == 3:
            continue
        assert fmpz(l).is_prime() and (l-1) % top == 0
        xi = pow(-b*pow(a, -1, l) % l, top//modulus, l)
        zeta = pow(xi, modulus//3, l)
        assert pow(zeta, 3, l) == 1 and zeta != 1
        h = pow(zeta, phase, l)*(m+n*zeta)*pow(m+n*zeta*zeta, -1, l) % l
        result += w*tame_index(h, xi, l, modulus)
    return result % modulus


def local_symbol_from_other_primes(a, b, t, q, triple):
    """Recover L_p(a*xi_t+b,h) by actual finite-field tame symbols over Q(zeta_(3^t))."""
    marked = marked_sum(a, b, t, t, q, triple)
    if marked is None:
        return None
    modulus = 3**t
    m, n, _ = triple
    xi_q = primitive_root_of_order(q, modulus, 3)
    result = -marked
    for k in range(1, modulus):
        if k % 3 == 0:
            continue
        xi = pow(xi_q, k, q)
        zeta = pow(xi, modulus//3, q)
        valuation = int((m+n*zeta) % q == 0) - int((m+n*zeta*zeta) % q == 0)
        if valuation:
            result += valuation*tame_index(a*xi+b, xi, q, modulus)
    return result % modulus


def central_test_ideals():
    rows = []
    for a, q in ((27, 757), (45, 109), (63, 109)):
        triple = eisenstein_unit(q)
        assert a % 9 == 0 and (a*a+a+1) % q == 0
        # The paired input agrees at the conductor and approximates +1 at 3.
        old = a + q*((1-a)*pow(q, -1, 27) % 27)
        for j in (2, 3):
            for t in range(1, j+1):
                value = marked_sum(a, -1, j, t, q, triple)
                assert value == local_symbol_from_other_primes(-1, 1, t, q, triple)
                if j == 2:
                    assert marked_sum(old, -1, j, t, q, triple) == 0
                rows.append((a, q, j, t, value))
    return rows


def number_field_checks():
    conductors = (109, 163, 271, 379, 487)
    rows = {}
    unit_values = {}
    probes = ((1, 1), (10, 1), (1, 10), (1, 4), (4, 1), (2, 1),
              (9, 1), (18, 1), (3, 1), (-1, 28), (-1, 55), (-1, 10))
    for q in conductors:
        triple = eisenstein_unit(q)
        for t in (1, 2, 3):
            modulus = 3**t
            uniformizer = local_symbol_from_other_primes(-1, 1, t, q, triple)
            if t > 1:
                assert uniformizer % (modulus//3) == unit_values[q, t-1]
            unit_values[q, t] = uniformizer
            for a, b in probes:
                local = local_symbol_from_other_primes(a, b, t, q, triple)
                if local is None:
                    continue
                rows[q, t, a, b] = local
                if (a, b) in ((1, 1), (10, 1), (1, 10)):
                    # U(-1) = 2/omega(2)-1 = -3 for p=3.
                    assert local == -3*uniformizer % modulus
                elif (a, b) in ((9, 1), (18, 1)):
                    assert local == 0
                elif (a, b) in ((-1, 28), (-1, 55)):
                    assert local == uniformizer
                elif (a, b) == (3, 1):
                    assert 3*local % modulus == 0
    determinants = 0
    for (q, t, a, b), x in rows.items():
        for s in conductors:
            if s <= q or (s, t, a, b) not in rows:
                continue
            y = rows[s, t, a, b]
            assert (x*unit_values[s, t]-y*unit_values[q, t]) % 3**t == 0
            determinants += 1
    assert any(v % 3 for (q, t), v in unit_values.items() if t == 3)
    return len(rows), determinants, {q: (unit_values[q, 3], rows[q, 3, 1, 1])
                                     for q in conductors}


def central_projected_unit(p, h, tangent):
    """Evaluate the actual central conjugate product around a local Fermat point."""
    d = p*h-1
    modulus = p**(d+2)
    a, c = 1, tangent*p**h
    b = -1-c**p//p
    assert (a**p+b**p+c**p) % (modulus*p) == 0
    x = (-a*pow(b, -1, modulus)-1) % modulus
    assert x % p**d == 0 and x//p**d % p == -tangent % p
    ring = fmpz_mod_poly_ctx(modulus)
    z = ring.gen()
    phi = ring([1]*p)
    result = ring.one()
    for u, weight in weights(p, 2, antisymmetric=True).items():
        coefficients = [0]*p
        for k in range(1, p):
            coefficients[k*u % p] = k
        s = ring(coefficients) % phi
        numerator = 1 + (x//p)*(p+s)
        denominator = 1 - (x//p)*s
        # Both perturbations square to zero at this precision.
        assert ((denominator-1)**2) % phi == 0
        normalized = numerator*(2-denominator) % phi
        if weight < 0:
            normalized = 2-normalized
        result = result*normalized.pow_mod(abs(weight), phi) % phi
    moment = sum(int(k)*pow(i, p, p*p) for i, k in enumerate((result-1).coeffs()))
    assert (6*moment-x) % p**(d+1) == 0
    return (-(moment//p**d)) % p


def class_rank_checks():
    checks = set()
    for p in (5, 7, 11, 13):
        for b in range(1, p-1):
            coordinates = (1, b, -1-b)
            phase = [2*x*pow(x+coordinates[(i+1) % 3], -1, p) % p
                     for i, x in enumerate(coordinates)]
            assert (prod(phase) + prod(2-x for x in phase)) % p == -16 % p
            for active in product((0, 1, 2), repeat=3):
                # 1 = single effective prime; 2 = two effective primes.
                for pattern in product(*[range(2) if n == 2 else range(1) for n in active]):
                    slots = [(d, s) for d in range(3) for s in range(active[d])]
                    width = 2*len(slots)+1
                    coord = [[0]*width for _ in range(3)]
                    edges = [[0]*width for _ in range(3)]
                    # Evaluate the two adjacent valuations on two gamma translates.
                    for k, (d, s) in enumerate(slots):
                        previous = (d-1) % 3
                        w = s+1
                        incoming_digit = s+2*d
                        target = d+s*pattern[d]
                        outgoing_digit = ((target-phase[d]*incoming_digit)*
                                          pow(2-phase[previous], -1, p)) % p
                        for t in (0, 1):
                            col = 2*k+t
                            coord[d][col] = w
                            edges[d][col] = -w*(outgoing_digit+t*phase[d])
                            edges[previous][col] = w*(incoming_digit+t*(phase[previous]-2))
                    kernel = [[x-y for x, y in zip(coord[i], coord[(i+1) % 3])]
                              for i in range(2)]
                    degree = rank_mod_p(kernel+edges+[coord[0]], p)-rank_mod_p(kernel, p)
                    u = sum(n > 0 for n in active)
                    expected = 4 if u == 3 else u + int(any(pattern))
                    assert degree == expected
                    checks.add((p, b, active, pattern, degree))
    return len(checks)


def coordinate_residues():
    checked = 0
    nonsplit = 0
    for p, q, f in ((5, 7, 4), (5, 101, 1), (5, 149, 2), (7, 67, 3),
                    (7, 197, 1), (11, 241, 2), (13, 239, 4), (13, 677, 1)):
        t = order_p(q**f-1, p)
        assert t >= 2 and all(pow(q, k, p) != 1 for k in range(1, f))
        field = fq_default_ctx(q, f, "u")
        one = field.one()
        frobenius_power = (q**f-1)//p**t
        xi = next(root for a in range(q) if field.gen()+a != field.zero()
                  and (root := (field.gen()+a)**((q**f-1)//(p*p)))**p != one)
        zeta = xi**p
        for b in range(1, p-1):
            c = -1-b
            outgoing = 2*pow(1+b, -1, p) % p
            incoming = 2*c*pow(c+1, -1, p) % p
            for v, w in product(range(p), repeat=2):
                y_out = xi**(-outgoing) * zeta**v
                y_in = xi**(2-incoming) * zeta**w
                for h in (y_out, y_in):
                    multiplier = h**frobenius_power
                    assert multiplier**(p*p) == one and multiplier**p != one
                combined = y_out**(2-incoming) * y_in**outgoing
                index = ((2-incoming)*v+outgoing*w) % p
                assert combined == zeta**index
                assert combined**frobenius_power == zeta**(index*frobenius_power)
                checked += 1
                nonsplit += int(f > 1)
    return checked, nonsplit


def steinberg_transfers():
    # For z^p=T over F_q(T), multiply the actual tame residues in the split
    # fibres at T=R^p,-1 and the totally ramified fibre at infinity.
    checked = 0
    for p, q in ((3, 109), (5, 101), (7, 197), (11, 727)):
        zeta = primitive_root_of_order(q, p, p)
        mult = [0]*p
        for u, a in weights(p, 2, antisymmetric=True).items():
            for v, b in weights(p, 2, antisymmetric=True).items():
                mult[u*v % p] += a*b
                mult[-u*v % p] -= a*b
        beta = [pow(zeta, u, q) for u in range(p)]
        leading = prod(pow(s, w, q) for s, w in zip(beta, mult)) % q
        assert sum(mult) == 0 and leading == zeta*zeta % q
        for r in range(1, min(40, q)):
            if pow(r, p, q) == q-1:
                continue
            value = prod(pow(1+s*r, w, q) for s, w in zip(beta, mult)) % q
            root_fibre = [r*s % q for s in beta]
            minus_one_fibre = [-pow(s, -1, q) % q for s in beta]
            at_root = prod(prod(pow(1+s*z, w, q) for s, w in zip(beta, mult))
                           for z in root_fibre if z == r) % q
            at_minus_one = prod(pow(z-r, -w, q) for z, w in zip(minus_one_fibre, mult)) % q
            at_infinity = pow(leading, -1, q)
            assert (at_root, at_minus_one) == (value, leading*pow(value, -1, q) % q)
            assert at_root*at_minus_one*at_infinity % q == 1
            checked += 1
    return checked


if __name__ == "__main__":
    rows, minors, examples = number_field_checks()
    print("Global tame-symbol evaluations:", rows, "| two-input minors:", minors,
          "| (pi_3, 1+xi_3) mod 27:", examples)
    central = [(p, h, t, central_projected_unit(p, h, t))
               for p in (5, 7, 11, 13, 19, 37) for h in (3, 4) for t in (1, 2, -1)]
    assert all((6*v-t) % p == 0 for p, h, t, v in central)
    print("Central local Fermat points and projected units:", len(central))
    print("Partial-descent rank configurations:", class_rank_checks())
    print("Coordinate residue-field pairs (total, f>1):", coordinate_residues())
    print("Split-fibre tame transfers:", steinberg_transfers())
    print("Central test ideals (A, conductor, j, t, marked sum):", central_test_ideals())

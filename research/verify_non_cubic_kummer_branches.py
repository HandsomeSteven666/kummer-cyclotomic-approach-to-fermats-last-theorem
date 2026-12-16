"""Exact checks for the noncubic coordinate-sum divisor and its local moments."""
from math import factorial
from math import gcd

from flint import fmpz_poly, nmod_poly
from sympy import isprime, primerange, primitive_root


X = fmpz_poly([0, 1])
Q = X * X + X + 1
D = X * (X + 1)


def invariant(p):
    nu = 1 if p % 6 == 5 else 2
    k = (p - 3 - 2 * nu) // 6
    coeffs = []
    for t in range(k + 1):
        i, j = nu + 3 * t, 1 + 2 * (k - t)
        value, rem = divmod(factorial(i + j - 1), factorial(i) * factorial(j))
        assert rem == 0
        coeffs.append(value)
    return nu, fmpz_poly(coeffs)


def homogeneous_pullback(h):
    d = h.degree()
    return sum(int(h[t]) * Q ** (3 * t) * D ** (2 * (d - t))
               for t in range(d + 1))


def residue_test(q, p, w):
    def is_power(z):
        return bool(z % q) and pow(z % q, (q - 1) // p, q) == 1

    roots = {pow(i, (q - 1) // p, q) for i in range(1, q)}
    count = 0
    for eta in roots:
        c = -eta * (1 + w) % q
        assert (pow(w, p, q) + 1 + pow(c, p, q)) % q == 0
        a_side, b_side = (w + c) % q, (1 + c) % q
        assert a_side and b_side
        for gamma in [1, p]:
            r = a_side * pow(b_side, -1, q) % q
            s = gamma * (1 + w) * pow(b_side, -1, q) % q
            actual = is_power(r) and is_power(s)
            swapped = is_power(pow(r, -1, q)) and is_power(s * pow(r, -1, q))
            assert actual == swapped
            if actual:
                count += 1
    return count


def irregular_unit_examples():
    p = 37
    _, h = invariant(p)
    f = homogeneous_pullback(h)
    examples = {}
    # Unit represented by product of ((1-zeta^j)/(1-zeta))^(j^(-32) mod 37).
    weights = [pow(j, -32, p) for j in range(1, p)]
    for e in range(2, 100000, 2):
        q = p * e + 1
        if not isprime(q):
            continue
        zeta = pow(int(primitive_root(q)), e, q)
        roots = nmod_poly([int(t) for t in f], q).roots()
        if not roots:
            continue
        powers = [pow(zeta, j, q) for j in range(p)]
        den = pow(1 - zeta, -1, q)
        unit = 1
        for j, weight in enumerate(weights, 1):
            unit = unit * pow((1 - powers[j]) * den % q, weight, q) % q
        symbol = powers.index(pow(unit, e, q))
        for w in sorted(int(root) for root, _ in roots):
            for t in range(1, p):
                c = -powers[t] * (1 + w)
                inverse = pow(1 + c, -1, q)
                if pow((w + c) * inverse, e, q) != 1:
                    continue
                if pow(p * (1 + w) * inverse, e, q) != 1:
                    continue
                examples.setdefault(bool(symbol), (q, zeta, w, t, symbol))
                break
        if len(examples) == 2:
            return examples
    raise AssertionError('missing local symbol witness')


def lift_simple(root, q, depth, value, derivative):
    modulus = q
    inverse = pow(int(derivative(root)), -1, q)
    for _ in range(1, depth):
        defect = int(value(root))
        assert defect % modulus == 0
        root += (-defect // modulus * inverse % q) * modulus
        modulus *= q
    return root


def check_ideal_multiplicities(examples):
    p = 37
    f = homogeneous_pullback(invariant(p)[1])
    for q, zeta, w, t, _ in examples.values():
        for depth in [1, 2, 5]:
            full = q ** (depth + 1)
            local_w = lift_simple(w, q, depth + 1, f, f.derivative())
            root = lift_simple(zeta, q, depth + 1, lambda z: z ** p - 1,
                               lambda z: p * z ** (p - 1))
            a = local_w + q ** depth
            c = lift_simple((-pow(zeta, t, q) * (1 + w)) % q, q, depth + 1,
                            lambda z: z ** p + 1 + a ** p, lambda z: p * z ** (p - 1))
            for j in range(p):
                ideal = gcd(q ** depth, c + pow(root, j, full) * (1 + a))
                assert ideal == (q ** depth if j == t else 1)
            power = pow(root, t, full)
            num = local_w - power * (1 + local_w)
            den = 1 - power * (1 + local_w)
            assert ((a + c) * den - (1 + c) * num) % q ** depth == 0
            assert (p * (1 + a) * den - (1 + c) * p * (1 + local_w)) % q ** depth == 0


def main():
    packets = []
    for p in primerange(11, 258):
        nu, h = invariant(p)
        b = ((X + 1) ** p - X ** p - 1) // (p * D)
        v = homogeneous_pullback(h)
        assert b == Q ** nu * v
        d = h.degree()
        assert sum(int(h[t]) * 27 ** t * 4 ** (d - t) for t in range(d + 1)) == (
            (2 ** (p - 1) - 1) // (p * 3 ** nu))
        sizes = []
        for factor, exp in h.factor()[1]:
            assert exp == 1
            f = homogeneous_pullback(factor)
            assert f.factor()[1] == [(f, 1)]
            reduced = nmod_poly([int(x) for x in f], p)
            radical = reduced // reduced.gcd(reduced.derivative())
            assert not (radical ** 2 % reduced)
            linear = nmod_poly([0, 1], p)
            inv = linear.xgcd(radical)[1] % radical
            lhs, rhs = 1 + linear, 1 + inv
            moment_count = max(2, (radical.degree() - 1) // 2)
            # L_1(z)=z, L_(s+1)=z(1-z)L'_s.
            polynomial = linear
            for s in range(1, moment_count + 1):
                first = polynomial.compose_mod(lhs, radical)
                second = polynomial.compose_mod(rhs, radical)
                # Removing the constant coefficients tests independence modulo constants.
                first, second = first - first[0], second - second[0]
                pivot = next(i for i in range(1, radical.degree()) if second[i])
                assert first != second * (first[pivot] / second[pivot])
                polynomial = linear * (1 - linear) * polynomial.derivative()
            sizes.append((factor.degree(), radical.degree(), moment_count))
        packets.append((p, sizes))
    interesting = {11, 37, 59, 67, 101, 157, 233, 257}
    print('packets checked:', len(packets), 'sample (invariant degree, residue roots, phases):')
    for p, sizes in packets:
        if p in interesting:
            print(p, sizes)
    tested = accepted = 0
    for p in [11, 13, 17]:
        _, h = invariant(p)
        for q in primerange(p + 1, 12000):
            if (q - 1) % p:
                continue
            poly = nmod_poly([int(t) for t in homogeneous_pullback(h)], q)
            for root, _ in poly.roots():
                tested += 1
                accepted += residue_test(q, p, int(root))
    assert tested and accepted
    print('marked local inputs:', tested, 'accepted (phase, weight) tuples:', accepted)
    examples = irregular_unit_examples()
    check_ideal_multiplicities(examples)
    print('weight 32, second case:', examples, 'ideal depths 1, 2, 5 verified')


if __name__ == '__main__':
    main()

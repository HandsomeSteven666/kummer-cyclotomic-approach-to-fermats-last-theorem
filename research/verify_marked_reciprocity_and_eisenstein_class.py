"""Finite checks for the marked ideals, the third-interval character, and the cubic unit."""

from fractions import Fraction
from math import comb

from sympy import isprime, primerange, primitive_root


def check_marked_multiplicities():
    affine = six_forms = 0
    for p in (7, 11, 13, 37, 59):
        for step in (6 * p, 6 * p**2):
            ell = next(k * step + 1 for k in range(1, 100) if isprime(k * step + 1))
            generator = int(primitive_root(ell))
            for h in (1, 2, 3):
                modulus = ell ** (h + 1)
                lift = pow(generator, ell**h, modulus)
                xi = pow(lift, (ell - 1) // p, modulus)
                rho = pow(lift, (ell - 1) // 3, modulus)
                for u, v in [(1, r) for r in range(p)] + [(0, 1)]:
                    third = pow(3, -1, p)
                    x = -(u + v) * third % p
                    y = (x + u) % p
                    a = pow(rho, -1, modulus) * pow(xi, y, modulus) % modulus
                    b = rho * pow(xi, -x, modulus) % modulus
                    # Perturb a point with c=1 along the Fermat tangent.
                    derivative = -pow(b, p - 1, ell) * pow(a, 1 - p, ell) % ell
                    a = (a + derivative * ell**h) % modulus
                    b = (b + ell**h) % modulus
                    assert (pow(a, p, modulus) + pow(b, p, modulus) + 1) % modulus == 0
                    V = (1 - pow(a * b, p, modulus)) % modulus
                    assert V and V % ell**h == 0
                    expected = (u, v, v-u, (v+u)*third, (v-2*u)*third, (u-2*v)*third)
                    marks = [[] for _ in expected]
                    for t in range(p):
                        z = pow(xi, t, modulus)
                        forms = (a*b-z, b*b-a*z, b-a*a*z,
                                 b*b+b*z+z*z, 1+a*z+a*a*z*z, a*a+a*b*z+b*b*z*z)
                        for index, value in enumerate(forms):
                            if value % ell == 0:
                                assert value % ell**h == 0 and value % modulus
                                marks[index].append(t)
                    assert marks == [[e % p] for e in expected]
                    affine += u == 1
                    six_forms += len(forms)
    return affine, six_forms


def bernoulli(p):
    values = [Fraction(1)]
    for n in range(1, p - 1):
        values.append(-sum(comb(n + 1, i) * b for i, b in enumerate(values)) / (n + 1))
    return [int(b.numerator) * pow(int(b.denominator), -1, p) % p for b in values]


def check_two_side_reconstruction():
    checks = 0
    for p in (7, 13, 37, 59, 67, 157):
        B = bernoulli(p)
        for j in range(2, p - 2, 2):
            for right in (False, True):
                # Reconstruct from the two even parts by triangular elimination.
                ordinary = [0] * (p - 1)
                ordinary[j] = int(not right)
                for k in range(p - 3, 1, -2):
                    known = ordinary[k] + sum(comb(i, k) * ordinary[i]
                                               for i in range(k + 2, p - 1))
                    ordinary[k + 1] = (int(right and k == j) - known) * pow(k + 1, -1, p) % p
                ordinary[1] = -sum(ordinary[2:]) % p
                # Independent computation of (2), B_d((T+e)/2) in the T basis.
                d = j + 1
                scale = (1 if right else -1) * pow(2, d, p) * pow(d, -1, p)
                explicit = [0] * (p - 1)
                for k in range(d + 1):
                    terms = range(k, d + 1) if right else (k,)
                    explicit[k] = scale * sum(comb(d, i) * B[d - i] * pow(2, -i, p)
                                              * comb(i, k) for i in terms) % p
                assert ordinary == explicit
                if B[j] == 0:
                    assert ordinary[1] == 0
                    assert sum(i * coeff for i, coeff in enumerate(ordinary)) % p == 0
                checks += 1
    return checks


def epsilon(a):
    return (0, 1, -1)[a % 3]


def check_bernoulli_characters():
    checks = 0
    for p in primerange(5, 300):
        modulus = p**4
        # Form the unshortened conductor-3p sum, retaining a digit for division.
        lift = [pow(a, p**4, p**5) for a in range(p)]
        for n in range(2, p - 2, 2):
            weights = [0] + [pow(w, p - 1 - n, p**5) for w in lift[1:]]
            numerator = sum(a * epsilon(a) * weights[a % p] for a in range(1, 3 * p + 1))
            assert numerator % p == 0
            exact = numerator // p * pow(3, -1, modulus) % modulus
            short_sum = sum(weights[1:p // 3 + 1])
            assert exact == -2 * epsilon(p) * weights[3] * short_sum % modulus
            checks += 1
    p = 205129
    T2 = sum(pow(j, p * (p - 3), p*p) for j in range(1, p // 3 + 1)) % (p*p)
    S4 = sum(pow(j, -4, p) for j in range(1, p // 3 + 1)) % p
    assert T2 == 364 * p and S4 == 111177
    return checks, T2 // p, S4


def check_local_higher_weights():
    """Compare local logarithmic derivatives with the two factors in (8)."""
    checks = 0
    for p in primerange(5, 200):
        # Use the same algebra F_p[s]/(s^2-s+1) in both splitting types.
        def multiply(x, y):
            a, b = x
            c, d = y
            return ((a*c - b*d) % p, (a*d + b*c + b*d) % p)

        def scale(a, x):
            return (a*x[0] % p, a*x[1] % p)

        s = (0, 1)
        q = (0, p - 1)
        # 1-s=s^(-1), so -s/(1-s)=-s^2=1-s.
        local_parameter = (1, p - 1)
        coeffs = [0, 1]
        local = {}
        for k in range(1, p - 1):
            value = (0, 0)
            for coefficient in reversed(coeffs):
                z = multiply(value, local_parameter)
                value = ((z[0] + coefficient) % p, z[1])
            local[k] = value
            nxt = [0] * (len(coeffs) + 1)
            for i, a in enumerate(coeffs[1:], 1):
                nxt[i] = (nxt[i] + i*a) % p
                nxt[i+1] = (nxt[i+1] - i*a) % p
            coeffs = nxt
        q_powers = [(1, 0), q, multiply(q, q)]
        assert multiply(s, s) == (p - 1, 1)
        for n in range(2, p - 2, 2):
            k = p - n
            total = (0, 0)
            for u in range(1, p):
                a, b = scale(pow(u, -n, p), q_powers[u % 3])
                total = ((total[0] + a) % p, (total[1] + b) % p)
            a, b = q_powers[p % 3]
            denominator = ((1-a) % p, -b % p)
            assert multiply(local[k], denominator) == scale(pow(2, k, p) + 1, total)
            S_n = sum(pow(v, -n, p) for v in range(1, p // 3 + 1)) % p
            assert (local[k] == (0, 0)) == ((pow(2, n-1, p) + 1) * S_n % p == 0)
            checks += 1
    return checks


def cyclic_product(xi, s, p, ell):
    # Each (1-s*xi^i) enters i prefix products in reverse order.
    inv_xi = pow(xi, -1, ell)
    term = inv_xi
    acc = value = 1
    for _ in range(p - 1, 0, -1):
        acc = acc * (1 - s * term) % ell
        value = value * acc % ell
        term = term * inv_xi % ell
    return value


def check_six_root_primes():
    pairs = possible = 0
    split = []
    both = []
    for p in primerange(7, 20001):
        ell = 6 * p + 1
        if not isprime(ell):
            continue
        pairs += 1
        g = int(primitive_root(ell))
        xi, s = pow(g, 6, ell), pow(g, p, ell)
        residue = pow(cyclic_product(xi, s, p, ell), 6, ell)
        if p <= 300:
            direct = 1
            for i in range(1, p):
                direct = direct * pow(1 - s * pow(xi, i, ell), i, ell) % ell
            assert pow(direct, 6, ell) == residue
            assert pow(cyclic_product(xi, pow(s, -1, ell), p, ell), 6, ell) == pow(residue, -1, ell)
            assert pow(cyclic_product(xi*xi % ell, s, p, ell), 12, ell) == residue
        if residue == 1:
            split.append((p, ell))
        feasible = False
        for rho in (s*s % ell, pow(s, 4, ell)):
            t = (1 + 2*rho) % ell
            u = pow(t, p, ell)
            feasible |= (u*u-u+1) % ell == 0 and (u + pow(2-t, p, ell) - 1) % ell == 0
        if feasible:
            possible += 1
            if residue == 1:
                both.append((p, ell))
    assert (pairs, possible, split, both) == (559, 61, [], [])
    return pairs, possible, split, both


def check_class_generator():
    p, ell = 205129, 3692323
    assert isprime(p) and isprime(ell) and ell == 18*p + 1
    assert primitive_root(ell) == 2
    xi, s = pow(2, 18, ell), pow(2, 3*p, ell)
    assert (xi, s) == (262144, 2120130)
    roots = {pow(2, p*j, ell) for j in range(18)}
    solutions = sorted(x for x in roots if (-1-x) % ell in roots)
    assert solutions == [1572193, 2120129]
    assert all(x != 1 and pow(x, 3, ell) == 1 for x in solutions)
    residue = pow(cyclic_product(xi, s, p, ell), 18, ell)
    # Independently project each linear factor to the order-p subgroup
    # and perform the weighted product additively in that subgroup.
    logs = {}
    x = 1
    for i in range(p):
        logs[x] = i
        x = x * xi % ell
    assert len(logs) == p
    exponent = 0
    x = 1
    for i in range(1, p):
        x = x * xi % ell
        exponent += i * logs[pow(1 - s*x, 18, ell)]
    assert residue == pow(xi, exponent % p, ell) == 284025
    return residue, exponent % p


if __name__ == "__main__":
    print("affine points and six principal-ideal multiplicity checks:", check_marked_multiplicities())
    print("independent two-side reconstructions:", check_two_side_reconstruction())
    print("character sums to four digits, T2/p and S4 at 205129:", check_bernoulli_characters())
    print("local logarithmic derivative and finite-sum comparisons:", check_local_higher_weights())
    print("prime pairs, feasible coordinates, split pairs, simultaneous survivors:",
          check_six_root_primes())
    print("class generator at 3692323, residue and exponent:", check_class_generator())

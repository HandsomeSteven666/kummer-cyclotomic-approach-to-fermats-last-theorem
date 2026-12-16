"""Compare auxiliary Frobenius, the tame conductor product and original local roots."""

from collections import Counter
from math import gcd, prod

from sympy import factorint, isprime, n_order, primerange

from verify_four_cyclotomic_cofactors_at_each_root_layer import auxiliary_symbol
from verify_second_case_three_side_auxiliary_sieve import sieve


def oriented_sum(p, numerator, denominator, factors, argument):
    total = 0
    for prime, multiplicity in factors.items():
        if multiplicity % p == 0:
            continue
        assert argument % prime and prime % p == 1
        root = numerator * pow(denominator, -1, prime) % prime
        logs = {pow(root, j, prime): j for j in range(p)}
        assert len(logs) == p
        total += multiplicity * logs[pow(argument, (prime-1)//p, prime)]
    return 2 * pow(p-1, -1, p) * total % p


def small_integer_reciprocity():
    checks = wild = repeated = 0
    for p in (5, 7):
        for denominator in range(1, 19):
            if denominator % p == 0:
                continue
            for shift in (-1, 1):
                numerator = denominator + shift*p*p
                assert gcd(numerator, denominator) == 1
                cofactor = (numerator**p-denominator**p)//((numerator-denominator)*p)
                factors = factorint(cofactor)
                repeated += any(h > 1 for h in factors.values())
                assert oriented_sum(p, numerator, denominator, factors, p) == 0
                wild += 1
                for ell in primerange(2, 32):
                    if ell == p or ell % p == 1:
                        continue
                    if denominator % ell:
                        residue = numerator * pow(denominator, -1, ell) % ell
                        degree, digit = auxiliary_symbol(p, ell, residue)
                    else:
                        degree = int(n_order(ell, p))
                        digit = -((ell**degree-1)//p)
                    direct = digit * pow(degree, -1, p) % p
                    assert direct == oriented_sum(p, numerator, denominator, factors, ell)
                    checks += 1
    return checks, wild, repeated


def central_residue(p, ell, t, w):
    root_exponent = pow(p, -1, ell-1)
    m, v, n = (pow(z % ell, root_exponent, ell)
               for z in (1-t, 1-w, -p*(t+w)))
    assert n
    return -p*(m+v)*pow(2*n, -1, ell) % ell


def surviving_rows():
    p = 59
    expected = {53: (22, 25, 9), 137: (8, 39, 40), 277: (235, 53, 12)}
    for ell, result in expected.items():
        _, pairs, kappa = sieve(p, ell)
        assert pairs == ([(149, 149)] if ell == 277 else [(0, 1), (1, 0)])
        for t, w in pairs:
            x = central_residue(p, ell, t, w)
            degree, digit = auxiliary_symbol(p, ell, x)
            assert degree == 29 and kappa(x) == digit
            assert (x, digit, digit*pow(degree, -1, p) % p) == result
        print("surviving original pair(s), Frobenius", p, ell, pairs, result)
    linear = 0
    for p in primerange(5, 150):
        for ell in primerange(3, p):
            if (p-1) % (ell-1):
                continue
            for t in range(ell):
                w = (1-t) % ell
                assert central_residue(p, ell, t, w) == pow(2, -1, ell)
                linear += 1
    return linear


def original_support_probes():
    models = 0
    for p, q in ((5, 101), (7, 197), (11, 727)):
        assert q % (p*p) == 1
        units = {pow(u, p, q) for u in range(1, q)}
        phases = {v for v in range(1, q) if pow(v, p, q) == 1}
        for c in units:
            for phase in phases:
                b = (-c*phase) % q
                for u, v, w in ((0, b, c), (b, c, 0), (c, 0, b)):
                    for i, j in ((1, 1), (2, 1), (3, 2)):
                        for sign in (-1, 1):
                            probe = (pow(u, i, q) + sign*pow(v*w, j, q)) % q
                            assert probe in units
                            models += 1
    return models


def period_correlations():
    p, step, base = 5, 41*7, 1
    local = {}
    for q in (11, 31, 41):
        eta = next(pow(v, (q-1)//p, q) for v in range(2, q)
                   if pow(v, (q-1)//p, q) != 1)
        logs = {pow(eta, j, q): j for j in range(p)}
        local[q] = {v: logs[pow(v, (q-1)//p, q)] for v in range(1, q)}
    cases = 0
    for external in ((), (11,), (31,), (11, 31)):
        n = prod(external)
        period = 3*n
        values = []
        for k in range(period):
            d = base+step*k
            assert local[41][d % 41] == 0
            if any(d % q == 0 for q in external):
                values.append(None)
            else:
                values.append(sum((i+1)*local[q][d % q]
                                  for i, q in enumerate(external)) % p)
        digits = Counter((v-values[i]) % p for i, v in enumerate(values[1:]+values[:1])
                         if v is not None and values[i] is not None)
        assert len({digits[j] for j in range(1, p)}) == 1
        assert digits[0]-digits[1] == (-1)**len(external)*period//n
        if n > 1:
            counts = Counter(values[:n])
            assert all(counts[j] == prod(q-1 for q in external)//p for j in range(p))
        cases += 1
    return cases


def fixed_cusp_frobenius():
    inert_examples = {
        5: [449, 499, 199, 149, 1249],
        7: [1567, 2351, 881, 6173, 293, 97, 4703],
        11: [2903, 11131, 5323, 9437, 967, 9679, 10889, 241, 4597, 37993, 1693],
        13: [93287, 10139, 16561, 3041, 31771, 22307, 39883, 40897,
             337, 5407, 1013, 10477, 6421],
    }
    for p, primes in inert_examples.items():
        for digit, ell in enumerate(primes):
            assert isprime(ell) and ell % (p*p) == p*p-1
            assert (p**(p-1)-2**p) % ell
            alpha = pow(-p, pow(p, -1, ell-1), ell)
            x = -p*pow(2*alpha, -1, ell) % ell
            assert auxiliary_symbol(p, ell, x) == (2, 2*digit % p)

    p = 5
    split_examples = {
        0: (9405601, 3164409, 573625),
        1: (1864901, 208893, 1132092),
        2: (3269351, 792973, 1156414),
        3: (2289751, 942108, 203501),
        4: (1043351, 113839, 405799),
    }
    for digit, (ell, alpha, eta) in split_examples.items():
        assert isprime(ell) and ell % (p*p) == 1 and pow(alpha, p, ell) == ell-p
        roots = [pow(eta, j, ell) for j in range(p)]
        logs = {v: j for j, v in enumerate(roots)}
        assert len(logs) == p and pow(eta, p, ell) == 1
        assert all(pow(1-v, (ell-1)//p, ell) == 1 for v in roots[1:])
        x = -p*pow(2*alpha, -1, ell) % ell
        for marker in roots:
            t = x*marker % ell
            direct = -2*sum(pow(j, -1, p)*logs[pow(t-roots[j], (ell-1)//p, ell)]
                            for j in range(1, p))
            assert direct % p == digit and auxiliary_symbol(p, ell, t) == (1, digit)
    return sum(map(len, inert_examples.values())), p*len(split_examples)


def translated_valuation_rank():
    cases = 0
    for p in primerange(5, 75):
        matrix = [[pow((j+i) % p, p-2, p) for j in range(p)] for i in range(p)]
        rank = 0
        for col in range(p):
            row = next((i for i in range(rank, p) if matrix[i][col]), None)
            if row is None:
                continue
            matrix[rank], matrix[row] = matrix[row], matrix[rank]
            inverse = pow(matrix[rank][col], -1, p)
            for i in range(rank+1, p):
                coeff = matrix[i][col]*inverse % p
                matrix[i] = [(a-coeff*b) % p for a, b in zip(matrix[i], matrix[rank])]
            rank += 1
        assert rank == p-1
        cases += 1
    return cases


def rational_point_labels():
    """Remove the linear prime label and compare the two-shift formula."""
    from verify_paired_regular_roots_on_common_factor import hensel
    from sympy import primitive_root

    count = 0
    for p in (5, 7, 11, 13, 17, 19):
        q = next(q for q in primerange(p+1, 5000) if (q-1) % p == 0)
        root = pow(int(primitive_root(q)), (q-1)//p, q)
        modulus = q**4
        xi = hensel(root, 1, p, q, 4)
        for depth in (1, 2, 3):
            x = xi + q**depth
            for label in range(1, p):
                mark = pow(xi, pow(label, -1, p), modulus)
                observed = 0
                for shift in (1, -1):
                    point = x*pow(mark, shift, modulus) % modulus
                    for i in range(1, p):
                        difference = (point-pow(mark, i, modulus)) % modulus
                        v = 0
                        assert difference
                        while difference % q == 0:
                            v += 1
                            difference //= q
                        observed += v * pow(i, -1, p)
                predicted = depth * sum(pow((label+j) % p, p-2, p) for j in (1, -1))
                assert observed % p == predicted % p != 0
                count += 1
    return count


if __name__ == "__main__":
    print("reciprocity, wild splitting, repeated multiplicity examples",
          small_integer_reciprocity())
    print("linear auxiliary branches", surviving_rows())
    print("original support probe specializations", original_support_probes())
    print("exact external conductor correlations", period_correlations())
    print("inert endpoint readouts and split marked cusp readouts", fixed_cusp_frobenius())
    print("translated valuation ranks", translated_valuation_rank())
    print("conjugate valuations at genuine rational specializations", rational_point_labels())

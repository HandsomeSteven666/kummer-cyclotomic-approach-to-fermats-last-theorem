"""Independent finite-field, integral norm and support checks for the side-root tests."""

from math import ceil, gcd, log, prod, sqrt

from flint import fmpz_mod_poly_ctx
from sympy import Poly, Symbol, factorint, n_order, primerange

from verify_four_cyclotomic_cofactors_at_each_root_layer import auxiliary_symbol


def conductor_sum(p, m, v, n):
    total = 0
    for r, multiplicity in factorint(p**(p-1)-2**p).items():
        f = int(n_order(r, p))
        ring = fmpz_mod_poly_ctx(r)
        modulus = ring([1]*p).factor()[1][0][0]
        assert modulus.degree() == f
        eta = ring([0, 1]) % modulus
        powers = [eta.pow_mod(j, modulus) for j in range(p)]
        character_sum = 0
        for j in range(1, p):
            numerator = 2*n*powers[j]+p*m
            denominator = 2*n*powers[j]+p*v
            ratio = numerator.mul_mod(denominator.inverse_mod(modulus), modulus)
            log = powers.index(ratio.pow_mod((r**f-1)//p, modulus))
            character_sum += pow(j, -1, p)*log
        total += multiplicity*pow(f, -1, p)*character_sum
    return 2*pow(p-1, -1, p)*total % p


def norm_sum(p, side, n):
    """Use prime factors away from the conductor, on the other side of reciprocity."""
    norm = n**p//p+side**p
    assert gcd(norm, 2*p*(p**(p-1)-2**p)) == 1
    reading = 0
    for ell, multiplicity in factorint(abs(norm)).items():
        t = -p*side*pow(2*n, -1, ell) % ell
        f, digit = auxiliary_symbol(p, ell, t)
        reading += multiplicity*pow(f, -1, p)*digit
    return reading % p


def reciprocal_norms():
    records = []
    for p in (5, 7):
        nn = 2*p**3
        conductor = p**(p-1)-2**p
        for n in (nn, -nn):
            sides = [1+2*p*p*j for j in range(-3, 4)
                     if gcd(nn, 1+2*p*p*j) == 1 and
                     gcd(n**p//p + (1+2*p*p*j)**p, conductor) == 1]
            for m, v in zip(sides, sides[1:]):
                actual = (norm_sum(p, m, n)-norm_sum(p, v, n)) % p
                predicted = conductor_sum(p, m, v, n)
                assert actual == predicted, (p, m, v, n, actual, predicted)
                records.append((p, m, v, n, actual))
    assert all(any(case[0] == p and case[-1] for case in records) for p in (5, 7))
    return records


def support_and_parity():
    count = 0
    for p in (5, 7, 11, 13):
        for q in primerange(3, 200):
            if q == p:
                continue
            roots = [u for u in range(1, q) if pow(u, p, q) == q-1]
            for u in roots:
                for a, b, c in ((0, 1, u), (1, 0, u), (1, u, 0)):
                    S = a+b+c
                    if a:
                        assert (S-2*a) % q
                        if (S+a) % q == 0:
                            assert (2**p-1) % q == 0 and int(n_order(2, q)) == p
                    count += 1
        for a in (1, 3, 5, 7):
            for c in (2, 6):
                b = -a % 8
                assert sorted(((b+c-a) % 8, (a+c-b) % 8)) == [0, 4]
    return count


def resultant_check(p):
    t = Symbol("t")
    u = t**p
    pairs = [((2-u)**p+(u-1)**p+1, p**(p-1)*(1+t)**p+2**p*(3-u), 2),
             ((2*u-1)**p-(2*u+1)**p+1, p**(p-1)*(1+t)**p-2**p*u, -1)]
    values = []
    for G, H, constant in pairs:
        g, h = Poly(G, t), Poly(H, t)
        assert g.set_modulus(p) == Poly(constant, t, modulus=p)
        # Keeping h's top coefficient is essential when reducing the resultant.
        assert h.set_modulus(p).degree() == h.degree()
        result = int(g.resultant(h))
        assert result and result % p
        values.append(result)
    return values


def small_shift_examples():
    checks = []
    v, V = 7, 11
    for p in (5, 7, 11):
        A = v**(p-1)
        qset = sorted({3, 5, 7, 11, 13, p})
        step = 2**p
        first = ((step//2-A)*pow(V, -1, step)-3) % step
        for t in range(prod(qset)):
            k = first+step*t
            sides = A+k*V, A+(k+6)*V, 2*(A+(k+3)*V)
            if all(gcd(u, prod(qset)) == 1 for u in sides):
                break
        assert k and sum(sides[:2]) == sides[2]
        assert gcd(*sides[:2]) == 1 and sides[2] % (2*step) == step
        checks.append((p, k, sides))
    return checks


def wild_affine_line():
    """Two genuine integer polynomials; V and T model only the required endpoint data."""
    cases = 0
    examples = []
    for p, h in ((5, 3), (7, 3)):
        base = p**h
        V = next(q for q in primerange(base, 25*base)
                 if (q-1) % base == 0 and (q-1) % (p*base) != 0)
        v = 1
        T = (v**(p-1)-V)//(p**(h-1))
        assert gcd(V, T) == 1 and T % p == 0 and T % (p*p)
        assert gcd(V+T, V-T) in (1, 2)
        for k in range(-4, 5):
            if k % p == 0:
                continue
            value = V+k*T
            direct = [q for q, exponent in factorint(abs(value)).items()
                      if exponent % p and pow(q, p-1, p*p) != 1]
            assert direct and all(V % q and T % q for q in direct)
            g = gcd(k, V)
            Z, Y = value//g, V//g
            cyclo = (Z**p-Y**p)//((Z-Y)*p)
            assert (cyclo-1) % p == 0 and (cyclo-1) % (p*p) != 0
            primitive = [q for q, exponent in factorint(cyclo).items()
                         if exponent % p and (q-1) % (p*p)]
            assert primitive
            for q in primitive:
                assert (q-1) % p == 0 and int(n_order(Z*pow(Y, -1, q), q)) == p
                assert T % q and V % q
            if k == 1:
                examples.append((p, V, T, value, direct[0], primitive[0]))
            cases += 1
    return cases, examples


def bounded_external_character_probes():
    p = 5
    checks = zero_cases = 0
    for internal in (11, 31, 41):
        for external in ((), (61,), (71,), (61, 71)):
            primes = (internal, *external)
            tables = {}
            for q in primes:
                eta = next(pow(a, (q-1)//p, q) for a in range(2, q)
                           if pow(a, (q-1)//p, q) != 1)
                tables[q] = {pow(eta, j, q): j for j in range(p)}
            for multiplier in (1, 2, 3, 7):
                step = multiplier*internal
                modulus = prod(primes)
                bound = 1+ceil(sqrt(modulus)*(1+log(modulus)))
                hit = False
                for j in range(1, bound+1):
                    probe = 1+j*step
                    assert probe % internal == 1
                    if gcd(probe, modulus) != 1:
                        hit = True
                    else:
                        direct = sum(tables[q][pow(probe, (q-1)//p, q)]
                                     for q in primes) % p
                        reduced = sum(tables[q][pow(probe, (q-1)//p, q)]
                                      for q in external) % p
                        assert direct == reduced
                        hit |= bool(direct)
                assert hit == bool(external)
                zero_cases += not hit
                checks += 1
    return checks, zero_cases


if __name__ == "__main__":
    norms = reciprocal_norms()
    print("signed norm reciprocity cases", len(norms),
          "nonzero", sum(bool(r[-1]) for r in norms))
    print("examples", [next(r for r in norms if r[0] == p and r[-1]) for p in (5, 7)])
    print("primitive-coordinate residue models", support_and_parity())
    print("side resultants mod p", [(p, [v % p for v in resultant_check(p)])
                                     for p in (5, 7, 11)])
    print("elementary progression examples", small_shift_examples())
    print("affine wild lines, direct and exact-order witnesses", wild_affine_line())
    print("bounded full external-character tests, trivial cases",
          bounded_external_character_probes())

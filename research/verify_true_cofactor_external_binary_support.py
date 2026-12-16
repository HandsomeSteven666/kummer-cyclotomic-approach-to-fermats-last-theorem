"""Check the three cusp resultants and the additional central-ratio sieve."""

from flint import fmpz_poly, nmod_poly
from fractions import Fraction
from itertools import product
from math import comb
from sympy import Matrix, divisors, factorint, isprime, n_order, primerange, primitive_root

from verify_true_cofactor_two_tame_factors import axes, polynomials, valuation
from verify_four_cyclotomic_cofactors_at_each_root_layer import auxiliary_symbol


def mobius_form(poly):
    x = fmpz_poly([0, 1])
    degree = poly.degree()
    return sum(poly[i] * (x - 1)**i * (x + 1)**(degree - i)
               for i in range(degree + 1) if poly[i])


def check_cusps(p):
    x = fmpz_poly([0, 1])
    poly, _ = polynomials(p)
    form = mobius_form(poly)
    cusps = ((x**p - 1)**p - x**(p*p), (1 - x**p)**p - 1, x**(p*p) + 1)
    # These are affine resultants. The omitted direction [1:0] gives G(1).
    assert poly(1) != 0
    assert all(form.resultant(cusp) != 0 for cusp in cusps)
    return form.degree()


def check_prime(p, q, min_roots=1):
    t = nmod_poly([0, 1], q)
    left, right = (1 + t)**p, (1 - t)**p
    even, odd, shift = left + right, left - right, int(pow(p, p-1, q))

    def fibre(s):
        return (shift+s*odd)**p + (shift-s*odd)**p - (shift+s*even)**p

    old = fibre(1)
    degree = p*(p-1)-2
    if (old.degree() != degree or old.gcd(old.derivative()).degree() != 0
            or old.gcd(even).degree() != 0):
        return None
    roots = old.roots()
    if len(roots) < min_roots:
        return None
    derivative = p*(odd*((shift+odd)**(p-1) - (shift-odd)**(p-1))
                    - even*(shift+even)**(p-1))
    for s in {pow(i, p, q) for i in range(q)}:
        # For s != 1 we may omit the nonzero constant divisor s-1.
        other = derivative if s == 1 else fibre(s) - old
        if old.gcd(other).degree() > 0:
            return None
    return [int(root) for root, _ in roots]


def check_numerator_fibre(p):
    """Compute exact coefficient valuations in Q_p(V), using its power basis."""
    e = p - 1
    z = fmpz_poly([0, 1])
    even = ((1+z)**p + (1-z)**p) // 2
    odd = ((1+z)**p - (1-z)**p) // 2
    in_v = [comb(p, i)*((2*even**i if i % 2 == 0 else 0) - odd**i)
            for i in range(p+1)]
    # In the V-power basis, 2p V^e = -1 - sum 2 binom(p,i) V^i.
    reduced = [2*p*f for f in in_v[:e]]
    for i in range(0, e, 2):
        scalar = 1 if i == 0 else 2*comb(p, i)
        reduced[i] -= scalar*in_v[e]
        reduced[i+1] -= scalar*in_v[p]
    assert all(polynomial[0] == 0 for polynomial in reduced)
    values = {}
    for j in range(1, p*p+1):
        # Fractional parts of the valuations of the nonzero summands differ.
        weights = [Fraction(valuation(abs(int(polynomial[j])), p)-1) - Fraction(i, e)
                   for i, polynomial in enumerate(reduced) if polynomial[j]]
        if weights:
            values[j] = min(weights)
    for weight, endpoints in ((Fraction(p-2, e), [1, 2]),
                              (Fraction(2*p-1, e*(p*p-2)), [2, p*p])):
        lowest = min(value+j*weight for j, value in values.items())
        assert [j for j, value in values.items() if value+j*weight == lowest] == endpoints
    assert values[1] == 2-Fraction(1, e) and values[2] == 1
    assert values[p*p] == -Fraction(p, e)


def check_marked_values():
    for p, q, t, expected, symbol in ((5, 271, 227, 71, 100), (7, 379, 211, 331, 125),
                                       (11, 67, 60, 2, 64), (37, 1777, 813, 534, 1745)):
        old, derivative = polynomials(p)
        poly = nmod_poly([int(a % q) for a in old], q)
        assert poly.degree() == old.degree() and poly(t) == 0 and poly.derivative()(t) != 0
        assert derivative(t) % q != 0 and 0 not in axes(t, p, 1, q)
        def value(z):
            shift = pow(p, p-1, q)
            phase = 2*pow(z, p, q)
            return (pow(shift+phase, p, q) + pow(shift-phase, p, q) - pow(shift, p, q)) % q
        assert value(t) == expected and pow(expected, (q-1)//p, q) == symbol != 1
        if p == 37:
            assert poly.gcd(poly.derivative()).degree() == 0
            assert sorted((int(r), value(int(r))) for r, _ in poly.roots()) == [(813, 534), (964, 534)]


def check_two_sided_identity():
    # Rational test inputs obey its endpoint and local power hypotheses;
    # the common prime also tests deleting a term on each side.
    p = 5
    samples = [(31, 6, 1, 401*21),
               (251, 1, 11, 6586781*pow(251*6586781, -1, 25*11))]
    for x, y, b, j in samples:
        norm = sum(x**i * y**(p-1-i) for i in range(p))//p
        factors = factorint(norm)
        def logarithm(q, a):
            base = x*pow(y, -1, q) % q
            target = pow(a, (q-1)//p, q)
            return next(i for i in range(p) if pow(base, i, q) == target)
        def unit(a, q):
            while a % q == 0:
                a //= q
            return a
        assert pow(x*j, p-1, p*p) == 1
        assert all(logarithm(q, x*j) == 0 for q in factorint(b))
        lhs = 0
        for s, multiplicity in factorint(j).items():
            frobenius = 2*sum(w*logarithm(q, s) for q, w in factors.items() if q != s)
            fermat = (pow(s, p-1, p*p)-1)//p
            lhs += multiplicity*(frobenius-fermat)
        rhs = 2*sum(w*logarithm(q, unit(x*j,q)) for q,w in factorint(norm//(b*b)).items())
        assert (lhs-rhs) % p == 0


def check_complementary_power_primes():
    for p, q, u, generator, symbol_count, target in (
        (5, 191, 2, 19, 3, 109), (7, 379, 87, 2, 4, 86),
        (37, 48619, 840, 2, 24, 4164),
        (1093, 81056881, 22438786, 7, 700, 27641821),
        (3511, 63199, 1, 3, 2219, 44086),
    ):
        assert isprime(p) and isprime(q)
        k = (q-1)//p
        assert k*p == q-1 and k % p != 0
        mu = pow(generator, k, q)
        assert mu != 1 and pow(mu, p, q) == 1
        shift = pow(p, p-1, q)
        y = 2*pow(u, p, q)
        assert (pow(shift+y, p,q) + pow(shift-y,p,q) - pow(shift,p,q)) % q == 0
        assert (pow(shift+y,p-1,q) - pow(shift-y,p-1,q)) % q != 0
        assert u*(shift+y)*(shift-y) % q != 0
        symbols = {pow(1+pow(mu, i, q), k, q) for i in range(1, p)}
        assert pow(2,k,q) != 1 and len(symbols) == symbol_count
        assert pow(4,k,q) == target and target not in symbols
        if p in (1093, 3511):
            assert pow(2,p-1,p*p) == 1


def check_complementary_small_primes():
    checks = disks = 0
    for p in primerange(5, 200):
        for ell in primerange(3, p):
            if (p-1) % (ell-1):
                continue
            # c is a unit. The original equation normalizes to a+b=-1 (mod ell).
            inv_two = pow(2, -1, ell)
            for a in range(ell):
                b = (-1-a) % ell
                m, v, n = (a+1) % ell, (b+1) % ell, -p % ell
                x = -p*(m+v)*pow(2*n, -1, ell) % ell
                assert x == inv_two
                alpha = (1+2*pow(x,p,ell)*pow(p,1-p,ell)) % ell
                assert alpha == 2 and pow(alpha,p,ell) == 2
                assert (m == v) == ((a-b) % ell == 0)
                checks += 1
            # For c=0 the marked central branch has x=1.
            assert (2-pow(1+2*pow(p,1-p,ell),p,ell)) % ell != 0
            # Lift the actual g(t,x^p)=0, in its coordinate z=x^p/L.
            for t in (ell, 2*ell, ell*ell):
                depth = 2*valuation(t,ell)+valuation(p-1,ell)+5
                modulus = ell**depth
                even = (pow(1+t,p,modulus)+pow(1-t,p,modulus)) % modulus
                odd = (pow(1+t,p,modulus)-pow(1-t,p,modulus)) % modulus
                z = inv_two
                for _ in range(4):
                    u, v, w = 1+z*odd, 1-z*odd, 1+z*even
                    residual = pow(u,p,modulus)+pow(v,p,modulus)-pow(w,p,modulus)
                    slope = p*(odd*(pow(u,p-1,modulus)-pow(v,p-1,modulus))
                               -even*pow(w,p-1,modulus))
                    z = (z-residual*pow(slope,-1,modulus)) % modulus
                assert (pow(1+z*odd,p,modulus)+pow(1-z*odd,p,modulus)
                        -pow(1+z*even,p,modulus)) % modulus == 0
                residual = (2-pow(1+2*z,p,modulus)) % modulus
                assert residual % ell**(2*valuation(t,ell)) == 0
                divided = residual//ell**(2*valuation(t,ell))
                assert (divided % ell == 0) == ((p-1)*(2*p-1) % ell == 0)
                if (p-1) % ell == 0:
                    assert divided and valuation(divided,ell) == valuation(p-1,ell), (p,ell,t)
                if ell == 3 and p % 9 in (2, 8):
                    assert divided and valuation(divided,ell) == 1
                disks += 1
    for p, ell, expected in ((13,5,2), (41,5,19), (61,5,39),
                             (61,11,38), (67,7,23), (73,5,60)):
        degree, digit = auxiliary_symbol(p,ell,pow(2,-1,ell))
        assert digit*pow(degree,-1,p) % p == expected
    return checks, disks


def check_complementary_denominator_marks():
    p = 5
    for q, zeta, h in ((4871,4693,1), (32051,9111,2)):
        assert isprime(q) and valuation(q-1,p) == h
        exponent = (q-1)//p**h
        assert pow(zeta,p,q) == 1 and zeta != 1 and pow(2,exponent,q) == 1
        for i in range(1,p):
            eps = pow(zeta,i,q)
            real_unit = (1+eps)*pow(zeta,(-i*pow(2,-1,p))%p,q) % q
            assert pow(real_unit,exponent,q) == 1
            for j in range(1,p-1):
                if (2*j+1) % p == 0:
                    continue
                # q is prime; one primitive root generates every possible scale class.
                generator = int(primitive_root(q))
                for scale in range(p**h):
                    m = pow(generator,scale,q)
                    v = -eps*m % q
                    r = pow(m,p-1,q)*pow(eps,j,q) % q
                    for g in (1,2):
                        x = generator
                        hminus = (m-v)*pow(g,-1,q) % q
                        delta = pow(-g*pow(x,p,q),p,q)
                        cofactor = delta*pow(hminus,-2,q) % q
                        rows = (m,v,r,cofactor,pow(m,p-1,q),pow(v,p-1,q))
                        assert sum(pow(value,exponent,q) != 1 for value in rows[:4]) >= 3
                        assert sum(pow(value,exponent,q) != 1 for value in rows) >= 4
                        kappa = 2//g
                        marked = kappa*kappa*cofactor*m*v % q
                        real = 4*pow(2+eps+pow(eps,-1,q),-1,q) % q
                        assert pow(marked,(q-1)//p,q) == pow(real,(q-1)//p,q)
    q,p = 1777,37
    k0 = (2*pow(p,p*(p-1),q)-pow(pow(p,p-1,q)+2,p,q)) % q
    assert k0 == 444 and pow(k0,48,q) == 995
    for t in (813,964):
        f = (pow(t,-2,q)-1) % q
        assert f == 307 and pow(f,48,q) == 426 and pow(f*k0,48,q) == 944


def check_bernoulli_denominator_elimination():
    examples = (
        (1093, (4373,17489,43721,76511,89627,135533,168323,181439,207671,286367,306041),
         (1024,1)),
        (3511, (35111,77243,161507,245771,266837,372167,477497,561761,603893,667091,793487),
         (512,2,1)),
    )
    for p, primes, expected_counts in examples:
        support = [n+1 for n in divisors(p-1) if n+1 not in (2,p) and isprime(n+1)]
        rows, targets = [], []
        for q in primes:
            k = (q-1)//p
            assert isprime(q) and q == k*p+1 and k % p
            root = int(primitive_root(q))
            powers = {pow(root,p*i,q) for i in range(k)}
            assert len(powers) == k and all((-1-a) % q not in powers for a in powers)
            logs = {pow(root,k*i,q): i for i in range(p)}
            assert len(logs) == p
            shift = pow(p,p-1,q)
            constant = (2*pow(shift,p,q)-pow(shift+2,p,q)) % q
            target = logs[pow(constant,k,q)]
            assert target
            rows.append([logs[pow(s,k,q)] for s in support])
            targets.append(target)
        dimension = len(support)
        matrix = Matrix(rows[:dimension])
        inverse = matrix.inv_mod(p)
        # Each bit selects the nonzero branch in its independently forced row.
        columns = [[int(inverse[i,j])*targets[j] % p for i in range(dimension)]
                   for j in range(dimension)]
        candidates = {tuple(sum(bit*col[i] for bit,col in zip(bits,columns)) % p
                            for i in range(dimension))
                      for bits in product((0,1), repeat=dimension)}
        counts = [len(candidates)]
        for row, target in zip(rows[dimension:], targets[dimension:]):
            candidates = {vec for vec in candidates
                          if sum(a*b for a,b in zip(row,vec)) % p in (0,target)}
            counts.append(len(candidates))
        assert tuple(counts) == expected_counts and candidates == {(0,)*dimension}
        print('Bernoulli denominator, remaining vectors:', p, support, counts)


def check_bernoulli_paired_classes():
    cases = (
        (1093, 5, (3,7,13),
         (4373,17489,43721,76511,89627,135533,168323,181439,207671,286367,
          306041,332273,365063,378179,384737,437201,443759,463433,502781),
         (4205864,1700816,678308,268385,109038,44531,17756,7250,2917,1167,
          454,174,73,35,15,9,3,1,0)),
        (3511, 7, (3,),
         (35111,77243,161507,245771,266837,372167,477497,561761,603893,667091,
          793487,919883,940949,1109477,1193741,1256939,1341203,1572929),
         (10209988,4071200,1616524,640404,254437,102064,40477,15857,6166,2445,
          981,370,157,62,29,14,2,0)),
    )
    for p, exceptional, fixed, primes, counts in cases:
        support = [n+1 for n in divisors(p-1) if n+1 not in (2,p) and isprime(n+1)]
        assert all(pow(s,p-1,p*p) != 1 for s in support)
        assert tuple(s for s in support if (p-1) % s == 0) == fixed
        assert [s for s in support if (2*p-1) % s == 0] == [exceptional]
        phases = list(product((0,1),repeat=len(fixed)))
        # For each fixed choice and exponent of 2 store a mask for the other exponent.
        full = (1<<p)-1
        masks = [[full]*p for _ in phases]
        refined_counts = []
        for q, expected in zip(primes,counts):
            k = (q-1)//p
            assert isprime(q) and q == k*p+1 and k % p
            root = int(primitive_root(q))
            powers = {pow(root,p*i,q) for i in range(k)}
            assert len(powers) == k and all((-1-a) % q not in powers for a in powers)
            logs = {pow(root,k*i,q): i for i in range(p)}
            def digit(x):
                return logs[pow(x%q,k,q)]
            shift = pow(p,p-1,q)
            assert digit(2*pow(shift,p,q)-pow(shift+2,p,q))
            # eps is any nontrivial p-th root, independently in each row.
            allowed = {digit(4*pow(2+eps+pow(eps,-1,q),-1,q)) for eps in logs if eps != 1}
            variable_a, variable_b = digit(2),digit(exceptional)
            weights = [digit(s)*valuation(p-1,s) for s in fixed]
            if variable_b:
                inv_b = pow(variable_b,-1,p)
                mask = sum(1<<((i*inv_b)%p) for i in allowed)
            for bits, previous in zip(phases,masks):
                offset = sum(a*b for a,b in zip(bits,weights))
                for exponent_a, remaining in enumerate(previous):
                    if not remaining:
                        continue
                    start = (variable_a*exponent_a+offset) % p
                    if variable_b:
                        distance = start*inv_b % p
                        rotated = (mask>>distance) | ((mask<<(p-distance))&full)
                        previous[exponent_a] &= rotated
                    elif start not in allowed:
                        previous[exponent_a] = 0
            assert sum(m.bit_count() for row in masks for m in row) == expected
            # The local critical-prime refinement restricts the second exponent to 0,1.
            refined_counts.append(sum((m&3).bit_count() for row in masks for m in row))
        assert not any(m for row in masks for m in row)
        assert 1+refined_counts.index(0) == (11 if p == 1093 else 13)
        print('paired classes outside the whole Bernoulli denominator:', p, len(primes), counts[-3:])


def local_two_root(p, ell, digits):
    modulus = ell**digits
    exponent = pow(p,-1,(ell-1)*ell**(digits-1))
    return pow(2,exponent,modulus)


def fixed_diagonal_jet(p, ell, digits, count):
    # Evaluate (25) modulo both the prime power and t^(2*count+1).
    modulus = ell**digits
    alpha = local_two_root(p,ell,digits)
    z = (alpha-1)*pow(2,-1,modulus)%modulus
    degree = 2*count+1
    coeff = [2*z*comb(p,j)%modulus if j <= p else 0 for j in range(degree)]
    even = nmod_poly([c if j%2 == 0 else 0 for j,c in enumerate(coeff)],modulus)
    odd = nmod_poly([c if j%2 else 0 for j,c in enumerate(coeff)],modulus)
    variable = nmod_poly([0,1],modulus)
    trunc = variable**degree
    residual = (1+even).pow_mod(p,trunc)-(1+odd).pow_mod(p,trunc)-(1-odd).pow_mod(p,trunc)
    assert residual[0] == 0
    return [int(residual[2*j]) for j in range(1,count+1)]


def critical_three_phase():
    for depth, root in enumerate((2,5,23,77,158,158),1):
        modulus = 3**depth
        good = []
        for representative in range(1,2*modulus,2):
            if representative%3 == 0:
                continue
            alpha = local_two_root(representative,3,depth)
            if (1-representative*alpha*(alpha-1))%modulus == 0:
                good.append(representative%modulus)
        assert good == [root]
    for r,p in enumerate((5,23,77,401),2):
        coeff = fixed_diagonal_jet(p,3,7,4)
        assert coeff[1]%3**(r-1) == coeff[2]%3**max(0,r-3) == 0
    jet = fixed_diagonal_jet(887,3,7,4)
    assert (jet[1]%243,jet[2]%27,jet[3]%3) == (81,9,0)
    for p,ell,expected in ((1093,5,122),(3511,7,170)):
        alpha = local_two_root(p,ell,3)
        assert alpha == expected and valuation(abs(1-p*alpha*(alpha-1)),ell) == 1
    for p,critical_w,critical_v,critical_digit in ((887,10,1,2),(5261,1,5,1)):
        digits = 12
        modulus = 3**digits
        # The omitted terms of J(9w)/729 vanish modulo 3^digits.
        coeff = fixed_diagonal_jet(p,3,digits+6,(digits+7)//2)
        assert valuation(coeff[0],3) == 6 and coeff[0]//729%3 == 1
        scaled = [c*9**j//729 % modulus for j,c in enumerate(coeff)]
        poly = nmod_poly(scaled,modulus)
        der = poly.derivative()
        w = 1
        for _ in range(5):
            w = (w-int(der(w))*pow(int(der.derivative()(w)),-1,modulus))%modulus
        value = int(poly(w))
        assert int(der(w)) == 0 and w%27 == critical_w
        assert valuation(value,3) == critical_v and value//3**critical_v%3 == critical_digit
    coeff = fixed_diagonal_jet(34421,3,10,4)
    assert valuation(coeff[0],3) == 8 and coeff[0]//3**8%3 == 2
    samples = ((887,{3:7,9:6}), (5261,{3:11,6:8,9:6,24:10}),
               (34421,{18:9,9:10,90:11,396:12,333:13,2520:14}))
    for p, cases in samples:
        assert isprime(p)
        # Independently lift the original equation in z, and reconstruct the three coordinates.
        modulus=3**26
        for t, expected in cases.items():
            m,v=1+t,1-t
            even=(pow(m,p,modulus)+pow(v,p,modulus))%modulus
            odd=(pow(m,p,modulus)-pow(v,p,modulus))%modulus
            z=2
            for _ in range(5):
                u,v0,w=1+z*odd,1-z*odd,1+z*even
                value=pow(u,p,modulus)+pow(v0,p,modulus)-pow(w,p,modulus)
                derivative=p*(odd*(pow(u,p-1,modulus)-pow(v0,p-1,modulus))
                              -even*pow(w,p-1,modulus))
                z=(z-value*pow(derivative,-1,modulus))%modulus
            x=pow(z*pow(p,p-1,modulus),pow(p,-1,2*modulus//3),modulus)
            n=-p*pow(x,-1,modulus)%modulus
            c=(even-pow(n,p,modulus)*pow(p,-1,modulus))*pow(2,-1,modulus)%modulus
            a,b=(pow(m,p,modulus)-c)%modulus,(pow(v,p,modulus)-c)%modulus
            assert (a*b*c)%3 != 0 and (pow(a,p,modulus)+pow(b,p,modulus)+pow(c,p,modulus))%modulus == 0
            value=(2-pow(1+2*z,p,modulus))%modulus
            assert valuation(value,3)-2*valuation(t,3) == expected


if __name__ == '__main__':
    for exponent in (5, 7, 11):
        print('cusp resultants nonzero:', exponent, check_cusps(exponent))
    for exponent in (5, 7):
        for prime in primerange(3, 6000):
            if prime == exponent or n_order(prime % exponent, exponent) != (exponent-1)//2:
                continue
            roots = check_prime(exponent, prime, exponent-3)
            if roots is not None:
                print('old fibre has roots, new ratio has none:', exponent, prime, sorted(roots))
                break
        else:
            raise AssertionError(('no witness in interval', exponent))
    for exponent, prime, example in ((5, 251, 35), (7, 673, 65), (37, 1777, 813)):
        roots = check_prime(exponent, prime)
        assert prime % exponent == 1 and example in roots
        assert example not in (1, prime-1) and 0 not in axes(example, exponent, 1, prime)
        print('split prime, allowed marked fibre only:', exponent, prime, sorted(roots))
    for exponent in (5, 7, 11, 13, 17, 19, 37):
        check_numerator_fibre(exponent)
        print('numerator-field fibre: both exact supporting lines verified:', exponent)
    check_marked_values()
    check_two_sided_identity()
    print('four Kummer witnesses and two reciprocity samples verified')
    check_complementary_power_primes()
    print('five complementary-power sieves, including 1093 and 3511, verified')
    print('complementary small-prime rows and lifted diagonal disks:', check_complementary_small_primes())
    check_complementary_denominator_marks()
    print('two central character depths and both roots at the true cofactor verified')
    check_bernoulli_denominator_elimination()
    check_bernoulli_paired_classes()
    critical_three_phase()
    print('critical-prime jets, simple and quadratic collisions, and twelve lifted original points verified')

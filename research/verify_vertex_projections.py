"""Exact finite checks for the vertex projection and tame ramification manuscript."""

from collections import deque
from itertools import combinations, product
from math import comb, gcd, isqrt

from sympy import Poly, cyclotomic_poly, div, isprime, nthroot_mod, primitive_root, resultant, symbols


class RamifiedQuotient:
    """Z/q^precision [tau] / (tau^degree - q), in the power basis."""

    def __init__(self, degree, q, precision):
        self.degree = degree
        self.q = q
        self.precision = precision
        self.modulus = q**precision
        self.one = self.scalar(1)
        self.tau = (0, 1) + (0,) * (degree - 2)

    def scalar(self, value):
        return (value % self.modulus,) + (0,) * (self.degree - 1)

    def add(self, x, y):
        return tuple((a + b) % self.modulus for a, b in zip(x, y))

    def scale(self, x, coefficient):
        return tuple(a * coefficient % self.modulus for a in x)

    def multiply(self, x, y):
        work = [0] * (2 * self.degree - 1)
        for i, a in enumerate(x):
            if a:
                for j, b in enumerate(y):
                    work[i + j] += a * b
        for i in range(self.degree, len(work)):
            work[i - self.degree] += self.q * work[i]
        return tuple(a % self.modulus for a in work[:self.degree])

    def power(self, x, exponent):
        result = self.one
        while exponent:
            if exponent & 1:
                result = self.multiply(result, x)
            x = self.multiply(x, x)
            exponent >>= 1
        return result

    def inverse(self, x):
        guess = self.scalar(pow(x[0], -1, self.q))
        for _ in range((self.degree * self.precision).bit_length()):
            error = self.add(self.one, self.scale(self.multiply(x, guess), -1))
            if not any(error):
                return guess
            guess = self.multiply(guess, self.add(self.one, error))
        assert self.multiply(x, guess) == self.one
        return guess

    def principal_root(self, x):
        assert x[0] % self.q == 1
        p = self.degree
        guess = self.one
        for _ in range((p * self.precision).bit_length()):
            derivative_unit = self.power(guess, p - 1)
            error = self.add(x, self.scale(self.multiply(guess, derivative_unit), -1))
            if not any(error):
                return guess
            correction = self.multiply(error, self.inverse(derivative_unit))
            guess = self.add(guess, self.scale(correction, pow(p, -1, self.modulus)))
        assert self.power(guess, p) == x
        return guess


def lifted_cube_root(q, precision):
    root = pow(int(primitive_root(q)), (q - 1) // 3, q)
    modulus = q
    for _ in range(1, precision):
        residual = (root**2 + root + 1) // modulus
        root += modulus * (-residual * pow(2 * root + 1, -1, q) % q)
        modulus *= q
    assert (root**2 + root + 1) % modulus == 0
    return root


def tame_fermat_points():
    checked = 0
    for p, q in ((5, 31), (7, 43), (11, 67)):
        precision = 3 * p + 6
        ring = RamifiedQuotient(p, q, precision)
        w = lifted_cube_root(q, precision)
        for exponent in (1, 2):
            u = ring.power(ring.tau, exponent)
            for m, (a, k) in product(range(p), ((0, 1), (1, q), (q, 2), (2, -3))):
                alpha = ring.scalar(w) if m == 0 else ring.power(u, m)
                s = ring.power(alpha, p)[0]
                beta = (ring.scalar(-w**2) if m == 0
                        else ring.principal_root(ring.scalar(1 + s)))
                ell = k * s * pow(1 + s, -1, ring.modulus) % ring.modulus
                h = ring.multiply(u, ring.inverse(ring.add(ring.one, ring.scale(u, a))))
                first_unit = ring.add(ring.one, ring.scale(h, k))
                second_unit = ring.add(ring.one, ring.scale(h, ell))
                x = ring.multiply(alpha, ring.principal_root(first_unit))
                y = ring.multiply(beta, ring.principal_root(second_unit))
                parameter = ring.scale(first_unit, s)
                assert ring.power(x, p) == parameter
                assert ring.power(y, p) == ring.add(ring.one, parameter)
                assert any((x[i] * y[j] - x[j] * y[i]) % ring.modulus
                           for i, j in combinations(range(1, p), 2))
                checked += 1
    return checked


class QuadraticResidues:
    """Elements a+b*w of F_p^2 encoded by a+p*b, with w^2 a nonsquare."""

    def __init__(self, p):
        self.p = p
        self.size = p * p
        self.nonsquare = next(a for a in range(2, p) if pow(a, (p-1)//2, p) == p-1)

    def add(self, x, y):
        p = self.p
        return (x % p + y % p) % p + p * ((x // p + y // p) % p)

    def multiply(self, x, y):
        p = self.p
        a, b = x % p, x // p
        c, d = y % p, y // p
        return (a*c + self.nonsquare*b*d) % p + p * ((a*d + b*c) % p)

    def power(self, x, exponent):
        total = 1
        while exponent:
            if exponent & 1:
                total = self.multiply(total, x)
            x = self.multiply(x, x)
            exponent >>= 1
        return total

    def subline_intersections(self):
        p, size = self.p, self.size
        coefficients = [0] + [comb(p, i) // p % p for i in range(1, p)]
        permitted = {size}
        for x in range(size):
            value = 0
            for c in reversed(coefficients):
                value = self.add(self.multiply(value, x), c)
            if value == 0:
                permitted.add(x)
        primitive = next(x for x in range(2, size)
                         if len({self.power(x, i) for i in range(size - 1)}) == size - 1)
        moves = [[self.add(x, c) for x in range(size)] + [size] for c in (1, p)]
        moves.append([self.multiply(x, primitive) for x in range(size)] + [size])
        moves.append([size] + [self.power(x, size-2) for x in range(1, size)] + [0])
        rational_line = frozenset(range(p)) | {size}
        seen = {rational_line}
        pending = deque([rational_line])
        largest = 0
        while pending:
            line = pending.popleft()
            largest = max(largest, len(line & permitted))
            for move in moves:
                image = frozenset(move[x] for x in line)
                if image not in seen:
                    seen.add(image)
                    pending.append(image)
        assert len(seen) == p * (p*p + 1)
        assert largest < p
        return len(seen), len(permitted), largest


def rational_roots(p):
    modulus = p * p
    return [x for x in range(1, p-1)
            if (pow(1+x, p, modulus) - pow(x, p, modulus) - 1) % modulus == 0]


def rational_bound_examples():
    examples = {}
    for p in (11, 13, 17, 37, 59, 83, 101, 131, 149):
        roots = rational_roots(p)
        if p % 3 == 1:
            assert any((r*r+r+1) % p == 0 for r in roots)
        if roots:
            b = roots[0]
            z = b**p
            assert ((1+b)**p - 1 - z) % (p*p) == 0
            for j in range(p):
                assert ((1+b)**p - 1 - z - p*p*j) % (p*p) == 0
            examples[p] = len(roots), 2
        else:
            assert p % 3 == 2
            examples[p] = 0, p + 2
    return examples


def check_norms_and_elimination():
    t, z = symbols("t z")
    identities = 0
    for p in (5, 7):
        for a, b, c, d in ((1, 0, 0, 1), (1, 1, 0, 1), (3, 1, 2, -1), (0, 1, 1, 0)):
            polynomial = (d*z-b)**p - 2*(a-c*z)**p
            substitution = (d*(a*t+b)-b*(c*t+d))**p - 2*(a*(c*t+d)-c*(a*t+b))**p
            assert Poly(substitution, t).rem(Poly(t**p-2, t)).is_zero
            assert Poly(polynomial.subs(z, z**p), z).degree() == p**2
            identities += 1
        assert Poly(z**(p*p)-2, z).is_irreducible
        assert Poly((z**p-1)**p-2, z).is_irreducible
    def norm(a, b):
        return a*a-a*b+b*b
    for (u,v), (w,s), (a,b), p in product(
            ((2,3), (3,1), (-4,5)), ((1,-4),(5,-3)),
            ((1,0),(0,1),(2,-1),(-3,2)), (5,7,11)):
        left = norm(a**p*u + b**p*w, a**p*v + b**p*s)
        uj, ul, ui = norm(u,v), norm(w,s), norm(u+w,v+s)
        assert left == uj*a**(2*p) + (ui-uj-ul)*(a*b)**p + ul*b**(2*p)
        identities += 1
    return identities


def flexes_over_residue_fields():
    points = 0
    for p, q in ((5,31), (7,43), (11,67), (11,199), (13,157)):
        assert isprime(q) and (q-1) % p == 0
        for x, y in product(range(q), repeat=2):
            if (pow(x,p,q) + pow(y,p,q) + 1) % q:
                continue
            if x*y:
                m = -pow(x,p-1,q) * pow(pow(y,p-1,q), -1, q) % q
                second = comb(p,2) * (pow(x,p-2,q) + pow(y,p-2,q)*m*m)
                assert second % q == -comb(p,2)*pow(x,p-2,q)*pow(pow(y,p,q),-1,q) % q
                assert second % q
            else:
                nonzero = x or y
                assert pow(nonzero, p, q) == q-1
            points += 1
    return points


def modular_rank(rows, q):
    work = [list(row) for row in rows]
    pivot = 0
    for col in range(len(work[0])):
        index = next((i for i in range(pivot, len(work)) if work[i][col]), None)
        if index is None:
            continue
        work[pivot], work[index] = work[index], work[pivot]
        inverse = pow(work[pivot][col], -1, q)
        for i in range(pivot + 1, len(work)):
            factor = work[i][col] * inverse % q
            if factor:
                for j in range(col, len(work[i])):
                    work[i][j] = (work[i][j] - factor * work[pivot][j]) % q
        pivot += 1
        if pivot == len(work):
            break
    return pivot


def orbit_equations():
    """Two conjugate radicands 3+w and 3+w^2, of norm 7, with 1+T of norm 13."""
    cases = []
    for p, q, w in ((5, 13831, 2234), (7, 570403, 399741)):
        assert isprime(q) and (w*w+w+1) % q == 0
        large, small = [], []
        for t in (3+w, 2-w):
            slopes = nthroot_mod(t % q, p, q, all_roots=True)
            first = nthroot_mod((-1-t) % q, p, q, all_roots=True)
            assert len(slopes) == len(first) == p
            large.extend(product(first, slopes))
            small.extend(product(first, slopes[:1]))
        assert len(set(large)) == 2*p*p
        assert all((pow(y, 2*p, q) - 5*pow(y, p, q) + 7) % q == 0 for x,y in large)
        for points, threshold in ((small, 2), (large, 2*p)):
            for degree in (threshold-1, threshold):
                powers = [(i,j) for i in range(min(degree+1,p)) for j in range(degree-i+1)]
                rows = [[pow(x,i,q)*pow(y,j,q) % q for i,j in powers] for x,y in points]
                dimension = len(powers) - modular_rank(rows,q)
                assert dimension == int(degree == threshold)
                cases.append((p, len(points), degree, dimension))
    return cases


def elimination_model():
    x, y, m = symbols("x y m")
    b = x+y+1
    v = x*y+x+y
    w = b*b-3*v
    examples = []
    for p in (5, 7, 11):
        res = resultant(3*m*m-3*b*m+b*b-v, (m-x)**p+(m-y)**p+(m-1)**p, m)
        h, remainder = div(res, w, x, y)
        poly = Poly(h, x, y)
        degree = 2*p-2
        assert remainder == 0 and poly.total_degree() == degree
        assert Poly(h-3**p*w**(p-1), x, y, modulus=p).is_zero
        omega = symbols("omega")
        phi = sum((omega*y-omega**2)**i*(y-1)**(p-1-i) for i in range(p))
        axis = resultant(omega**2+omega+1, phi, omega)
        assert Poly(h.subs(x,0)-3*axis, y).is_zero
        terms = [(i,j,int(coef)) for (i,j),coef in poly.terms()]
        count = 0
        for a0 in range(1,10):
            for b0 in range(a0,12):
                for height in range(b0+1,a0+b0):
                    c0 = -height
                    s = a0+b0+c0
                    ss = a0*b0+b0*c0+c0*a0
                    g = gcd(s, ss)
                    u = [a*a+a*b+b*b for a,b in ((b0,c0),(c0,a0),(a0,b0))]
                    assert all(z % g == 0 for z in u)
                    norm = sum(c*u[0]**i*u[1]**j*u[2]**(degree-i-j) for i,j,c in terms)
                    others = (a0*a0-b0*c0, b0*b0-a0*c0, c0*c0-a0*b0)
                    fermat = sum(t**p for t in (a0,b0,c0))
                    assert (s*s-3*ss)*norm == 3**p*s**(p-2)*fermat*sum(t**p for t in others)
                    ua,ub,uc = (t//g for t in u)
                    total = ua+ub+uc
                    pair = ua*ub+ub*uc+uc*ua
                    assert 4*pair-total**2 == 3*(ss//g)**2
                    discriminant_root = isqrt((4*pair-total**2)//3)
                    low = (total-discriminant_root)//2
                    assert [low-z for z in (ua,ub,uc)] == [s*coord//g for coord in (a0,b0,c0)]
                    assert [total-low-z for z in (ua,ub,uc)] == [t//g for t in others]
                    count += 1
        examples.append((p, degree, len(terms), count))
    return examples


def lifted_pth_root(target, root, p, q, precision):
    modulus = q
    assert (root**p-target) % modulus == 0
    for _ in range(1, precision):
        residual = (pow(root, p, modulus*q)-target) // modulus
        root += modulus * (-residual * pow(p*pow(root,p-1,q), -1, q) % q)
        modulus *= q
    assert (pow(root,p,modulus)-target) % modulus == 0
    return root


def truncated_valuation(value, q, precision):
    for e in range(precision):
        if value % q:
            return e
        value //= q
    return precision


def marked_quadratic_ideals():
    precision = 7
    checked = exceptional = 0
    zsym = symbols("z")
    bound_tests = {}
    for p, q in ((5,31),(5,61),(7,43),(11,67),(13,79),(17,103),(23,277),(37,223)):
        modulus = q**precision
        w = lifted_cube_root(q, precision)
        z0 = pow(int(primitive_root(q)), (q-1)//p, q)
        xi = lifted_pth_root(1, z0, p, q, precision)
        phases = [pow(xi,j,modulus) for j in range(p)]
        tangent = 2*zsym**2-zsym+2 if p % 3 == 1 else zsym**2-2*zsym-2
        bound = abs(int(resultant(cyclotomic_poly(p,zsym), tangent, zsym)))
        bound_tests[p] = bound
        for rho, z, e in product((w,pow(w,2,modulus)), phases[1:], (1,2,3)):
            b = (rho + q**e) % modulus
            a = lifted_pth_root((-1-pow(b,p,modulus)) % modulus,
                                rho**2*z % q, p, q, precision)
            ua,ub,uc = b*b+b+1, a*a+a+1, a*a+a*b+b*b
            assert truncated_valuation(ua,q,precision) == e and ub*uc % q
            assert (a+b+1) % q
            gamma = (z-rho*rho)*pow(z-rho,-1,modulus) % modulus
            slope_val = truncated_valuation(ub-gamma*uc,q,precision)
            digit = 2*z*z-z+2 if p % 3 == 1 else z*z-2*z-2
            extra = truncated_valuation(digit,q,precision)
            if extra:
                assert bound % q == 0
                exceptional += 1
            assert slope_val >= e + min(e,extra)
            if e > extra:
                assert slope_val == e+extra
            common_roots = []
            all_rows = [[],[],[]]
            for phase in phases:
                rows = (b-phase*a*a, a-phase*b*b, a*b-phase)
                valuations = [truncated_valuation(value,q,precision) for value in rows]
                if all(valuations[1:]):
                    common_roots.append(phase)
                for group, value in zip(all_rows,valuations):
                    group.append(value)
            assert common_roots == [z]
            assert all(group.count(e) == 1 and sum(group) == e for group in all_rows)
            assert all_rows[0][phases.index(pow(z,-2,modulus))] == e
            checked += 1
    return checked, exceptional, bound_tests


def exponent_prime_and_characters():
    triples = characters = 0
    precision_loss = {}
    for p in (5,7,11,13,17,23,37,59,101):
        for a,b in product(range(p),repeat=2):
            c = -(a+b) % p
            if a == b == c == 0:
                continue
            s2 = a*b+b*c+c*a
            phases = ((b*c-a*a) % p, (c*a-b*b) % p, (a*b-c*c) % p)
            assert all(value == s2 % p for value in phases)
            if s2 % p == 0:
                assert a*b*c % p and p % 3 == 1
            triples += 1
    for p in (11,13,17,37,59,101,1093,3511):
        generator = pow(-2,-1,p)
        order = next(n for n in range(1,p) if pow(generator,n,p) == 1)
        for k in range(p-1):
            t = pow(generator,k,p)
            identical = t == 1
            diagonal = (t+2) % p == 0
            assert identical == (k % order == 0)
            assert diagonal == ((k+1) % order == 0)
            characters += 1
        modulus = p**4
        lift = pow(-2,p**3,modulus)
        assert (pow(lift,p-1,modulus)-1) % modulus == 0
        v = truncated_valuation(lift+2,p,4)
        assert v == truncated_valuation(pow(2,p-1,modulus)-1,p,4)
        precision_loss[p] = v
    return triples, characters, precision_loss


if __name__ == "__main__":
    print("Ramified extensions, simultaneous roots and nonzero minors:", tame_fermat_points())
    for prime in (5, 7, 11, 13):
        print("Projective sublines, permitted points, maximum intersection:",
              prime, QuadraticResidues(prime).subline_intersections())
    print("Noncuspidal rational residues and local determinant exponent:",
          rational_bound_examples())
    print("Elimination and row norm identities:", check_norms_and_elimination())
    print("Affine Fermat reductions and tangent orders:", flexes_over_residue_fields())
    print("Orbit degrees, point counts, form degrees and kernel dimensions:", orbit_equations())
    print("Plane model degrees, term counts and exact pullbacks:", elimination_model())
    print("Marked ideal phases, exceptional tangent instances, resultants:", marked_quadratic_ideals())
    print("Exponent prime, character cases and diagonal precision:", exponent_prime_and_characters())

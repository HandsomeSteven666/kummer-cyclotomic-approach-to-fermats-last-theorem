"""Local tests of the deepest first-case ideal orbit theorem (no FLT inputs)."""

from fractions import Fraction
from itertools import combinations, product
from math import ceil, comb, exp, factorial, gcd, isqrt, lcm, log, prod

from flint import fmpz_mat, nmod_mat, nmod_poly

from verify_first_case_weight_one_zeros import exact_log_moment, primes_up_to
from verify_ordinary_root_ideal_classes import projected_log_of_unit


def window(p, families):
    return (isqrt(1 + 4*((p-4)//families))-1)//2


def slopes(p, y):
    return [y, pow((1-y) % p, -1, p), (1-pow(y, -1, p)) % p]


def local_table(p):
    weights = list(range(3, p-3, 2))
    # The top retained odd weight is p-4.
    assert weights[-1] == p-4
    ys = list(range(2, p))
    left = nmod_mat([[pow(n, k-1, p) for n in range(1, p)] for k in weights], p)
    right = nmod_mat([[pow(y, n, p) for y in ys] for n in range(1, p)], p)
    finite_sums = left * right
    rows = {y: [] for y in ys}
    t = nmod_poly([0, 1], p)
    polynomial = t
    factor = t*(1-t)
    for k in range(2, p-3):
        polynomial = factor*polynomial.derivative()
        if k in weights:
            j = (k-3)//2
            for i, y in enumerate(ys):
                point = -y*pow(1-y, -1, p) % p
                value = int(polynomial(point))
                assert (value*(1-y) + int(finite_sums[j, i])) % p == 0
                rows[y].append(value)
    return weights, rows


def orbit_matrix(p, weights, rows, labels):
    return nmod_mat([[pow(b, k, p)*rows[y][j] % p for y, b in labels]
                     for j, k in enumerate(weights)], p)


def all_small_ranks():
    counts = dict(one=0, two=0, three=0, quadratic=0, residues=0)
    exceptions = []
    for p in primes_up_to(149):
        if p < 11:
            continue
        weights, rows = local_table(p)
        counts["residues"] += len(weights)*len(rows)
        for y in range(2, p-1):
            labels = [(y, b) for b in range(1, window(p, 1)+1)]
            assert orbit_matrix(p, weights, rows, labels).rank() == len(labels)
            counts["one"] += 1
        for y in range(2, p):
            cycle = slopes(p, y)
            orbit = set(cycle) | {pow(a, -1, p) for a in cycle}
            if len(orbit) != 6 or min(orbit) != y:
                continue
            roots = [u for u in orbit if (u*u-u-1) % p == 0]
            if roots:
                u = roots[0]
                low = {u*u % p, pow(u, -2, p)}
                labels = [(a, b) for a in cycle for b in range(1, window(p, 3)+1)
                          if a not in low or b % 2]
                assert len(labels) == 3*window(p, 3) - window(p, 3)//2
                assert orbit_matrix(p, weights, rows, labels).rank() == len(labels)
                counts["quadratic"] += 1
                continue
            for h in (2, 3):
                for selected in combinations(cycle, h):
                    labels = [(a, b) for a in selected for b in range(1, window(p, h)+1)]
                    rank = orbit_matrix(p, weights, rows, labels).rank()
                    if rank < len(labels):
                        exceptions.append((p, y, selected, len(labels), rank))
                        assert pow(2, p-1, p*p) != 1
                    counts["two" if h == 2 else "three"] += 1
    return counts, exceptions


def lifted_examples():
    examples = []
    for p, y, depths in [(13, 3, (0, 1, 2)), (31, 3, (2, 0, 1)),
                         (61, 3, (2, 1, 0)), (97, 3, (0, 2, 1))]:
        precision = max(depths)+1
        modulus = p**precision
        weights, rows = local_table(p)
        cycle = slopes(p, y)
        labels = [(a, b) for a in cycle for b in range(1, window(p, 3)+1)]
        matrix = orbit_matrix(p, weights, rows, labels)
        reduced, rank = matrix.transpose().rref()
        assert rank == len(labels)
        pivots = [next(j for j in range(reduced.ncols()) if reduced[i, j])
                  for i in range(rank)]
        entries = []
        for j in pivots:
            k = weights[j]
            lifted_row = []
            for a, b in labels:
                eta = pow(a, p**(precision-1), modulus)
                polynomial = [1]+[0]*(b-1)+[-eta]
                direct = projected_log_of_unit(p, polynomial, k, precision)
                basic = exact_log_moment(p, eta, precision, k)*pow(2, -1, modulus)
                expected = basic*pow(b, k*p**(precision-1), modulus)
                assert (expected-direct) % modulus == 0
                assert direct % p == int(matrix[j, len(lifted_row)])
                depth = depths[cycle.index(a)]
                lifted_row.append(direct*p**(precision-depth-1) % modulus)
            i = len(entries)
            entries.append(lifted_row + [modulus*int(i == c) for c in range(rank)])
        normal = fmpz_mat(entries).snf()
        orders = sorted(modulus//int(normal[i, i]) for i in range(rank))
        assert orders == sorted(p**(1+depths[cycle.index(a)]) for a, _ in labels)
        examples.append((p, rank, sorted([depths[cycle.index(a)]+1 for a, _ in labels])))
    return examples


def check_small_prime_support():
    count = 0
    # Exact divisibility tests for all possible two-coordinate residues at 2 and 3.
    for q in (2, 3):
        assert all(a*b*(a-b)*(a+b) % q == 0 for a, b in product(range(q), repeat=2))
    for exponent in (1, 3):  # the two possible odd exponents modulo four
        for cycle in product(range(5), repeat=3):
            if sum(pow(a, exponent, 5) for a in cycle) % 5:
                continue
            sides = [a*b*(a-b)*(a+b) % 5 for a, b in combinations(cycle, 2)]
            assert 0 in sides
            if 0 in cycle:
                assert all(value == 0 for value in sides)
            count += 1
    return count


def check_smooth_lattice():
    counts = 0
    largest = None
    for p in [q for q in primes_up_to(149) if q >= 7] + [1093, 3511]:
        for bases in [(2, 3), (2, 3, 5)]:
            quotient_orders = []
            precision = p
            for q in bases:
                order = next(j for j in range(1, p) if pow(q, j, p) == 1)
                quotient_orders.append(order//gcd(2, order))
                power = 1
                while pow(q, p-1, p**(power+1)) == 1:
                    power += 1
                precision = min(precision, power)
            index = lcm(*quotient_orders)
            h = len(bases)
            length = (2**h*factorial(h)*index*prod(log(q) for q in bases) /
                      comb(2*h, h))**(1/h)
            # Floating point only limits a tiny exhaustive search. Its witnesses
            # and the divisibility they certify are checked with integers.
            cap = ceil(exp(length))
            powers = []
            for q in bases:
                values = []
                term = q
                while term <= cap:
                    values.append(term)
                    term *= q
                powers.append([(1, 1)] + [(v, 1) for v in values] + [(1, v) for v in values])
            smallest = None
            for factors in product(*powers):
                numerator = prod(a for a, _ in factors)
                denominator = prod(b for _, b in factors)
                height = max(numerator, denominator)
                if numerator <= denominator or height > cap:
                    continue
                for sign in (1, -1):
                    delta = numerator - sign*denominator
                    if delta % p:
                        continue
                    assert 0 < abs(delta) <= 2*cap and delta % p**precision == 0
                    witness = (height, numerator, denominator, sign)
                    if smallest is None or witness < smallest:
                        smallest = witness
            assert smallest is not None and log(smallest[0]) <= length + 1e-12
            largest = (p, bases, index, smallest)
            counts += 1
    return counts, largest


def irregular_auxiliary_prime_certificate():
    p = 26315271553053477373
    q = 64*p+1
    factors = [2,2,3,7,17,41,59,743,8011,1279877]
    assert prod(factors) == p-1
    assert all(all(r % d != 0 for d in range(2,isqrt(r)+1)) for r in factors)
    for n, generator, divisors in ((p,29,set(factors)), (q,3,{2,p})):
        assert pow(generator,n-1,n) == 1
        assert all(gcd(pow(generator,(n-1)//r,n)-1,n) == 1 for r in divisors)
    bernoulli = [Fraction(1)]
    for k in range(1,37):
        bernoulli.append(-sum(comb(k+1,i)*bernoulli[i] for i in range(k))/(k+1))
    assert bernoulli[36] == Fraction(-p,1919190)
    subgroup = {pow(3,p*i,q) for i in range(64)}
    assert len(subgroup) == 64
    assert all((x+1) % q not in subgroup for x in subgroup)
    assert pow(p,64,q) == 1337181669320227406881
    return p, q, len(subgroup)


if __name__ == "__main__":
    counts, exceptions = all_small_ranks()
    print("Independent residue and orbit checks:", counts)
    print("Deficiencies on unrestricted nonquadratic finite-field parameters:", exceptions)
    print("Exact Smith normal forms, underlying cyclic p-exponents:", lifted_examples())
    print("Support at 2, 3 and the two possible exponent classes at 5:", check_small_prime_support())
    print("Signed multiplicative lattice witnesses:", check_smooth_lattice())
    print("Irregular exponent and certified auxiliary prime:", irregular_auxiliary_prime_certificate())

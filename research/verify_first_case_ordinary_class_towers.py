"""Ordinary ideal representatives, quadratic cutoff ranks, and tower inequalities."""

from math import isqrt

from flint import fmpz_mod_poly_ctx

from verify_first_case_deepest_ideal_orbits import local_table, orbit_matrix, slopes
from verify_first_case_weight_one_zeros import primes_up_to
from verify_ordinary_root_ideal_classes import jacobi_coefficients, projected_log_of_unit


def ordinary_character_changes():
    p, q, mark, k, digits = 37, 149, 16, 5, 3
    modulus = p**digits
    ring = fmpz_mod_poly_ctx(p*modulus)
    z = ring.gen()
    relation = z**p-1
    jacobi = ring(jacobi_coefficients(p, q, mark)[0])
    half_sum = sum(pow(a, -k*p**(digits-1), modulus)
                   for a in range(1, (p+1)//2)) % modulus
    assert half_sum % p == 0 and half_sum % (p*p) != 0

    def coordinate(polynomial):
        return projected_log_of_unit(p, list(map(int, polynomial.coeffs())), k, digits)

    def residue(value):
        return value*pow(half_sum//p, -1, p) % p

    initial = coordinate(jacobi)
    ordinary = residue(initial)
    assert ordinary == 23
    changes = 0
    for a in (1, 2, 5, 11, 17):
        principal = 2+z**a
        theta_principal = ring.one()
        for u in range(1, (p+1)//2):
            theta_principal *= 2+z**(a*pow(u, -1, p) % p)
            theta_principal %= relation
        moved = (jacobi*theta_principal) % relation
        moved_value = coordinate(moved)
        assert (moved_value-initial-half_sum*coordinate(principal)) % modulus == 0
        assert residue(moved_value) == ordinary
        for b in (2, 5, 7, 19):
            # Each geometric sum is a global cyclotomic unit, up to a root
            # of unity in the choice of its real normalization.
            unit = sum((z**i for i in range(b)), ring.zero())
            for phase in (0, 1, 4):
                changed = (moved*unit*z**phase) % relation
                assert coordinate(changed) == moved_value
                changes += 1
    return ordinary, changes


def selected_count(p, quadratic):
    n = 0
    while True:
        b = n+1
        removed = b//2 if quadratic else 0
        degree = 3*b*(b+1)-2*removed*(removed+1)
        if degree > p-4:
            break
        n = b
    return n, 3*n-(n//2 if quadratic else 0)


def quadratic_matrices():
    checks = 0
    examples = []
    for p in primes_up_to(401):
        if p < 11:
            continue
        roots = [a for a in range(2, p) if (a*a-a-1) % p == 0]
        if not roots:
            continue
        u = roots[0]
        cycle = slopes(p, u)
        inverse_pairs = set(cycle) | {pow(a, -1, p) for a in cycle}
        if len(inverse_pairs) != 6:
            continue
        weights, table = local_table(p)
        n, bound = selected_count(p, True)
        low = {u*u % p, pow(u, -2, p)}
        columns = [(a, b) for a in cycle for b in range(1, n+1) if a not in low or b % 2]
        assert len(columns) == bound
        assert 2*sum(b for _, b in columns) <= p-4
        assert orbit_matrix(p, weights, table, columns).rank() == bound
        if n > selected_count(p, False)[0]:
            examples.append((p, n, bound))
        checks += 1
    return checks, examples[-3:]


def tower_checks():
    # Check the six-point lower envelopes at partition endpoints, where the
    # integral rank is constant and both imposed splitting budgets increase.
    endpoints = {500001}
    for n in range(300, 4001):
        v = n//2
        for degree in (3*n*(n+1), 3*n*(n+1)-2*v*(v+1)):
            if degree+3 > 500000:
                endpoints.add(degree+3)
                endpoints.add(degree+4)
    # Binary searches use exact integers for the cutoff at the chosen endpoints.
    def dimension(p, quadratic):
        lo, hi = 0, isqrt(p)+1
        while hi-lo > 1:
            n = (lo+hi)//2
            v = n//2 if quadratic else 0
            if 3*n*(n+1)-2*v*(v+1) <= p-4:
                lo = n
            else:
                hi = n
        return 3*lo-(lo//2 if quadratic else 0)

    for p in endpoints:
        d = min(dimension(p, False), dimension(p, True))
        t, s = isqrt(p)//20, p//20
        g = d-t
        assert (20*d)**2 >= 31**2*p
        assert g*g >= 4*(g+(p-1)//2+t+s)
        cyclotomic_degree = p*(p-1)
        assert (cyclotomic_degree-8)**2 >= 16*(3*p*cyclotomic_degree//2+p+1)
        for shallow in (1, 2, 3):
            prescribed = p+(shallow-1)*cyclotomic_degree
            g = shallow*cyclotomic_degree-cyclotomic_degree//2-1-prescribed
            assert g*g >= 4*(g+p*cyclotomic_degree//2+prescribed)
        # Use doubled integers to include even candidate endpoints.
        for shallow, prescribed in ((2, 0), (3, p)):
            twice_g = (2*shallow-1)*(p-1)-2-2*prescribed
            assert twice_g**2 >= 8*(twice_g+p*(p-1)+2*prescribed)
    return len(endpoints), min(endpoints), max(endpoints)


if __name__ == "__main__":
    print("Ordinary numerator modulo 37 and principal/unit changes:", ordinary_character_changes())
    print("Quadratic orbit full ranks and last improved budgets:", quadratic_matrices())
    print("Tower inequalities at exact integer endpoints:", tower_checks())

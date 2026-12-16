"""Exact Fourier witnesses for the antisymmetric cubic term in the two-prime argument."""

from fractions import Fraction

from flint import fmpz_mod_poly_ctx, fmpz_poly, fmpq_poly
from sympy import primerange, primitive_root

from verify_fermat_common_generator_norms import power_mod, trace_product


def prime_order(value, p):
    if not value:
        raise ValueError("a zero residue does not certify an order")
    order = 0
    while value % p == 0:
        value //= p
        order += 1
    return order


def check_exponent(p):
    period = p-1
    modulus = p**8
    ring = fmpz_mod_poly_ctx(modulus)
    t = fmpz_poly([0, 1])
    linear = fmpz_poly([-p]+[-2*a for a in range(1, p)])
    cubic = linear**3 % (t**p-1)
    square = linear**2 % (t**p-1)
    fourth = square**2 % (t**p-1)
    generator = int(primitive_root(p))
    orbit = [pow(generator, j, p) for j in range(period)]
    teich = pow(generator, p**7, modulus)
    assert pow(teich, period, modulus) == 1 and teich % p == generator

    def transform(poly):
        return ring([int(poly[a]) for a in orbit])

    odd1, odd3, even2 = map(transform, (linear, cubic, square))
    even4 = transform(fourth)
    odd = {}
    odd_orders = {}
    even_orders = {0: 0}
    even = {}
    for k in range(1, period):
        at = pow(teich, k, modulus)
        if k % 2:
            first, third = int(odd1(at)), int(odd3(at))
            odd[k] = (first, third)
            if first:
                odd_orders[k] = k+period*(prime_order(first, p)-1)
        else:
            value = int(even2(at))
            even[k] = (value, int(even4(at)))
            if value:
                even_orders[k] = k+period*(prime_order(value, p)-2)

    # Store the best certified numerator of (p-1)*v for each even residue.
    best = {}
    for k, (first, third) in odd.items():
        for l in range(1, k, 2):
            other_first, other_third = odd[l]
            det = (third*other_first-first*other_third) % modulus
            if not det:
                continue
            weight = (k+l) % period
            order = k+l+period*(prime_order(det, p)-4)
            if weight not in best or order < best[weight]:
                best[weight] = order
    assert set(best) == set(range(0, period, 2))
    assert max(best.values()) < period

    # Independent test of the simpler fourth-order criterion. The denominator
    # of F_k B_l in the two Gauss sums has p-order six.
    quartic_count = 0
    k = p-5
    second, high = even[k]
    for l, (other_second, other_high) in even.items():
        if l == k or even_orders.get(l, period) >= period:
            continue
        det = (high*other_second-second*other_high) % modulus
        order = k+l+period*(prime_order(det, p)-6)
        assert order == even_orders[l]-4
        quartic_count += 1

    # For the bounded-multiplicity three-prime application the cubic and
    # quartic differences must both be nonzero at the same depth.
    if p >= 37:
        for depth in range(4, 18, 2):
            certified = False
            for k, (second, high) in even.items():
                l = (-4*depth-k) % period
                if l not in even or k == l:
                    continue
                other_second, other_high = even[l]
                det = (high*other_second-second*other_high) % modulus
                if det and k+l+period*(prime_order(det, p)-6) < period:
                    certified = True
                    break
            assert certified, (p, depth)

    # Check the two sharper upper bounds at the shallowest depth separately.
    for orders, degree, limit in ((odd_orders, 1, 3), (even_orders, 2, 5)):
        paired = [order+orders[l] for k, order in orders.items()
                  if (l := (-4*degree-k) % period) in orders and (degree == 1 or l)]
        assert degree*(2*period+4)+min(paired) <= limit*period
    return len(best), Fraction(max(best.values()), period), quartic_count


def doubling_kernel():
    t = fmpq_poly([0, 1])
    for p in (7, 11, 37):
        phi = sum(t**a for a in range(p))
        for i in range(1, (p+1)//2):
            def unit(j):
                return (-1-sum(2*a*t**(a*j % p) for a in range(1, p))/p) % phi
            u, doubled = unit(i), unit(2*i)
            kernel = u*doubled*(u*u-doubled*doubled) % phi
            assert (8*u*u*kernel - (3*u**6+u**4-3*u*u-1)) % phi == 0


def nonrational_cubic(p, depth):
    """Compute every leading skew entry as an exact cyclotomic trace."""
    t = fmpz_poly([0, 1])
    modulus = t**p-1
    uniformizer = 2-t-t**(p-1)
    exponent = (depth*p-2*(p-1))//2
    x = power_mod(uniformizer, exponent, modulus)*(1+uniformizer) % modulus
    x_cubed = x**3 % modulus
    units, cubes = [], []
    for i in range(1, (p+1)//2):
        coefficients = [-p]+[0]*(p-1)
        for a in range(1, p):
            coefficients[i*a % p] = -2*a
        unit = fmpz_poly(coefficients)
        units.append(unit)
        cubes.append(unit**3 % modulus)
    orders = []
    for i, (unit, cube) in enumerate(zip(units, cubes)):
        left1, left3 = x_cubed*unit % modulus, x_cubed*cube % modulus
        for b in range(i):
            skew = trace_product(left3, units[b], p)-trace_product(left1, cubes[b], p)
            if skew:
                orders.append(prime_order(skew, p)-4)
    delta = Fraction(2*exponent, p-1)
    assert 3*delta-Fraction(4, p-1) <= min(orders) < 3*delta+1
    return len(units)*(len(units)-1)//2


if __name__ == "__main__":
    results = {p: check_exponent(p) for p in primerange(7, 1000)}
    doubling_kernel()
    trace_pairs = sum(nonrational_cubic(p, n) for p in (7, 11, 37, 59, 67)
                      for n in (4, 6, 8))
    worst_prime = max(results, key=lambda p: results[p][1])
    total = sum(count for count, _, _ in results.values())
    print(f"{len(results)} primes, {total} even character residues covered.")
    print(f"Largest least witnessed order: {results[worst_prime][1]} at p={worst_prime}.")
    print(f"{sum(result[2] for result in results.values())} fourth-order weight checks.")
    print(f"Both shallow-depth witnesses, doubling identity and {trace_pairs} "
          "nonrational cubic trace pairs verified.")

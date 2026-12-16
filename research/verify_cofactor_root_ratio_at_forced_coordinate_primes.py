"""Check the cofactor-root descent, its circular unit, and the fixed integer filter."""

from math import comb

from flint import fmpz_mod_poly_ctx
from sympy import factorint, n_order

from verify_second_case_sixth_order_contact_at_three_and_p import principal_root, valuation
from verify_two_power_cofactors_and_gap_contact import quadratic_bases, tame_lift


def local_fermat(p, q, k, coefficient):
    wild = int(q == p)
    extra = valuation(p-1, q)+int(q == 2) if not wild else 0
    order = k-2 if wild else k+extra
    digits = 2*k+order+8
    a, c = 1, coefficient*q**k
    b = -principal_root(1+c**p, p, q, digits+2)
    bases = quadratic_bases(a, b, c)
    roots = [principal_root(value, p, q, digits) for value in bases]
    A, B, C, D = roots
    gap_order = 2*k-wild
    assert valuation(A-B, q) == valuation(C-D, q) == gap_order
    mod = q**(digits-gap_order)
    relative_gap = ((A-B)//q**gap_order)*pow((C-D)//q**gap_order, -1, mod) % mod
    eta = principal_root(relative_gap, p, q, digits-gap_order-wild)
    assert valuation(eta-1, q) == order
    assert valuation(eta**p-1, q) == order+wild
    assert valuation(bases[0]-bases[1], q) == 2*k
    if not wild:
        for h in (3, 4, p):
            determinant = 2*h*valuation(eta**p-1, q)-2*k*(h-1)
            assert determinant == 2*(k+h*extra)


def cyclotomic_depth(p):
    ctx = fmpz_mod_poly_ctx(p**3)
    X = ctx([0, 1])
    # Minimal polynomial Phi_p(1-X), with X=1-zeta.
    poly = ctx([(-1)**i*comb(p, i+1) for i in range(p)])
    zeta = ctx.one()-X
    powers = [ctx.one()]
    for _ in range(1, p):
        powers.append(powers[-1].mul_mod(zeta, poly))
    one = ctx.one()
    prime_factors = [one-z for z in powers[1:]]

    def product(polys):
        output = one
        for value in polys:
            output = output.mul_mod(value, poly)
        return output

    def depth(value):
        candidates = [i+(p-1)*valuation(int(value[i]), p)
                      for i in range(p-1) if int(value[i])]
        return min(candidates, default=3*(p-1))

    assert product(prime_factors) == ctx(p)
    minus = plus = epsilon = one
    for j in range(1, p):
        # For the input u=1+p, v=1, the nonconstant numerator is exactly p.
        minus_term = one+product(prime_factors[:j-1]+prime_factors[j:])
        inv_plus = sum(((-1)**i)*powers[(i*j) % p] for i in range(p))*pow(2, -1, p**3)
        assert (one+powers[j]).mul_mod(inv_plus, poly) == one
        minus = minus.mul_mod(minus_term.pow_mod(j, poly), poly)
        plus = plus.mul_mod((one+p*inv_plus).pow_mod(j, poly), poly)
        real_unit = powers[(j*((p+1)//2)) % p]+powers[(-j*((p+1)//2)) % p]
        coefficient = -pow(j*j, -1, p) % p
        epsilon = epsilon.mul_mod(real_unit.pow_mod((p-1)*coefficient, poly), poly)
    assert depth(minus-one) == p-2
    assert depth(plus-one) >= p+1
    assert depth(epsilon-one) == 2


def projected_unit(theta, p, r):
    value = 1
    for j in range(1, p):
        t = pow(theta, j*((p+1)//2), r)
        real_unit = (t+pow(t, -1, r)) % r
        exponent = (p-1)*(-pow(j*j, -1, p) % p)
        value = value*pow(real_unit, exponent, r) % r
    return value


def primitive_layers(p, u, v, last):
    assert valuation(u-v, p) == 1
    seen, highlighted = set(), []
    full = u**(2*p**last)-v**(2*p**last)
    for j in range(1, last+1):
        n = p**j
        for plus in (False, True):
            sign = 1 if plus else -1
            factor = ((u**n+sign*v**n)//(u**(n//p)+sign*v**(n//p)))
            if not plus:
                factor //= p
            primes = factorint(factor)
            assert not seen.intersection(primes)
            seen.update(primes)
            assert any(w % p for w in primes.values())
            for r, w in primes.items():
                r, w = int(r), int(w)
                theta = u*pow(v, -1, r) % r
                assert n_order(theta, r) == (2 if plus else 1)*n
                assert valuation(full, r) == w
                if j == 1 and not plus and w % p:
                    if pow(projected_unit(theta, p, r), (r-1)//p, r) != 1:
                        highlighted.append(r)
    assert highlighted
    return len(seen), highlighted


def fixed_integer_checks():
    totals = []
    for p in (59, 67, 71):
        factors = factorint(2**(p-1)-1)
        assert not any((r-1) % p == 0 for r in factors)
        q = min(int(r) for r in factors if r > p)
        for l in (1, 2, 3):
            a, b = 1+q**l, 1-q**l
            c = tame_lift(-a**p-b**p, p, q, -2 % q, 10)
            k = valuation(a+b+c, q)
            assert min(k, 2*l) == factors[q] and k != 2*l
            assert (a**p+b**p+c**p) % q**10 == 0
        totals.append(len(factors))
    return totals


def cross_ratio_orders():
    # F_251 contains roots of unity of orders 2*5^j for j=1,2,3.
    p, r = 5, 251
    counts = [0, 0]
    for beta in range(1, r):
        order = int(n_order(beta, r))
        if order not in (1, p, p**2):
            continue
        for eta in range(1, r):
            if pow(eta, p, r) != pow(beta, p-1, r):
                continue
            eta_order = int(n_order(eta, r))
            if order == p**2:
                assert eta_order == p**3
                counts[1] += 1
            else:
                assert p**2 % eta_order == 0
                counts[0] += 1
    assert counts == [25, 100]
    return counts


def main():
    count = 0
    for p in (59, 61, 71, 109):
        for q in (2, 3, 5, 7, 11, p):
            for k in ((3, 4) if q == p else (1, 2, 4)):
                for coefficient in (1, q+1):
                    local_fermat(p, q, k, coefficient)
                    count += 1
    print(f"local Fermat lifts and radicand valuations: {count}")
    for p in (5, 7, 11, 59, 61):
        cyclotomic_depth(p)
    print("cyclotomic integer rings: exact depth p-2, plus depth >=p+1, projected unit depth 2")
    for p, u, v, last in ((5, 11, 1, 2), (7, 29, 1, 1), (11, 23, 1, 1)):
        count, marked = primitive_layers(p, u, v, last)
        print(f"p={p}: {count} distinct primitive support primes; nonsplit unit primes: {marked}")
    print(f"complete Mersenne factorizations (number of factors): {fixed_integer_checks()}")
    print(f"finite-field cross-ratio order checks (two support cases): {cross_ratio_orders()}")


if __name__ == "__main__":
    main()

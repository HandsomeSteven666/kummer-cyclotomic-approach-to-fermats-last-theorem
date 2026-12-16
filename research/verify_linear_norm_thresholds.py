"""Residue-field checks for the side base changes and the central norm criterion."""

from flint import fmpz, fq_default_ctx, fq_default_poly_ctx

from verify_first_case_weight_one_zeros import order_p
from verify_marked_layer_reciprocity import primitive_root_of_order


def p_order(value, p, one, limit):
    for i in range(limit+1):
        if value == one:
            return i
        value = value**p
    raise AssertionError("Unexpected order")


def side_restrictions():
    tested = nonzero = 0
    for p, t in ((3, 2), (3, 3), (5, 2), (7, 2)):
        primes = [q for q in range(1+2*p**(t+2), 1+150*p**(t+2), 2*p**(t+2))
                  if fmpz(q).is_prime()][:3]
        for q in primes:
            n = order_p(q-1, p)
            base = primitive_root_of_order(q, p**n, p)
            for b in range(t+1):
                h = pow(base, p**b, q)
                unit = pow(h, p, q)
                for k in range(t+1):
                    # Find the actual first residue extension in which a p^k-root exists.
                    degree = next(p**i for i in range(t+1)
                                  if pow(h, (q**(p**i)-1)//p**k, q) == 1)
                    for weight in (1, 2, p, 2*p, p*p):
                        frobenius = pow(unit, weight*((q**degree-1)//p**(t+1)), q)
                        actual = next(i for i in range(t+1) if pow(frobenius, p**i, q) == 1)
                        expected = max(0, t-max(k, b)-order_p(weight, p))
                        assert actual == expected
                        tested += 1
                        nonzero += bool(actual)
    return tested, nonzero


def central_residues():
    tested = nonzero = 0
    example = None
    for p, q in ((3, 19), (3, 109), (3, 163), (5, 101), (5, 251)):
        n = order_p(q-1, p)
        rational_generator = primitive_root_of_order(q, p**n, p)
        for j in (n+1, n+2):
            f = p**(j-n)
            field = fq_default_ctx(q, f, "v")
            one = field.one()
            size = q**f
            root = next(z for a in range(1, q) if field.gen()+a != field.zero()
                        and (z := (field.gen()+a)**((size-1)//p**j))**(p**(j-1)) != one)
            for i in range(1, p):
                phase = root**(i*p**(j-1))
                for u in range(n):
                    b = pow(rational_generator, p**(n-u), q)
                    # Here -b/a is phase. Construct the linear element before simplifying it.
                    a = -field(b)/phase
                    z = (a*root+b)/(one-root)
                    assert (z/b)**((size-1)//p**(j-1)) == one
                    for t in range(1, j):
                        value = z**((size-1)//p**t)
                        for d in (0, 1, 2):
                            actual = p_order(value**(p**d), p, one, t)
                            assert actual == max(0, t+u-j-d)
                            nonzero += bool(actual)
                            tested += 1
                            if actual >= 2 and example is None:
                                example = (p, q, j, t, i, b, d, p**actual)
    assert example is not None
    return tested, nonzero, example


def side_conductor_pairs():
    pairs = inert = orders = 0
    witnesses = {}
    for p, q in ((3, 19), (3, 109), (3, 163), (5, 101), (5, 251), (7, 197),
                 (11, 2663), (37, 202613), (59, 410759)):
        assert fmpz(q).is_prime()
        n = order_p(q-1, p)
        for m in ((n, n+1) if p < 11 else (n,)):
            f = p**(m-n)
            size = q**f
            field = fq_default_ctx(q, f, "v")
            ring = fq_default_poly_ctx(field)
            x, one = ring.gen(), field.one()
            eta = next(v for a in range(q) if field.gen()+a != field.zero()
                       and (v := (field.gen()+a)**((size-1)//p**m))**(p**(m-1)) != one)
            phase = eta**(p**(m-1))
            for side in ('a', 'b'):
                for branch in (1, 2):
                    found = 0
                    for sign in (1, -1):
                        z = eta**(sign*branch)
                        radicand = z-one if side == 'a' else one-one/z
                        relation = x**p-ring([radicand])
                        obstructed = radicand**((size-1)//p) != one
                        assert relation.is_irreducible() == obstructed
                        if not obstructed:
                            continue
                        found += 1
                        linear = x+ring([phase]) if side == 'a' else x-ring([phase])
                        norm = linear.pow_mod((size**p-1)//(size-1), relation)
                        assert norm == ring([z if side == 'a' else -one/z])
                        for t in range(1, m):
                            for d in (0, 1, 2):
                                symbol = linear.pow_mod(((size**p-1)//p**t)*p**d, relation)
                                actual = next(i for i in range(t+1)
                                              if symbol.pow_mod(p**i, relation) == ring.one())
                                assert actual == max(0, t-d)
                                orders += 1
                                if p >= 11 and t == 2 and d == 0 and side == 'a':
                                    witnesses.setdefault(p, (q, str(z), p**actual))
                    assert found
                    pairs += 1
                    inert += found
    return pairs, inert, orders, witnesses


def early_conductor_bound():
    tested = attained = positive = 0
    for p, q in ((3, 109), (3, 163), (3, 487), (5, 251)):
        n = order_p(q-1, p)
        g = primitive_root_of_order(q, p**n, p)
        for m in range(2, n):
            eta = pow(g, p**(n-m), q)
            for a in range(1, q, max(1, q//19)):
                for t in range(1, m):
                    for d in (0, 1):
                        local = []
                        for sign in (-1, 1):
                            norm = pow(a, p, q)*pow(eta, sign, q) % q
                            symbol = pow(norm, ((q-1)//p**t)*p**d, q)
                            local.append(next(l for l in range(t+1) if pow(symbol, p**l, q) == 1))
                        bound = max(0, t-(n-m)-d)
                        assert max(local) >= bound
                        tested += 1
                        positive += bool(bound)
                        attained += max(local) == bound
    return tested, positive, attained


if __name__ == "__main__":
    print("Side tame symbols after residue base change, nonzero:", side_restrictions())
    print("Central symbols, nonzero, (p,q,j,t,phase,b,d,order):", central_residues())
    print("Original conductor pairs, inert branches, local orders:", side_conductor_pairs())
    print("Before stable splitting, positive bounds, attained:", early_conductor_bound())

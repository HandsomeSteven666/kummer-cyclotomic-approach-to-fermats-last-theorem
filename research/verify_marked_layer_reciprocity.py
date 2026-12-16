"""Check the marked reciprocity signs, nonsplit conductor fibres and unit quotients."""

from math import prod
from itertools import product

from flint import fmpz, fmpz_poly, fq_default_ctx


def valuation(n, p):
    assert n
    k = 0
    while n % p == 0:
        n //= p
        k += 1
    return k


def cyclotomic_leading(poly, p, phi):
    coeff = (poly % phi)(fmpz_poly([1, 1]))
    return min(((p-1)*valuation(int(v), p) + i
                for i, v in enumerate(coeff) if v), default=10**6)


def actual_marked_sums():
    # Both examples are anti-units supported over a single prime q=1 mod p^2.
    # They check reciprocity on X=a xi_j+b and do not require a Fermat solution.
    x = fmpz_poly([0, 1])
    rows = []
    for p, q, top in ((3, 19, 4), (5, 101, 2)):
        phi = fmpz_poly([1]*p)
        if p == 3:
            g = 2-3*x
            num, den = g, 2-3*x**2
        else:
            g = fmpz_poly([-2, -1, -1, 2])
            num = (x**3*g(x**2)**4*g(x**4)**2) % phi
            den = (g(x**3)**4*g(x)**2) % phi
        assert phi.resultant(g) == q and q % p**2 == 1
        assert (num*num(x**(p-1))-den*den(x**(p-1))) % phi == 0
        local = next(b for b in range(p)
                     if cyclotomic_leading(num-den*(1+b*(x-1)**p), p, phi) > p)
        assert local
        for j in range(2, top+1):
            z = q**(p**(j-1))
            cofactor = sum(z**i for i in range(p))//p
            factors = [(int(prime), int(w)) for prime, w in fmpz(cofactor).factor()]
            assert prod(ell**w for ell, w in factors) == cofactor
            assert all(fmpz(ell).is_prime() and (ell-1) % p**j == 0
                       for ell, w in factors)
            for inverse in (False, True):
                for t in range(1, j+1):
                    total = 0
                    for ell, w in factors:
                        xi_j = pow(q, -1, ell) if inverse else q % ell
                        xi_t = pow(xi_j, p**(j-t), ell)
                        zeta = pow(xi_t, p**(t-1), ell)
                        h = int(num(zeta)) * pow(int(den(zeta)), -1, ell) % ell
                        symbol = pow(pow(h, p**(t-1), ell), (ell-1)//p**t, ell)
                        total += w*next(i for i in range(p**t)
                                        if pow(xi_t, i, ell) == symbol)
                    assert total % p**t == -local*p**(t-1) % p**t
                    rows.append((p, j, t, inverse, len(factors), total % p**t))
    return rows


def primitive_root_of_order(q, order, p):
    return next(x for a in range(2, q)
                if pow(x := pow(a, (q-1)//order, q), order//p, q) != 1)


def conductor_fibres():
    checks = set()
    for p, q in ((5, 101), (5, 251), (7, 197), (11, 727)):
        for t in range(1, 6):
            power = p**t
            f = p**max(0, t-valuation(q-1, p))
            g = p**(t-1)//f
            in_base = power//f
            xi_f = primitive_root_of_order(q, in_base, p)
            logs = {pow(xi_f, i, q): i for i in range(in_base)}
            for seed in (2, 3, 5):
                if seed >= q:
                    continue
                u = pow(seed, p, q)
                value = pow(u, (q**f-1)//power, q)
                indices = []
                for k in range(g):
                    # Label xi_t -> xi_t^(1+p)^k over a fixed embedding of K.
                    index = f*logs[value]*pow(pow(1+p, k, power), -1, power)
                    indices.append(index % power)
                assert sum(indices) % power == 0
                # The xi_t factor has a constant index for the two conjugate fibres.
                constant = (q**f-1)//power
                positive = [i+constant for i in indices]
                negative = [-i+constant for i in indices]
                assert (sum(positive)-sum(negative)) % power == 0
                checks.add((p, q, t, seed, f))
    return checks


def weights(p, t, antisymmetric=False):
    modulus = p**t
    result = {}
    for v in range(1, p):
        if v not in result:
            teich = pow(v, p**(t-1), modulus)
            c = pow((p-1)*teich, -1, modulus)
            result[v] = c
            if antisymmetric:
                result[p-v] = -c
    return result


def marked_roots(xi, alpha, zeta, lower, roots, ell, p):
    both = []
    for d in (1, -xi):
        ratios = {u: (d+pow(zeta, u, ell)*alpha) *
                  pow(d+pow(zeta, -u, ell)*alpha, -1, ell) % ell
                  for u in range(1, p)}
        if prod(pow(ratios[u], c, ell) for u,c in lower.items()) % ell not in roots:
            return []
        both.append(ratios)
    data = []
    for ratios in both:
        projected = {v: prod(pow(ratios[u*v % p], c, ell) for u,c in lower.items())
                        % ell for v in lower}
        assert all(value in roots for value in projected.values())
        data.append((ratios, {v: roots[value] for v, value in projected.items()}))
    return data


def marked_unit_pairs(p, j, target=3):
    lower = weights(p, 2, True)
    checks, examples, orders = 0, 0, []
    for k in range(2, 240, 2):
        ell = 1+k*p**j
        if not fmpz(ell).is_prime():
            continue
        roots = {pow(x, p, ell): x for x in range(1, ell)}
        gen = primitive_root_of_order(ell, p**j, p)
        for exp in range(1, p**j):
            if exp % p == 0:
                continue
            xi = pow(gen, exp, ell)
            power = (pow(xi, p, ell)-1) % ell
            if power not in roots:
                continue
            alpha = roots[power]
            zeta = pow(xi, p**(j-1), ell)
            for _ in range(p if p >= 13 else 1):
                data = marked_roots(xi, alpha, zeta, lower, roots, ell, p)
                if data:
                    break
                alpha = alpha*zeta % ell
            if len(data) != 2:
                continue
            assert (1+pow(-xi, p, ell)+pow(alpha, p, ell)) % ell == 0
            for t in range(1, j):
                outer = weights(p, t)
                conv = {i: sum(c*w for u,c in lower.items() for v,w in outer.items()
                               if u*v % p == i) for i in lower}
                for ratios, root in data:
                    unit = prod(pow(ratios[i], c, ell) for i,c in conv.items()) % ell
                    h = prod(pow(root[v], w, ell) for v,w in outer.items()) % ell
                    assert unit == pow(h, p, ell)
                    left = pow(unit, (ell-1)//p**(t+1), ell)
                    assert left == pow(h, (ell-1)//p**t, ell)
                    orders.append(next(p**k for k in range(t+1)
                                       if pow(left, p**k, ell) == 1))
                    checks += 1
            examples += 1
            if examples == target:
                return examples, checks, max(orders)
    raise AssertionError((p, j, examples))


def three_support_groups():
    checks = 0
    for p in (3, 5, 7):
        for t in (1, 2, 3):
            modulus = p**t
            for a, b, c in product(range(t+1), repeat=3):
                # Count characters (x,y) trivial on each of the three generators.
                xs = range(0, modulus, p**(t-a))
                ys = range(0, modulus, p**(t-b))
                kernel = sum((x-y) % p**(t-c) == 0 for x in xs for y in ys)
                first, second, _ = sorted((a,b,c))
                assert modulus**2//kernel == p**(2*t-first-second)
                assert max(modulus//p**i for i in (a,b,c)) == p**(t-first)
                checks += 1
    return checks


def central_same_layer_fibres():
    # Use the full residue field of F_t. The p-th root z_q is a single rational
    # residue while zeta and xi_t change with the choice of the prime over q.
    counts = [0, 0, 0]
    for p, q, t in ((3,19,2), (3,19,3), (3,19,4), (5,101,2),
                    (5,101,3), (5,251,3), (7,197,3), (11,727,2)):
        n = p**t
        f = p**max(0, t-valuation(q-1, p))
        field = fq_default_ctx(q, f, "u")
        one = field.one()
        xi = next(root for a in range(1, q) if field.gen()+a != field.zero()
                  and (root := (field.gen()+a)**((q**f-1)//n))**(n//p) != one)
        roots = [xi**i for i in range(n)]
        logs = {str(v): i for i, v in enumerate(roots)}
        for l in (1, 2):
            z_q = roots[l*(n//p)]
            sums = [0]*p
            seen = set()
            for u in range(1, n):
                if u % p == 0 or u in seen:
                    continue
                seen.update(u*pow(q,k,n) % n for k in range(f))
                ratio = (roots[u]-z_q)/(one-roots[u])
                value = logs[str(ratio**((q**f-1)//n))]*pow(u,-1,n)
                sums[u % p] += value
            for u in range(1, p):
                zeta_p = roots[u*(n//p)]
                log_base = logs[str((one-zeta_p)**((q-1)//p))]//(n//p)
                symbol = log_base*pow(u, -1, p) % p
                i_p = l*pow(u,-1,p) % p
                assert (sums[u]+i_p*(n//p)*symbol) % n == 0
                assert (sums[u]-sums[p-u]) % n == 0
                counts[0] += 1
                counts[1] += bool(sums[u] % n)
                counts[2] += f > 1
    return counts


def universal_three_units(p, j):
    # Rank over F_p is detected by an actual minor of residue-symbol rows.
    lower = weights(p, 2, True)
    pivots, witnesses = {}, []
    for k in range(2, 120, 2):
        ell = 1+k*p**j
        if not fmpz(ell).is_prime():
            continue
        roots = {pow(x,p,ell): x for x in range(1,ell)}
        gen = primitive_root_of_order(ell, p**j, p)
        for e in range(1, p**j):
            if e % p == 0:
                continue
            xi = pow(gen,e,ell)
            power = (pow(xi,p,ell)-1) % ell
            if power not in roots:
                continue
            zeta = pow(xi,p**(j-1),ell)
            logs = {pow(zeta,i,ell): i for i in range(p)}
            # Mod p the convolution E_1^2 has the same coefficients as E_1.
            def projected(d, variable):
                return prod(pow((d+pow(zeta,i,ell)*variable) *
                                pow(d+pow(zeta,-i,ell)*variable, -1,ell),
                                c,ell) for i,c in lower.items()) % ell
            v0 = projected(1, -pow(xi,-1,ell))*pow(zeta,-1,ell) % ell
            alpha = roots[power]
            for _ in range(p):
                vals = projected(1,alpha), projected(-xi,alpha), v0
                row = [logs[pow(v,(ell-1)//p,ell)] for v in vals]
                original = tuple(row)
                for i in range(3):
                    if not row[i]:
                        continue
                    if i not in pivots:
                        pivots[i] = [v*pow(row[i],-1,p) % p for v in row]
                        witnesses.append((ell,xi,alpha,original))
                        break
                    row = [(a-row[i]*b) % p for a,b in zip(row,pivots[i])]
                if len(witnesses) == 3:
                    return witnesses
                alpha = alpha*zeta % ell
    raise AssertionError((p,j,pivots))


if __name__ == "__main__":
    rows = actual_marked_sums()
    print("marked number-field sums:", len(rows))
    print("one orientation (p, j, t, prime count, sum):",
          [(p,j,t,n,s) for p,j,t,inverse,n,s in rows if not inverse])
    fibres = conductor_fibres()
    print("conductor fibres, including nonsplit:", len(fibres),
          sum(row[-1] > 1 for row in fibres))
    for p, j, count in ((5,2,3), (5,3,3), (5,4,3), (5,5,3),
                        (7,2,3), (7,3,3), (11,2,3), (11,3,3),
                        (13,2,2), (37,2,3), (59,2,1)):
        print("marked unit pairs (p, j, examples, symbol checks, maximum order):",
              p, j, *marked_unit_pairs(p, j, count), flush=True)
    print("three-support group orders and exponents:", three_support_groups())
    print("central conductor fibres, nonzero before pairing, nonsplit:",
          central_same_layer_fibres())
    for p,j in ((5,2), (5,3), (7,2), (11,2), (37,2), (59,2)):
        print("three independent unit rows (p, j, witness primes):",
              p, j, [row[0] for row in universal_three_units(p,j)], flush=True)

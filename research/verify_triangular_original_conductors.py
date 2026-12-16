"""Compute both triangular symbols from their defining products at conductor cusps."""

from math import prod

from flint import fq_default_ctx, fq_default_poly_ctx

from verify_marked_layer_reciprocity import primitive_root_of_order, valuation
from verify_side_ratio_original_radicals import primitive_in_field


def unit_and_norm(a, b, c, xi, alpha, phase, p, lower):
    one = xi**0
    eta, g = xi**p, (p-1)//2
    d = a**p*eta+b**p
    rows = [[], [], [], []]
    for i in range(p):
        u = phase**i
        for row, value in zip(rows, (a*u*alpha-c, b*u*alpha/xi+c, a*u*xi+b, u*xi-one)):
            assert value
            row.append(value)
    weighted = [prod(v**i for i, v in enumerate(row)) for row in rows]
    raw = weighted[1]*weighted[2]/(weighted[0]*weighted[3])
    basis = eta**((lower-1)//p)
    k = next(i for i in range(p) if basis**i == (eta-one)**((lower-1)//p))
    result = (d/(eta*(one-eta)))**g
    if k == 0:
        result *= d**g/weighted[0]
    if k == 1:
        result *= weighted[1]/(-d/eta)**g
    assert result**lower == result
    return raw, result, k


def conductor(p, q, m):
    n = valuation(q-1, p)
    assert m >= n
    f, lower = p**(m-n), q**(p**(m-n))
    size = lower**p
    field = fq_default_ctx(q, p*f, "w")
    poly = fq_default_poly_ctx(field)
    generator = primitive_in_field(field, p**(m+1), p, size)
    phase = generator**(p**m)
    one, zero = field.one(), field.zero()
    points = ((one, zero, -phase), (zero, one, -phase), (one, -phase, zero))
    # All q-rational coordinate residues are held fixed under the conjugate marking.
    counts = [0, 0, 0, 0]
    counts_by_side = [[False, False] for _ in points]
    seen_k = set()
    for exp in range(1, p**n):
        if exp % p == 0:
            continue
        xi = generator**exp
        eta = xi**p
        phase_at_p = phase**exp
        theta0 = eta**f
        alpha = (poly.gen()**p-poly([eta-one])).roots()[0][0]
        for side, (a, b, c) in enumerate(points):
            full, anti_full = 0, 0
            for shift in range(p):
                av = alpha*phase_at_p**shift
                raw, result, k = unit_and_norm(a, b, c, xi, av, phase_at_p, p, lower)
                other, other_result, ck = unit_and_norm(
                    a, b, c, one/xi, -av/xi, one/phase_at_p, p, lower)
                assert ck == (1-k) % p
                seen_k.add(k)
                assert (theta0-one)**((q-1)//p) == theta0**(k*((q-1)//p))
                assert raw**((size-1)//(lower-1)) == result**p
                assert other**((size-1)//(lower-1)) == other_result**p
                for t in range(1, m):
                    # Take the p^t character of any p-th root through its p-th power.
                    modulus = p**t
                    assert raw**((size-1)//(p*modulus)) == result**((lower-1)//modulus)
                    assert (raw/other)**((size-1)//(p*modulus)) == (
                        result/other_result)**((lower-1)//modulus)
                    if (side == 0 and k != 0) or (side == 1 and k != 1) or side == 2:
                        m0 = max(n, t)
                        f0 = p**(m-m0)
                        theta1 = eta**f0
                        small = (a**(p*f0)/(one-theta1) if side == 0 else
                                 b**(p*f0)/(theta1*(one-theta1)) if side == 1 else
                                 -a**(p*f0)/theta1)
                        low_size = q**(p**(m0-n))
                        assert small**(((p-1)//2)*((low_size-1)//modulus)) == (
                            result**((lower-1)//modulus))
                    counts[0] += 1
                full += result**((lower-1)//p) != one
                anti_full += (result/other_result)**((lower-1)//p) != one
            if side == 2:
                assert full == anti_full == p
            if (side == 0 and k == 0) or (side == 1 and k == 1):
                assert full == p-1
                counts[1] += 1
            if side != 2:
                if k in (0, 1):
                    assert anti_full == p-1
                    counts[2] += 1
                else:
                    assert anti_full == p
                if side == 1 and k == p-1:
                    assert full == 0
                    counts[3] += 1
            counts_by_side[side][0] |= full > 0
            counts_by_side[side][1] |= anti_full > 0
    assert all(x and y for x, y in counts_by_side)
    return counts, seen_k


def early_conductor(p, q, m, max_markings):
    assert valuation(q-1, p) > m
    field = fq_default_ctx(q, p, "w")
    poly = fq_default_poly_ctx(field)
    xvar = poly.gen()
    generator = field(primitive_root_of_order(q, p**(m+1), p))
    zeta = generator**(p**m)
    one, zero = field.one(), field.zero()
    checked = [0, 0]
    tested = 0
    for exp in range(1, p**(m+1)):
        if exp % p == 0:
            continue
        xi = generator**exp
        eta, z = xi**p, zeta**exp
        alpha = (xvar**p-poly([eta-one])).roots()[0][0]
        inert = alpha**q != alpha
        for a,b,c in ((one, zero, -zeta), (zero, one, -zeta), (one,-zeta,zero)):
            for shift in (range(1) if inert else range(p)):
                av = alpha*z**shift
                raw = prod(((b*z**i*av/xi+c)*(a*z**i*xi+b)/
                            ((a*z**i*av-c)*(z**i*xi-one)))**i for i in range(p))
                weighted = (-one/xi)**(p*((p-1)//2))*prod(
                    ((a*z**i*xi+b)/(z**i*xi-one))**i for i in range(p))
                if inert:
                    assert raw**((q**p-1)//(q-1)) == weighted**p
                    for t in range(1,m):
                        assert raw**((q**p-1)//p**(t+1)) == weighted**((q-1)//p**t)
                else:
                    root = (xvar**p-poly([raw])).roots()[0][0]
                    assert root**q == root
                    for t in range(1,m):
                        assert raw**((q-1)//p**(t+1)) == root**((q-1)//p**t)
                checked[int(inert)] += 1
        tested += 1
        if tested >= max_markings:
            break
    assert all(checked)
    return checked


if __name__ == "__main__":
    totals = [0]*4
    for p, q, m in ((5,101,2), (5,101,3), (5,251,3), (7,197,2), (11,727,2)):
        counts, coeffs = conductor(p, q, m)
        print(p, q, m, counts, sorted(coeffs), flush=True)
        totals = [a+b for a,b in zip(totals, counts)]
    print("character comparisons, correcting fibres, paired split fibres,",
          "ordinary W_b fibres without full order:", totals)
    for p,q in ((5,251), (7,1373), (11,2663)):
        print("early conductor, p, q, split and inert branches:",
              p, q, *early_conductor(p, q, 2, 40))

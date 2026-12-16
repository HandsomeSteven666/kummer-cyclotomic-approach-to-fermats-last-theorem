"""Residue tests for the side ratio; exact finite-field checks of both differences."""

from itertools import product
from math import prod

from flint import fmpz, fq_default_ctx, fq_default_poly_ctx

from verify_first_case_weight_one_zeros import order_p
from verify_marked_layer_reciprocity import primitive_root_of_order


def primitive_in_field(field, order, p, size):
    for k in range(1, int(field.characteristic())):
        candidate = field.gen()+k
        if candidate != field.zero():
            root = candidate**((size-1)//order)
            if root**(order//p) != field.one():
                return root
    raise AssertionError("primitive root missing")


def conductor_rows():
    totals = []
    for p, q, m in ((3,19,2), (3,19,3), (3,3907,2), (3,3907,3),
                    (5,101,2), (5,36451,2), (7,197,2)):
        n = order_p(q-1, p)
        f = p**(m-n)
        lower = q**f
        size = lower**p
        field = fq_default_ctx(q, f*p, "v")
        ring = fq_default_poly_ctx(field)
        x = ring.gen()
        generator = primitive_in_field(field, p**(m+1), p, size)
        phase = generator**p**m
        one = field.one()
        rational = primitive_root_of_order(q, p**n, p)
        accepted = sum(pow(1-pow(rational, i, q), (q-1)//p, q) == 1
                       for i in range(1, p**n) if i % p)
        rows = [[], []]
        t = m-1
        modulus = p**t
        reference = generator**((size-1)//modulus)
        logs = {str(reference**i):i for i in range(modulus)}
        for v in range(1, p**n):
            if v % p == 0:
                continue
            xi = generator**v
            eta = xi**p
            for side, radicand in enumerate((eta-one, one-one/eta)):
                inert = radicand**((lower-1)//p) != one
                roots = (x**p-ring([radicand])).roots()
                assert len(roots) == p
                for root, _ in roots:
                    z = -root/phase-one if side == 0 else phase/(root-phase)
                    ratio = -z/xi
                    value = logs[str(z**((size-1)//modulus))]
                    xi_value = v % modulus
                    rows[side].append((value, xi_value))
                    if inert:
                        assert ratio**((size-1)//(lower-1)) == one
                        assert (value-xi_value) % modulus == 0
                    else:
                        assert value % p == 0
        for values in rows:
            for a,b in product(range(modulus), repeat=2):
                zero = all((a*r+b*s) % modulus == 0 for r,s in values)
                assert zero == ((a+b) % modulus == 0 and (not accepted or a == 0))
        totals.append((p,q,m,accepted,sum(map(len,rows))))
    return totals


def difference_equations():
    checked = 0
    for p in (3,5,7):
        for q in range(1+2*p*p, 3500, 2*p*p):
            if not fmpz(q).is_prime():
                continue
            xi = primitive_root_of_order(q, p*p, p)
            eta = pow(xi,p,q)
            powers = {pow(v,p,q):v for v in range(1,q)}
            if (eta-1) % q not in powers:
                continue
            alpha = powers[(eta-1) % q]
            zeta = eta
            for b in range(1,min(35,q)):
                c = powers.get((-1-pow(b,p,q)) % q)
                if not c or (eta+pow(b,p,q)) % q == 0:
                    continue

                def evaluate(xi0, alpha0):
                    z0 = (xi0+b)*pow(1-xi0,-1,q) % q
                    summand = 1
                    value = 1
                    for l in range(1,p):
                        summand = summand*alpha0*(1+b*pow(zeta,l-1,q))*pow(
                            c*(1-xi0*pow(zeta,l,q)), -1, q) % q
                        value += summand
                    return value*z0*pow(xi0,-1,q) % q

                z0 = (xi+b)*pow(1-xi,-1,q) % q
                y = evaluate(xi,alpha)
                assert y
                assert evaluate(xi,alpha*zeta)*(b*alpha+c*xi) % q == y*(c-alpha) % q
                assert evaluate(xi*zeta,alpha)*alpha*z0 % q == y*(b*pow(zeta,-1,q)*alpha+c*xi) % q
                norm_a = prod(evaluate(xi, alpha*pow(zeta,i,q)) for i in range(p)) % q
                norm_b = prod(evaluate(xi*pow(zeta,i,q), alpha) for i in range(p)) % q
                derivative_z = prod(pow((xi*pow(zeta,i,q)+b)*pow(1-xi*pow(zeta,i,q),-1,q),i,q)
                                    for i in range(p)) % q
                derivative_x = prod(pow(alpha*pow(zeta,i,q)-c,i,q) for i in range(p)) % q
                quotient = norm_a*derivative_z*derivative_x*pow(norm_b,-1,q) % q
                d = (eta+pow(b,p,q)) % q
                assert pow(quotient,p,q) == pow(d*d*pow(1-eta,-1,q),p*(p-1)//2,q)
                triangular = central = base_point = 1
                for i in range(1,p):
                    phase = pow(zeta,i,q)
                    side_a = phase*alpha-c
                    side_b = b*phase*alpha*pow(xi,-1,q)+c
                    line = phase*xi+b
                    triangular = triangular*pow(side_b*line*pow(side_a,-1,q),i,q) % q
                    central = central*pow(phase*xi-1,i,q) % q
                    base_point = base_point*pow((phase+b)*pow(phase-1,-1,q),i,q) % q
                half = (p-1)//2
                numerator = (-1)**(p*half)*p*(1+b)*d
                denominator = pow(c,p,q)*pow(xi,half+1,q)*(eta-1)*y
                root = numerator*pow(denominator,-1,q) % q
                assert pow(root,p,q)*base_point*central % q == triangular
                full_norm = 1
                for i,k in product(range(p),repeat=2):
                    x = xi*pow(zeta,i,q) % q
                    w = alpha*pow(zeta,k,q) % q
                    denominator = pow(c,p,q)*pow(x,half+1,q)*(eta-1)*evaluate(x,w)
                    full_norm = full_norm*numerator*pow(denominator,-1,q) % q
                rho_over_eta = d*pow(eta*(1-eta),-1,q) % q
                assert full_norm*pow(base_point,p,q) % q == pow(rho_over_eta,p*half,q)
                checked += 1
    return checked


def triangular_norm_images():
    # Compute integer row-lattice indices, independently of the rank argument.
    from flint import fmpz_mat
    tested = 0
    for p in (3,5,7):
        for depths in ([0]*p, [2,2]+[0]*(p-2), [3,1,3]+[0]*(p-3),
                       [1]*p, [2+(i%3 != 2) for i in range(p)]):
            assert depths.count(max(depths)) >= 2
            e = max(depths)
            for layer in range(e+1):
                exponents = [max(0,v-layer) for v in depths]
                cells = [(i,k) for i,k in product(range(p),repeat=2) if exponents[i]]
                if not cells:
                    continue
                columns = [[int(i==v) for i,k in cells] for v in range(p)]
                columns += [[int(k==v) for i,k in cells] for v in range(p)]
                columns += [[int((i-k)%p==v) for i,k in cells] for v in range(p)]
                for index,(i,k) in enumerate(cells):
                    columns.append([p**exponents[i] if l == index else 0 for l in range(len(cells))])
                raw = fmpz_mat(columns).hnf()
                full = fmpz_mat(columns+[[int(i<k) for i,k in cells]]).hnf()
                # HNF on row generators places its square rank block first.
                raw_index = prod(int(raw[i,i]) for i in range(len(cells)))
                index = prod(int(full[i,i]) for i in range(len(cells)))
                assert raw_index == p*index
                order = p**sum(exponents[i] for i,k in cells)//index
                assert order == p**((2*p-2)*max(exponents)+sum(exponents))
                tested += 1
    return tested


if __name__ == "__main__":
    print("p, q, m, accepted rational marks, checked side branches:", conductor_rows())
    print("Finite Fermat specializations for both differences, explicit triangle root and its full norm:", difference_equations())
    print("HNF orders and triangle indices at all successive levels:", triangular_norm_images())

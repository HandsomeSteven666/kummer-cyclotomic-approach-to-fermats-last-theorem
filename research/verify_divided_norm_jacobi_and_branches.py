"""Local Fermat models, Jacobi ideal orientation and isolated geometric labels."""

from itertools import permutations
from math import comb, factorial, gcd

from flint import fmpz_mod_poly_ctx, fmpz_poly
from sympy import isprime, nthroot_mod
from sympy.ntheory.modular import crt

from verify_divided_norms_and_reciprocity import divided_forms, specialise
from verify_fermat_linear_root_sum import power_root
from verify_fermat_ordinary_coordinate_characters import CyclotomicRing
from verify_six_norms_and_residual_branches import norm_form
from verify_marked_norm_fibers import lift_simple_root


def odd_block(p, h, scale, forms):
    e, m = p-1, (p-1)*h-1
    digits = m+7
    ring = CyclotomicRing(p, p**digits)
    zero = (0,)*p
    c = scale*p**h
    b = -power_root(1+c**p, p, digits)
    y, z = specialise(forms, p, ring.modulus, 1, b, c)
    numerator = ring.mul(ring.monomial(2), ring.mul(y, ring.sigma(z, e)))
    denominator = ring.mul(z, ring.sigma(y, e))
    pi = ring.add(ring.one, ring.monomial(1), -1)
    variable = zero
    for i in range(1, e):
        variable = ring.add(variable, ring.power(pi, i), -pow(i, -1, p))
    predicted = zero
    for j in range(1, e, 2):
        predicted = ring.add(predicted, ring.power(variable, j), 4*pow(factorial(j+1), -1, p))
    delta = ring.add(numerator, denominator, -1)
    error = ring.add(delta, ring.mul(denominator, predicted), -p**m)
    assert ring.pi_valuation(denominator) == 2*(e-1)
    assert ring.pi_valuation(error) >= e*(m+1)+2*(e-1)
    return e//2


def jacobi_principal(p, field_size, logs, root, generator, complement):
    """logs encodes chi(x) in the fixed marking. generator generates the prime."""
    phi = fmpz_poly([1]*p)
    zeta = fmpz_poly([0, 1])
    counts = [0]*p
    for x in range(2, field_size):
        counts[(logs[x]+logs[complement(x)]) % p] += 1
    jacobi = fmpz_poly(counts) % phi

    def sigma(value, k):
        return value(zeta**k) % phi

    ideal_generator = fmpz_poly([1])
    for k in range(1, (p+1)//2):
        ideal_generator = ideal_generator*sigma(generator, pow(k, -1, p)) % phi
    assert abs(generator.resultant(phi)) == field_size
    assert jacobi*sigma(jacobi, p-1) % phi == field_size
    left = jacobi*sigma(ideal_generator, p-1) % phi
    right = sigma(jacobi, p-1)*ideal_generator % phi
    assert any(left == (sign*zeta**k*right) % phi for k in range(p) for sign in (1, -1))
    assert logs[root] % p == ((field_size-1)//p) % p


def jacobi_checks():
    z = fmpz_poly([0, 1])
    for p, d in ((7, 2), (13, 2)):
        q = sum(d**i for i in range(p))
        assert isprime(q)
        table = {pow(d, i, q): i for i in range(p)}
        logs = [None]+[table[pow(x, (q-1)//p, q)] for x in range(1, q)]
        jacobi_principal(p, q, logs, d, d-z, lambda x: (1-x) % q)
    # F_8 = F_2[t]/(t^3+t+1). Tr(t)=0 and t+t^2+t^4 generates the degree-three prime.
    logs, value = [None]*8, 1
    for k in range(7):
        logs[value] = k
        value <<= 1
        if value & 8:
            value ^= 0b1011
    jacobi_principal(7, 8, logs, 2, z+z**2+z**4, lambda x: 1 ^ x)


def separated_roots(p):
    ctx = fmpz_mod_poly_ctx(p)
    x = ctx([0, 1])
    B = ctx([0]+[comb(p, i)//p for i in range(1, p)])
    rational = B.gcd(x.pow_mod(p, B)-x)
    residual = B // B.gcd(rational*rational)
    assert residual.degree() == p-3-2*(rational.degree()-2)
    assert residual.gcd(B.derivative()) == 1
    if residual.degree() == 0:
        return 0
    coords = ((-1-x, x), (x, ctx(0)), (ctx(1), ctx(0)))
    for orientation, (_, middle, outer) in enumerate(permutations(coords)):
        b0, b1 = middle
        for j in range(1, p):
            first = x-j*b0
            second = 1-j*b1+comb(j, 2)*b0-j*j*outer[0]
            gcd = residual.gcd(first).gcd(second)
            assert gcd.degree() == (residual.degree() if (orientation, j) == (0, 1) else 0)
    return residual.degree()


def rational_marks(q, xi, a, b):
    p = 37
    assert isprime(q)
    zeros = []
    for orientation, (av, bv, cv) in enumerate(permutations((a, b, 1))):
        X, Y, Z = av+bv, bv+cv, av+cv
        for j in range(1, p):
            root = pow(xi, j, q)
            alpha, V = (av+root*bv) % q, (Z+root*Y) % q
            assert alpha and V
            val = (alpha*norm_form(X, Y, root, p, q)+pow(2*cv, p-1, q)*V) % q
            if not val:
                zeros.append((orientation, j))
    assert zeros == [(0, 1)]


def congruence_witness():
    p = 37
    rows = ((6883, 1089, 2934, 2611, 25), (21683, 19830, 2591, 12023, 34),
            (32413, 7463, 2198, 3746, 23))
    moduli = [2, p**4]
    omega = lift_simple_root(int(nthroot_mod(1, 3, p, all_roots=True)[1]), 3, 1, p, 4)
    # Pair sums of (1, omega, omega^2) are themselves Teichmuller units.
    wanted = [[0, 1+omega], [1, omega+omega**2], [1, 1+omega**2]]

    def prescribe_pair_sums(coords, q, digits):
        mod = q**digits
        a, b, c = coords
        for residues, pair in zip(wanted, (a+b, b+c, c+a)):
            first = int(nthroot_mod(pair % q, p, q))
            residues.append(lift_simple_root(first, p, pair, q, digits))
        moduli.append(mod)

    for direction, (q, xi, a0, b0, w) in enumerate(rows):
        rational_marks(q, xi, a0, b0)
        chars = {pow(xi, j, q): j for j in range(p)}
        logs = [0]+[chars[pow(x, (q-1)//p, q)] for x in range(1, q)]
        read = sum((logs[x]+logs[(1-x) % q])**3 for x in range(2, q))*pow(6, -1, p) % p
        assert (read*w) % p == 25
        def evaluate(a, digits):
            mod = q**digits
            root = lift_simple_root(xi, p, 1, q, digits)
            b = lift_simple_root(b0, p, -1-pow(a, p, mod), q, digits)
            X, Y, Z = a+b, b+1, a+1
            U = (norm_form(X, Y, root, p, mod)*pow(Z+root*Y, -1, mod)
                 + 2**(p-1)*pow(a+root*b, -1, mod)) % mod
            return U, b
        slope = (evaluate(a0+q, 2)[0]-evaluate(a0, 2)[0])//q % q
        a = a0
        for k in range(1, w+1):
            error = q**w-evaluate(a, k+1)[0]
            assert error % q**k == 0
            a += (error//q**k*pow(slope, -1, q) % q)*q**k
        U, b = evaluate(a, w+1)
        assert U == q**w
        mod = q**(w+1)
        coords = [v*pow(b+1, -1, mod) % mod for v in (a, b, 1)]
        prescribe_pair_sums(coords[direction:]+coords[:direction], q, w+1)

    bad, root = 65713, 12224
    xi = lift_simple_root(root, p, 1, bad, 2)
    prescribe_pair_sums((-xi+bad, 1, bad), bad, 2)
    n, v, u = [int(crt(moduli, residues)[0]) for residues in wanted]
    step = int(crt(moduli, wanted[0])[1])
    while gcd(u, v) > 1:
        u += step
    X, Y, Z = n**p, v**p, u**p
    a, b, c = (X+Z-Y)//2, (X+Y-Z)//2, (Y+Z-X)//2
    assert (a+b, b+c, c+a) == (X, Y, Z) and gcd(gcd(a, b), c) == 1
    for i, (q, root, _, _, w) in enumerate(rows):
        mod = q**(w+1)
        assert sum(pow(x, p, mod) for x in (a, b, c)) % mod == 0
        perm = [x % mod for x in (a, b, c)]
        a0, b0, c0 = perm[-i:]+perm[:-i]
        root = lift_simple_root(root, p, 1, q, w+1)
        alpha = a0+root*b0
        U = (norm_form(a0+b0, b0+c0, root, p, mod)*pow(a0+c0+root*(b0+c0), -1, mod)
             + pow(2*c0, p-1, mod)*pow(alpha, -1, mod)) % mod
        assert U and U % q**w == 0
    assert all((x-y) % p**4 == 0 for x, y in zip((a, b, c), (1, omega, omega**2)))
    assert (a+xi*b) % bad**2 == bad and c % bad**2 == bad
    defect = sum(pow(x, p, bad**2) for x in (a, b, c)) % bad**2
    assert defect % bad == 0 and defect
    return max(abs(x).bit_length() for x in (a, b, c))


if __name__ == "__main__":
    count = 0
    for p in (7, 11, 13, 17):
        forms = divided_forms(p)
        for h in (2, 3, 4):
            for scale in (1, -2):
                count += odd_block(p, h, scale, forms)
    print("Odd projected coefficients in integral Fermat local models:", count)
    jacobi_checks()
    print("Exact Jacobi principal-ideal generators checked at norms 127, 8191 and 8")
    for p in (7, 13, 37, 59):
        print("p and separated simple geometric residues:", p, separated_roots(p))
    rational_marks(6883, 1089, 2934, 2611)
    rational_marks(5107, 2231, 4518, 1960)
    print("One vanishing mark among 216, on both p=37 rational branches")
    print("Primitive Barlow integer witness, maximum coordinate bit length:", congruence_witness())
    p = 16843
    tau = sum(pow(i, (-3*p) % (p*(p-1)), p*p) for i in range(1, (p+1)//2)) % (p*p)
    roots = sum((pow(x, p, p*p)+pow(-1-x, p, p*p)+1) % (p*p) == 0
                for x in range(1, p-1))
    assert isprime(p) and tau == p*2377 and roots == 2
    print("p=16843: tau/p mod p =", tau//p, "and separated residues =", p-3-2*roots)

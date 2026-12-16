"""Check local ramification coefficients and positive-depth Frobenius examples."""

from math import comb, gcd

from flint import fmpz_mod_poly_ctx
from sympy import Poly, QQ, cyclotomic_poly, isprime, symbols
from sympy.ntheory.modular import crt


def jet_series(p):
    # Work in F_p[pi]/pi^(3p-1). In the global field pi^e=t=-lambda/(xi D).
    e = p-1
    R = fmpz_mod_poly_ctx(p)
    X = R.gen()
    mod = X**(3*p-1)
    t = X**e
    D = R([(-1)**k*(comb(p,k+1)//p) for k in range(e)])
    lam = R.zero()
    for _ in range(4):
        lam = -t*(1-lam)*D(lam) % mod
    xi = 1-lam
    rho = X*lam % mod
    inv_xi = xi.inverse_mod(mod)
    V = [R.one()]
    for k in (1, 2):
        geom = sum(inv_xi**i for i in range(k+1))
        V.append((comb(p,k+1)//p)*geom % mod)
    # Solve J^e=V(rho J), J=Z/rho.  Positive terms of degree >=3p vanish.
    J = R.one()
    for _ in range(3):
        Z = rho*J % mod
        f = (pow(J,e,mod)-sum(V[k]*Z**k for k in range(3))) % mod
        fp = (e*pow(J,e-1,mod)-rho*(V[1]+2*V[2]*Z)) % mod
        J = (J - f*fp.inverse_mod(mod)) % mod
    Z = rho*J % mod
    assert (pow(J,e,mod)-sum(V[k]*Z**k for k in range(3))) % mod == 0
    for unit, expected in ((J,(0,-pow(12,-1,p) % p)), (1+2*Z,(-1 % p,None))):
        diff = (X*unit.derivative()*unit.inverse_mod(mod)) % mod
        for power, coeff in zip((p+e,p+2*e), expected):
            if coeff is not None:
                assert int(diff[power]) == (power*coeff) % p

    # D0 profile in the entire etale residue algebra; no choice of factor needed.
    # Test the equation through lambda^2 using a lift alpha for which alpha^e=2.
    cut = X**e-2
    alpha = X
    B = -(1-alpha)*(1-2*alpha)*pow(6,-1,p) % cut
    C = alpha*(1-alpha)*pow(3,-1,p) % cut
    rhs = R.zero()
    # D^{-1}( (1+xi^{-1}) -(binom(p,2)/p)*(1-xi^{-2})*lambda*u
    #                     +(binom(p,3)/p)*(1+xi^{-3})*lambda^2*u^2 )
    small = X**3
    iv = (1-X).inverse_mod(small)
    Di = D.inverse_mod(small)
    for r in (1,2,3):
        coeff = (-Di*(comb(p,r)//p)*((-1)**r-iv**r)*X**(r-1)) % small
        assert int(coeff[1]) == 0
        rhs += int(coeff[2])*alpha**(r-1)
    assert (2*e*B-rhs) % cut == 0
    assert ((1-2*alpha)*C+2*alpha*B) % cut == 0

    # Compute the two side projections through quadratic order in the
    # reciprocal parameter.  Reduce in the lambda basis before comparing.
    cap = X**e
    iv = (1-X).inverse_mod(cap)
    inv2 = pow(2,-1,p)
    for m in range(2,p-2):
        first = R.zero()
        second = R.zero()
        for i in range(1,p):
            weight = -pow(i,-m,p) % p
            term = 1-pow(1-X,i,cap)
            first += weight*term
            second += weight*(term*term % cap)
        assert all(int(first[j]) == int(second[j]) == 0 for j in range(m))
        assert int(first[m]) and int((iv*first)[m]) == int(first[m])
        if m <= p-4:
            linear = (iv-1)*first
            assert int(linear[m+1]) == int(first[m])
            quad = (iv+1)*inv2*linear + 2*first - (iv**2+1)*inv2*second
            assert int(quad[m]) == pow(2,m,p)*int(first[m]) % p
            assert bool(int(second[m])) == (pow(2,m-1,p) != 1)


def check_exception_constants(p, expected):
    """Take the absolute norm of the full integral resultant in each model."""
    x, t = symbols("x t")
    phi = Poly(cyclotomic_poly(p, x), x)
    field = QQ.alg_field_from_poly(phi, alias="z")
    ring = field.poly_ring(t)
    T = ring.gens[0]
    xi = ring(field.unit)
    plus = T**(p-1) + sum(comb(p,k)*(1-xi**k)*T**(p-1-k) for k in range(1,p))
    zero = -((1-T)**p - (xi+T)**p + T**p).exquo(T)
    for label, model in (("plus", plus), ("zero", zero)):
        linear = [T, 1+2*T if label == "plus" else 1-xi-2*T]
        for j in range(1,p):
            w = 1-xi**j
            linear.extend([xi+w*T, 1+(1+xi**j)*T if label == "plus" else 1-w*T])
        value = model.resultant(model.diff(T))**2
        for factor in linear:
            value *= model.resultant(factor)
        absolute_norm = abs(int(phi.resultant(Poly.from_list(value.to_list(), x))))
        assert absolute_norm == expected[label]
        assert absolute_norm.bit_length() <= 6*p**4


def spectral_example(label, sample, p):
    ell,xi,t,_ = sample
    if label == "plus":
        a,b,c = -1-xi*t,1+t,1
    else:
        a,b,c = -xi-t,1-t,t
    irregular_support = {5,32}  # p=37 has the single irregular index 32.
    counts = []
    for pair in (False,True):
        lo = 2 if pair or label == "zero" else 3
        hi = p-4 if pair else p-3
        readings = []
        for m in range(lo,hi+1):
            if m in irregular_support or (label=="zero" and pair and pow(2,m-1,p)==1):
                continue
            unit = 1
            for i in range(1,p):
                z = pow(xi,i,ell)
                value = (a+z*c)*pow(a+c,-1,ell)
                if pair:
                    value *= (b+z*c)*pow(b+c,-1,ell)
                assert value % ell
                unit = unit*pow(value,-pow(i,-m,p)%p,ell) % ell
            readings.append(pow(unit,(ell-1)//p,ell))
        counts.append((len(readings),sum(value!=1 for value in readings)))
    return counts


def check_joint_integer_example():
    p = 5
    # The first modulus also fixes the cusp depth and a 20-digit Fermat congruence.
    moduli, v_residues, w_residues = [5**21, 2], [49, 1], [-25, 0]
    phases = []
    for label, ell, root, seed, depth in (
        ("plus",131,53,62,1), ("minus",271,10,241,2), ("zero",1151,224,669,3)
    ):
        modulus = ell**4
        phase = pow(root,ell**3,modulus)
        def coordinates(y):
            if label == "zero":
                return -phase-y+ell**depth, 1-y, y
            a,b,c = -1-phase*y+ell**depth, 1+y, 1
            return (b,a,c) if label == "minus" else (a,b,c)
        def lift(simple_root, function):
            value = simple_root
            derivative = (function(value+ell)-function(value))//ell % ell
            inverse = pow(derivative,-1,ell)
            for _ in range(3):
                value = (value-inverse*function(value)) % modulus
            assert function(value) % modulus == 0
            return value
        y = lift(seed, lambda u: sum(t**5 for t in coordinates(u)))
        a,b,c = coordinates(y)
        factor = pow(b+c,-1,modulus)
        a,b,c = (t*factor % modulus for t in (a,b,c))
        def fifth_root(target):
            seed_root = next(r for r in range(1,ell) if pow(r,5,ell) == target % ell)
            return lift(seed_root, lambda r: r**5-target)
        moduli.append(modulus)
        v_residues.append(fifth_root(a+c))
        w_residues.append(fifth_root(p*(a+b))*pow(p,-1,modulus) % modulus)
        phases.append((label, ell, pow(phase,-1,modulus) if label=="minus" else phase, depth))
    v, period = map(int, crt(moduli,v_residues))
    w = int(crt(moduli,w_residues)[0])
    while gcd(v,w)>1:
        w += period
    Y,W = v**5,p**4*w**5
    a,b,c = (Y+W-1)//2,(1+W-Y)//2,(1+Y-W)//2
    residual = a**5+b**5+c**5
    assert residual and gcd(a,gcd(b,c)) == 1
    assert b+c == 1 and a+c == v**5 and p*(a+b) == (p*w)**5
    assert c%125 == 0 and c%625 and residual % 5**20 == 0
    for label,ell,phase,depth in phases:
        assert residual%ell**4 == 0
        for j in range(1,5):
            r = pow(phase,j,ell**4)
            for orientation, delta in (("plus",1-r),("minus",r-1),("zero",1+r)):
                line = a+r*b+delta*c
                if j==1 and orientation==label:
                    assert line%ell**depth == 0 and line%ell**(depth+1)
                else:
                    assert line%ell
        if label=="zero":
            projection = 1
            for j in range(1,5):
                value = (a+pow(phase,j,ell)*c)*pow(a+c,-1,ell)
                projection = projection*pow(value,-pow(j,-2,p)%p,ell) % ell
            assert pow(projection,(ell-1)//5,ell) == 1
    print("joint integer example", v, w)


def find_examples(p):
    found = {}
    for n in range(2, 30000, 2):
        ell = 1+n*p*p
        if not isprime(ell):
            continue
        exp = (ell-1)//p
        root = 1
        seed = 1
        while root == 1:
            seed += 1
            root = pow(seed, exp, ell)
        R = fmpz_mod_poly_ctx(ell)
        X = R.gen()
        for k in range(1,p):
            xi = pow(root,k,ell)
            lam = (1-xi) % ell
            if pow(p*lam, exp, ell) != 1:
                continue
            for label in ("plus","zero"):
                if label in found:
                    continue
                if label == "plus":
                    poly = 1+(1+X)**p-(1+xi*X)**p
                else:
                    poly = ((1-X)**p-(xi+X)**p+X**p)//X
                for y, multiplicity in poly.roots():
                    y = int(y)
                    if multiplicity != 1 or not y:
                        continue
                    if label == "plus":
                        a,b,c = -1-xi*y, 1+y, 1
                    else:
                        a,b,c = -xi-y, 1-y, y
                    scale = pow((b+c) % ell,-1,ell)
                    a,b,c = (i*scale % ell for i in (a,b,c))
                    if any(pow(i % ell,exp,ell) != 1 for i in (a+c,p*(a+b))):
                        continue
                    beta = (a+xi*b)*pow(lam,-1,ell) % ell
                    symbol = pow(beta,exp,ell)
                    if symbol == 1:
                        continue
                    assert (pow(a,p,ell)+pow(b,p,ell)+pow(c,p,ell)) % ell == 0
                    target = c if label == "plus" else c*(1+xi)*pow(lam,-1,ell)
                    assert symbol == pow(target % ell,exp,ell)
                    # Construct exact congruences to ell^4 with line difference ell^t.
                    modulus = ell**4
                    root_lift = pow(xi,ell**3,modulus)
                    for depth in (1,2,3):
                        def coordinates(z):
                            if label == "plus":
                                return -1-root_lift*z+ell**depth,1+z,1
                            return -root_lift-z+ell**depth,1-z,z
                        def value(z):
                            return sum(pow(v,p,modulus) for v in coordinates(z)) % modulus
                        z = y
                        # Finite difference recovers derivative modulo ell.
                        derivative = ((value(y+ell)-value(y))//ell) % ell
                        assert derivative
                        for digits in (1,2,3):
                            assert value(z) % ell**digits == 0
                            z -= value(z)*pow(derivative,-1,ell)
                            z %= modulus
                        assert not value(z)
                        a1,b1,c1 = coordinates(z)
                        diff = a1+root_lift*b1+(1+root_lift if label=="zero" else 1-root_lift)*c1
                        assert diff % modulus == ell**depth
                    found[label] = (ell,xi,y,symbol)
                    break
            if len(found) == 2:
                return found
    raise AssertionError("example search bound reached")


if __name__ == "__main__":
    check_joint_integer_example()
    check_exception_constants(5, {
        "plus": 5**35 * 11**20 * 31**10 * 251**2 * 911**2 * 13381**4,
        "zero": 5**32 * 11**20 * 29**8 * 431**4,
    })
    check_exception_constants(7, {
        "plus": 2**132 * 7**77 * 29**36 * 127**18 * 102859**2 * 2865157**2 * 174097897**4,
        "zero": 2**132 * 7**72 * 29**36 * 167**4 * 2857**4 * 3709**8,
    })
    for p in (5,7,11,13,17,19,37,59):
        jet_series(p)
    for p in (5,7,37):
        examples = find_examples(p)
        print(p,examples,flush=True)
        if p == 37:
            for name,sample in examples.items():
                counts = spectral_example(name,sample,p)
                assert counts == {"plus": [(30,30),(30,29)], "zero": [(31,29),(30,30)]}[name]
                print(name,counts)

"""Exact local tests for the third-digit reciprocity at 3 and at common primes."""

from itertools import product
from math import prod

from flint import fq_default_ctx
from sympy import isprime, n_order, primerange, primitive_root


def fermat_digits():
    records = []
    for p,expected in ((11,4),(1006003,708560)):
        assert isprime(p)
        residue = pow(3,p-1,p**3)
        assert residue == 1 + expected*p*p and expected % p
        records.append((p,residue,expected))
    return records


def weight_coefficients(p,d):
    modulus = p**d
    teich = {s:pow(s,p**(d-1),modulus) for s in range(1,p)}
    coeffs = {}
    for s,w in teich.items():
        assert pow(w,p-1,modulus)==1 and w%p==s
        c = pow((p-1)*w,-1,modulus)
        coeffs[s] = c+modulus if c%2 else c
    assert sum(s*c for s,c in coeffs.items())%p==1
    # Check the eigenprojection and its idempotence in the actual group ring.
    for u in range(1,p):
        assert all((coeffs[s*pow(u,-1,p)%p]-teich[u]*coeffs[s])%modulus==0 for s in coeffs)
    for s in coeffs:
        square = sum(coeffs[u]*coeffs[s*pow(u,-1,p)%p] for u in coeffs)
        assert (square-coeffs[s])%modulus==0
    return coeffs


def field_data(p,b):
    assert isprime(b)
    f = int(n_order(b,p))
    field = fq_default_ctx(b,f,"u")
    q = b**f
    # Only the full p-part of the multiplicative order is needed.
    for j in range(q):
        digits = []
        k = j
        for _ in range(f):
            digits.append(k%b)
            k //= b
        # In a nonprime field, start with a generator plus the enumerated element.
        v = field(digits) + (field.gen() if f>1 else field.zero())
        if v != field.zero() and v**((q-1)//p)!=field.one():
            return field,q,v
    raise AssertionError("cyclic multiplicative group contains a p-primary generator")


def finite_reduction(p,d,b):
    coeffs = weight_coefficients(p,d)
    field,q,v = field_data(p,b)
    zeta = v**((q-1)//p)
    records = 0
    # Every embedding of mu_p, including all Frobenius-conjugate representatives.
    for root_index in range(1,p):
        root = zeta**root_index
        for a,beta,h in ((1,0,0),(0,1,2),(1,1,1)):
            value = field.one()
            for t,c in coeffs.items():
                y = (field(a)-root**t*beta)/(field(a)-root**(-t)*beta)
                value *= y**c
            assert value==root**h
            records += 1
    return records


def check_axes(p,d):
    cs = weight_coefficients(p,d)
    count,matched = 0,0
    # Projective normalization of all possible triples with sum zero and first coordinate nonzero.
    for x in range(1,p-1):
        coords = (1,x,(-1-x)%p)
        axes = [(a*a%p,coords[(i+1)%3]*coords[(i+2)%3]%p) for i,a in enumerate(coords)]
        if any(a==beta for a,beta in axes):
            continue
        wild = []
        for a,beta in axes:
            h = -2*beta*pow(a-beta,-1,p)%p
            # In F_p[delta]/delta^2 the quotient is obtained by differentiating
            # its numerator and denominator before the sum of Teichmuller rows.
            first = 0
            for t,c in cs.items():
                num = den = (a-beta)%p
                dnum,dden = -t*beta,t*beta
                first += c*(dnum*den-num*dden)*pow(den,-2,p)
            assert first%p==h
            wild.append(h)
        matches = [i for i,h in enumerate(wild) if h==1]
        assert len(matches)<=1
        assert all((i in matches)==((a+beta)%p==0) for i,(a,beta) in enumerate(axes))
        if pow(5,(p-1)//2,p)==p-1:
            assert not matches
        for divisible in range(3):
            tame = [2 if i==divisible else 0 for i in range(3)]
            assert all(u!=v for u,v in zip(wild,tame))
        # For arbitrary unequal certified depths, at least the median depth remains.
        for depths in ((1,2,4),(2,4,1),(4,1,2)):
            assert max(depth for depth,h in zip(depths,wild) if h!=1)>=2
        count += 1
        matched += bool(matches)
    return count,matched


def prime_embeddings(p,b,custom=None):
    residues = set(range(1,p))
    representatives = []
    order = int(n_order(b,p))
    for t in custom or range(1,p):
        if t not in residues:
            continue
        orbit = {t*pow(b,j,p)%p for j in range(order)}
        assert len(orbit)==order and orbit<=residues
        representatives.append(t)
        residues -= orbit
    assert not residues
    return representatives


def check_symbol(p,d,b,custom=None):
    field,q,v = field_data(p,b)
    n = p**d
    assert (q-1)%(p*n)==0
    root = v**((q-1)//p)
    step = (q-1)//(p*n)
    roots_of_one = v**((q-1)//n)
    reps = prime_embeddings(p,b,custom)
    count = 0
    bad_identification = None
    for delta in range(1,p):
        raw_product = field.one()
        common_exponents = []
        for t in reps:
            local_zeta = root**t
            ref = v**(t*delta*step)
            predicted = delta*step%p
            twists = range(n) if n<=50 else (0,1,n//2,n-1)
            for j in twists:
                y = ref*roots_of_one**j
                assert y**n==local_zeta**delta
                symbol = y**((q-1)//p)
                assert symbol==local_zeta**predicted
                count += 1
            common_exponents.append(next(k for k in range(p) if local_zeta**k==symbol))
            raw_product *= symbol
        total = sum(common_exponents)%p
        assert total==len(reps)*delta*step%p
        assert (total==0)==((q-1)%(p*p*n)==0)
        if custom and delta==1:
            assert total!=0 and raw_product==field.one()
            bad_identification = total
    return count,bad_identification


def common_product(p,d,bases,weights):
    den = p**(d+1)
    mod = den*p
    weighted = 0
    for b,e in zip(bases,weights):
        order = int(n_order(b,p))
        a = pow(b,order,mod)
        assert (a-1)%den==0
        local = ((p-1)//order)*((a-1)//den)
        assert local%p==((pow(b,p-1,mod)-1)//den)%p
        weighted += e*local
    common = prod(b**e for b,e in zip(bases,weights))
    assert ((pow(common,p-1,mod)-1)//den)%p==weighted%p
    return common,weighted%p


def check_sixth_root_auxiliaries():
    count = 0
    for p in primerange(59, 10000):
        ell = 6 * p + 1
        if not isprime(ell):
            continue
        generator = pow(int(primitive_root(ell)), p, ell)
        sixth_roots = {pow(generator, j, ell) for j in range(6)}
        assert len(sixth_roots) == 6
        nontrivial_cube_roots = {u for u in sixth_roots if u != 1 and pow(u, 3, ell) == 1}
        solutions = {(u, v) for u, v in product(sixth_roots, repeat=2) if (1 + u + v) % ell == 0}
        assert solutions == {(u, v) for u in nontrivial_cube_roots for v in nontrivial_cube_roots if u != v}
        assert pow(3, 6, ell) != 1
        count += 1
    return count


if __name__ == "__main__":
    for p,r,k in fermat_digits():
        print(f"p={p}: 3^(p-1) mod p^3 = {r} = 1+{k}p^2")
    axes = [check_axes(p,d) for p in (5,7,11,13,17,19,31,59,61,101) for d in (1,2,3)]
    print("Normalized axis triples and single-exception examples:",tuple(map(sum,zip(*axes))))
    reduction_count = sum(finite_reduction(p,d,b) for p,d,b in
                          ((5,1,3),(5,3,3),(7,2,3),(11,2,3),(13,1,3),(7,2,31)))
    print("Even-lift residue identities checked:",reduction_count)
    local_cases = ((5,1,149),(5,1,499),(5,2,499),(5,2,1249),(5,3,1249),
                   (5,3,18749),(7,1,31),(7,1,67),(7,1,4801),(7,2,6173),
                   (7,2,4801),(11,1,241),(11,2,5323),(7,1,883))
    count = sum(check_symbol(*args)[0] for args in local_cases)
    special_count,exponent = check_symbol(7,1,97,[1,2,4])
    print("Local tame symbols at all primes:",count+special_count)
    print(f"p=7, D=1, b=97: true product zeta^{exponent}, untransported product 1")
    cases = 0
    for p,d,bases in ((7,1,(31,67,97,883)),(5,2,(499,1249)),(5,3,(1249,18749))):
        for weights in product((1,2,p),repeat=len(bases)):
            common_product(p,d,bases,weights)
            cases += 1
    assert common_product(7,1,(31,67),(1,1))==(2077,0)
    print(f"Common-factor congruences checked: {cases+1}; 31*67=2077 gives cancellation mod 343")
    print("Prime pairs p and 6p+1 checked:", check_sixth_root_auxiliaries())

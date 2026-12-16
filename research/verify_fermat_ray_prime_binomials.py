"""Three explicit principal-prime completions with simultaneous local Fermat binomials."""

from math import isqrt
from flint import fmpz_poly, fmpz_mod_poly_ctx
from sympy import nthroot_mod, primitive_root


PHI = fmpz_poly([1]*5)
SOURCES = ((13451,[-10,-4,-8,1]),(138401,[-17,-5,8,0]),(186301,[-20,0,-15,3]))
PAIRS = ((1,2),(0,2),(0,1))


def lift(value, target, modulus):
    while pow(value,5,modulus) != target % modulus:
        value = (value-(pow(value,5,modulus)-target)*pow(5*value**4,-1,modulus)) % modulus
    return value


def interpolate(nodes, values, mod):
    poly = fmpz_poly([])
    for j,n in enumerate(nodes):
        basis = fmpz_poly([1])
        for i,k in enumerate(nodes):
            if i != j:
                basis *= fmpz_poly([-k,1])
        poly += basis * (values[j]*pow(int(basis(n)),-1,mod) % mod)
    return [int(poly[i]) % mod for i in range(4)]


def local_data():
    data = []
    for group,(q,seed) in enumerate(SOURCES):
        mod,work = q**3,q**9
        root = lift(pow(int(primitive_root(q)),(q-1)//5,q),1,work)
        nodes = [pow(root,j,work) for j in range(1,5)]
        assert int(PHI.resultant(fmpz_poly(seed))) == q
        xi = next(n for n in nodes if int(fmpz_poly(seed)(n)) % q == 0)
        coords = [0]*3
        j,k = PAIRS[group]
        coords[group],coords[j],coords[k] = q, -xi*lift(1,1+q**5,work) % work, 1
        assert sum(pow(a,5,work) for a in coords) % work == 0
        for i,(_,poly) in enumerate(SOURCES):
            rhs,roots = [],[]
            j,k = PAIRS[i]
            for n in nodes:
                value = (coords[j]+n*coords[k]) % work
                base = pow(int(fmpz_poly(poly)(n)),5,work)*(1-n if i==2 else 1) % work
                factor = q**5 if base % q == 0 else 1
                assert base % factor == value % factor == 0
                target = value//factor * pow(base//factor,-1,mod) % mod
                r = int(nthroot_mod(target % q,5,q))
                roots.append(lift(r,target,mod))
                rhs.append((value,mod*factor))
            data.append((i,q,nodes,rhs,interpolate(nodes,roots,mod)))
    return data


def excludes_twists(gamma):
    for r in (251,401,601):
        z = pow(int(primitive_root(r)),(r-1)//5,r)
        pairs = []
        for j in (1,2):
            x = pow(z,j,r)
            a,b = int(gamma(x)) % r,int(gamma(pow(x,-1,r))) % r
            if not a*b:
                break
            pairs.append((x,a*pow(b,-1,r) % r))
        if len(pairs) != 2:
            continue
        for sign in (1,-1):
            for k in range(5):
                coords = []
                for x,u in pairs:
                    v = u*sign*pow(x,k,r) % r
                    coords.append(((x-pow(x,-1,r)*v) % r,(v-1) % r))
                (a,b),(c,d) = coords
                if (a*d-b*c) % r == 0:
                    break
            else:
                continue
            break
        else:
            return r
    raise AssertionError("no residue certificate for all twists")


def run():
    data = local_data()
    complete = []
    for i,(old,seed) in enumerate(SOURCES):
        residues = [1,0,0,0]
        period = 25
        for group,q,_,_,coeff in data:
            if group == i:
                mod = q**3
                residues = [x+period*((y-x)*pow(period,-1,mod) % mod) for x,y in zip(residues,coeff)]
                period *= mod
        start = isqrt(isqrt(10**24//old))
        for n in range(start,start+10000):
            pi = fmpz_poly([residues[0]+n*period,*residues[1:]])
            ell = PHI.resultant(pi)
            if ell.is_probable_prime():
                assert ell.is_prime()
                break
        else:
            raise AssertionError("no prime in demonstration interval")
        ell = int(ell)
        ring = fmpz_mod_poly_ctx(ell)
        linear = ring(pi.coeffs()).gcd(ring(PHI.coeffs()))
        assert linear.degree()==1
        mark = -int(linear[0]) % ell
        assert pow(mark,5,ell)==1 and mark != 1 and ell % 25 == 1
        assert all(pow(a,(ell-1)//5,ell)==1 for a in [5,*(1-pow(mark,k,ell) for k in range(1,5))])
        alpha = (pi*fmpz_poly(seed)) % PHI
        gamma = (alpha**5 * (fmpz_poly([1,-1]) if i==2 else 1)) % PHI
        R = old*ell
        assert int(PHI.resultant(gamma)) == (5 if i==2 else 1)*R**5
        a,b = pow(mark,2,ell),pow(mark,-2,ell)
        boundary = (a-mark)*pow(b-mark,-1,ell) % ell
        read = int(gamma(a))*pow(int(gamma(b)),-1,ell) % ell
        assert pow(boundary*pow(read,-1,ell),10,ell) != 1
        for group,_,nodes,targets,_ in data:
            if group == i:
                assert all((int(gamma(x))-v) % m == 0 for x,(v,m) in zip(nodes,targets))
        complete.append(R)
        print(old,"offset",n-start,"new prime digits",len(str(ell)),"all twists excluded at",excludes_twists(gamma))
    assert max(complete)*100 < min(complete)*110
    assert len(set(complete)) == 3
    print("All 36 local binomial values and three exact norms verified.")


if __name__ == "__main__":
    run()

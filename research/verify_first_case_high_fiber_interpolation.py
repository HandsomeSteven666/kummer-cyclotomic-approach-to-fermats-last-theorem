"""Check high-fiber interpolation, the reduction of all twists, and finite level examples."""
from math import comb, prod

from flint import nmod_mat, nmod_poly
from sympy import primerange, primitive_root


def complete_symmetric(values, degree, p):
    coefficients = [1]+[0]*degree
    for value in values:
        for i in range(1,degree+1):
            coefficients[i] = (coefficients[i]+value*coefficients[i-1]) % p
    return coefficients


def verify_interpolation():
    count = 0
    for p in (5,7,11,19,23,31):
        for N in (7,11,13,17):
            if N == p:
                continue
            n = N**4
            for b0 in (1,2):
                for outer in (-2,1):
                    for K in range(2,p-1):
                        bs = [b0+2*i*N for i in range(K)]
                        rows = [complete_symmetric((b-n,b,b+n*outer),K-1,p) for b in bs]
                        determinant = int(nmod_mat(rows,p).det())
                        vandermonde = prod((b-a) % p for i,b in enumerate(bs) for a in bs[:i])
                        assert determinant and determinant == vandermonde*prod(comb(j,2) for j in range(2,K+2)) % p
                        count += 1
    return count


def verify_all_twists():
    checked = 0
    for p in (5,7,11,19):
        for n in (7,11,13,17,23):
            if n == p:
                continue
            for k in range(1,p-1):
                def numerator(s):
                    return sum(a*pow(a,k*p,p*p) for a in range(s,s+n*p,n))
                for s in range(p):
                    difference = numerator(s)-numerator(0)
                    assert difference % p == 0
                    assert (numerator(s+p)-numerator(s)) % (p*p) == 0
                    assert ((numerator(s+n)-numerator(s))//p - n*pow(s,k,p)) % p == 0
                    checked += 1
    return checked


def residues(n, q):
    g = int(primitive_root(n))
    order = n-n//q
    a = 1
    result = []
    for _ in range(order):
        result.append(a)
        a = a*g % n
    assert a == 1 and len(set(result)) == order
    return result


def kernels(n,q,p,with_bins=False):
    ss = residues(n,q)
    y = nmod_poly([0,1],p)
    four = y**len(ss)-1
    for i,sgn in ((0,False),(0,True),(1,False),(1,True)):
        four = four.gcd(nmod_poly([s**i*(-1 if sgn and s%2 else 1) for s in ss],p))
    six = four
    for sgn in (False,True):
        six = six.gcd(nmod_poly([s*s*(-1 if sgn and s%2 else 1) for s in ss],p))
    bins = six
    if with_bins:
        for a in range(2*p):
            bins = bins.gcd(nmod_poly([int(s%(2*p)==a) for s in ss],p))
            if bins.degree() == 0:
                break
    return four,six,bins


def examples():
    found = []
    for p in (5,7,11,19,23,31):
        for q0 in primerange(2*p-1,180):
            q = int(q0)
            if (q-1)%p == 0:
                continue
            f,s,b = kernels(q,q,p,True)
            if not s.degree() or b.degree():
                continue
            high4,high6,_ = kernels(q*q,q,p)
            y = nmod_poly([0,1],p)
            if (y**(q-1)-1) % high4 == 0:
                assert high6.degree() == s.degree()
                found.append((p,q,q*q,high4.degree(),high6.degree(),b.degree()))
                break
    return found


def higher_bernoulli_digits():
    p = 5
    found = []
    for q in (127,157,197):
        four, _, _ = kernels(q*q,q,p)
        _, _, bins = kernels(q,q,p,True)
        y = nmod_poly([0,1],p)
        assert (y**(q-1)-1) % four == 0 and bins.degree() == 1
        root = next(i for i in range(1,p) if bins(i) == 0)
        assert pow(root,(q-1)//2,p) == p-1
        lifted = pow(root,p,p*p)
        ss = residues(q,q)
        b1 = sum(s*pow(lifted,i,p*p) for i,s in enumerate(ss))*pow(q,-1,p*p) % (p*p)
        if q == 127:
            assert sum(s*(-1)**i for i,s in enumerate(ss)) == -5*q
        found.append((q,four.degree(),root,b1))
    assert found == [(127,1,4,20),(157,4,3,20),(197,2,3,5)]
    return found


if __name__ == "__main__":
    print("Unit interpolation determinants:",verify_interpolation())
    print("Twist differences including the last exponent:",verify_all_twists())
    print("p, q, n, four-weight defect, six-weight defect, full-bin defect:")
    actual = examples()
    assert actual == [(5,37,1369,1,1,0),(7,31,961,1,1,0),(11,31,961,3,1,0),
                      (19,37,1369,2,1,0),(31,61,3721,2,1,0)]
    for example in actual:
        print(*example,flush=True)
    print("Fourier lifts at p=5 and B1 modulo 25:",higher_bernoulli_digits())

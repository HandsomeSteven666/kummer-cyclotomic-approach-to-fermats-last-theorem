"""Check the opposite-orientation reciprocity row on exact Eisenstein integers."""

from flint import fmpz


def multiply(x, y):
    a,b = x
    c,d = y
    return a*c-b*d, a*d+b*c-b*d


def power(x, exponent):
    result = (1,0)
    while exponent:
        if exponent % 2:
            result = multiply(result,x)
        x = multiply(x,x)
        exponent //= 2
    return result


def norm(x):
    a,b = x
    return a*a-a*b+b*b


def check_pair(p, x, expected, check_rational_total=False):
    y = (1-x[0],-x[1])
    lhs = tuple(a+b for a,b in zip(power(x,p),power(y,p)))
    q = norm(lhs)
    assert fmpz(q).is_prime()
    rho = -lhs[0]*pow(lhs[1],-1,q) % q
    assert (rho*rho+rho+1) % q == 0
    reduce_element = lambda z: (z[0]+z[1]*rho) % q
    xx,yy = reduce_element(x),reduce_element(y)
    root = -xx*pow(yy,-1,q) % q
    assert root != 1 and pow(root,p,q) == 1
    assert q % p**3 == 1
    discrete_log = {pow(root,s,q):s for s in range(p)}
    score = lambda u: discrete_log[pow(u % q,(q-1)//p,q)]
    assert all(score(u) == 0 for u in (2,3,p,xx,yy))
    assert all(score(1-pow(root,k,q)) == 0 for k in range(1,p))
    assert all(score(1+rho*pow(root,k,q)) == 0 for k in range(p))
    a,c = norm(x),norm(y)
    f = [score(a-c*pow(root,k,q)) for k in range(p)]
    assert f == expected and f[0] == f[1] == 0
    assert all((f[(1+t)%p]-t*f[(1+pow(t,-1,p))%p])%p == 0
               for t in range(1,p))
    if check_rational_total:
        assert score(pow(a,p,q)-pow(c,p,q)) == 0
        assert score((a**p-c**p)//(a-c)) == 0
    return q


if __name__ == "__main__":
    samples = [(5,(1,-1199),[0,0,0,2,1]),
               (7,(1,5293),[0,0,0,0,5,0,4]),
               (11,(1,-5081),[0,0,0,4,10,7,0,2,6,4,0]),
               (13,(1,-18251),[0,0,0,8,1,9,4,2,4,6,9,12,9])]
    for sample in samples:
        check_pair(*sample)
    q = check_pair(11,(1453,-14519),[0,0,4,10,7,6,9,5,6,4,4],True)
    print("five global Eisenstein pairs, including a nonzero row with zero total")
    print(f"p = 11, q = {q}")

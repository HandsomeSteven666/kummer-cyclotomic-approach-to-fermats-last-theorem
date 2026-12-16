"""Finite-field checks for M12--M19, with no assumption of a Fermat point."""
from math import comb, factorial
from flint import fmpq, nmod_mat, nmod_poly


def series(p,t):
    """f_n(t) for 0<=n<p, by the geometric sum."""
    inv = pow(1-t,-1,p)
    a = [pow(t,i,p) for i in range(1,p)]
    f = [inv]
    for _ in range(1,p):
        a = [u*i % p for i,u in enumerate(a,1)]
        f.append(sum(a)*inv % p)
    return f


def jet(p,f,i):
    # Euler differentiation precedes reduction to the p-jet.
    return [f[1+(i+j-1)%(p-1) if i+j else 0]
            *pow(factorial(j)*factorial(i),-1,p)%p for j in range(p)]


def linear_check(p,params):
    # Build the rational PF matrix by evaluation over F_p(z) after clearing
    # the denominators, using a separate polynomial recurrence.
    n = [0,0,0]
    Z = nmod_poly([0,1],p)
    R = {}
    F = {t:series(p,t) for t in params}
    h = min((p-3)//2,5)
    for t in params:
        num = 1+0*Z
        for i in range(2*h+2):
            R[t,i] = num
            num = Z*((1-t*Z)*num.derivative() + (i+1)*t*num)
    for t in params:
        for u in params:
            for i in range(h+1):
                for j in range(h+1):
                    deg = i+j+2
                    D = (1-t*Z)**(i+1)*(1-u*Z)**(j+1)
                    A = R[t,i]*R[u,j]*pow(factorial(i)*factorial(j),-1,p)
                    ids = ([(t,r) for r in range(deg)] if t==u else
                           [(t,r) for r in range(i+1)]+[(u,r) for r in range(j+1)])
                    cols = [R[v,r]*(D//((1-v*Z)**(r+1))) for v,r in ids]
                    mat = nmod_mat([[int(c[b]) for c in cols] for b in range(deg)],p)
                    c = mat.solve(nmod_mat([[int(A[b])] for b in range(deg)],p))
                    if t==u:
                        assert int(c[deg-1,0])*factorial(deg-1)%p==1
                    x,y = jet(p,F[t],i),jet(p,F[u],j)
                    for d in range(2*h-i-j+1):
                        k = p-1-d-i-j
                        actual = sum(x[a]*y[k-a] for a in range(k+1)) % p
                        tail = sum(int(c[b,0])*F[v][k+r] for b,(v,r) in
                                   enumerate(ids) if k+r<=p-1)*pow(factorial(k),-1,p)
                        main = ((-1)**(i+j+1)*F[t][1]*pow(i+j+1,-1,p)
                                if d==0 and t==u else 0)
                        assert (actual-tail-main)%p==0
                        n[0]+=1
                        n[1]+=bool(tail%p)
                        n[2]+=bool(main%p)
    return n


def moment_check(p,params,w):
    m,M = w//2,(w+1)//2
    F = {t:series(p,t) for t in params}
    assert all(not any(f[p-1-w:]) for f in F.values())
    row,col = [],[]
    for a in range(-m,M+1):
        for t in params:
            for h in range(min(M-max(a,0),m+min(a,0))+1):
                i = max(0,-a)+h
                j = max(0,a)+h
                row.append(([0]*(i+a)+jet(p,F[t],i))[:p])
                col.append(([0]*(j-a)+jet(p,F[t],j))[:p][::-1])
    assert len(row)==len(params)*(m+1)*(M+1)
    assert (nmod_mat(row,p)*nmod_mat(col,p).transpose()).rank()==len(row)
    return len(row)


def pascal_check(p,t):
    f = series(p,t)
    g = (p-1)//2
    z = (1+t)*pow(1-t,-1,p)%p
    w = z*z%p
    V = [1]+[2*f[2*d]*pow(z,-1,p)%p for d in range(1,g)]
    lam = (t+pow(t,-1,p))*pow(2,-1,p)%p
    for r in range(p-1):
        a = sum(comb(r,2*d)*v for d,v in enumerate(V))
        b = sum(comb(p-1-2*d,p-1-r)*v for d,v in enumerate(V))
        assert (a-(-1)**r*b)%p==0
        c = (1 if r==0 else lam*V[r//2]) if r%2==0 else f[r]*pow(f[1],-1,p)
        assert (a-c)%p==0
    # Paired moment at order zero.
    assert (sum(V[d]*V[g-d]*pow(factorial(2*d)*factorial(2*g-2*d),-1,p)
                for d in range(1,g))-(1-w)*pow(2*w,-1,p))%p==0
    return p-1


def exceptional():
    # Verify the two whole series identities independently of the argument
    # using Bernoulli numbers.  This p is not in the required small-support range.
    p=16843
    g=(p-1)//2
    assert fmpq.bernoulli(p-3).p%p==0
    inv = [pow(factorial(p-1),-1,p)]
    for i in range(p-1,0,-1):
        inv.append(inv[-1]*i%p)
    inv.reverse()
    c = nmod_poly(inv[::2],p)
    s = nmod_poly(inv[1::2],p)
    q = s.inverse_series_trunc(g)
    assert (s*q).truncate(g)==1
    assert q[0]==1 and not q[g-1] and not (c*q)[g-1]
    return p,sum(bool(q[i]) for i in range(g)),g


def main():
    tot=[0,0,0]
    N=P=0
    for p in [7,11,13,17,23,29,31,37,43,59]:
        params = [2,3,p-1,p-2]
        tot=[u+v for u,v in zip(tot,linear_check(p,params))]
        N+=moment_check(p,params,0)
        for t in range(2,p-1):
            P+=pascal_check(p,t)
    for p in [11,17,59,1093]:
        par=[t for t in range(2,p) if sum(pow(t,k,p)*pow(k,-1,p)
                                          for k in range(1,p))%p==0]
        if par:
            N+=moment_check(p,par,1)
    N+=moment_check(1093,[2,547,1092],2)
    print("PF checks, nonzero tails, nonzero principal terms:",tot)
    print("Checked rank sum:",N,"Pascal rows:",P)
    print("Relaxed system (p, |supp Q|, g):",exceptional())


if __name__=="__main__":
    main()

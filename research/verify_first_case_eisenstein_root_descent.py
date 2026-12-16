"""Check the integer identities of the two Eisenstein descents on primitive inputs."""
from math import gcd


def multiply(x,y):
    a,b=x
    c,d=y
    return a*c-b*d,a*d+b*c-b*d


def power(x,n):
    result=(1,0)
    while n:
        if n&1:
            result=multiply(result,x)
        x=multiply(x,x)
        n//=2
    return result


def norm(x):
    m,n=x
    return m*m-m*n+n*n


def coordinates(x,u):
    m,n=x
    return (n,m-n,-m) if u==0 else (2*m-n,-m-n,2*n-m)


def inverse_coords(s,u):
    a,b,c=(-s[0],-s[2],-s[1]) if u==0 else (-s[2],-s[1],-s[0])
    assert a+b+c==0
    if u==0:
        return b,-a
    # (B-rho*A)/(1-rho) = ((2B+A)+(B-A)rho)/3.
    assert (2*b+a)%3==0 and (b-a)%3==0
    return (2*b+a)//3,(b-a)//3


def main():
    count=0;divisions=0
    for m in range(-14,15):
        for n in range(-14,15):
            g=m,n
            w=norm(g)
            if w<=1 or w%3==0 or gcd(m,n)!=1:
                continue
            for p in (5,7,11,13,17,19,23,29):
                powered=power(g,p)
                for u in (0,1):
                    s=coordinates(g,u)
                    assert sum(s)==0 and (sum(i*i for i in s))//2==3**u*w
                    assert inverse_coords(s,u)==g
                    sequence=coordinates(powered,u)
                    assert inverse_coords(sequence,u)==powered
                    assert norm(powered)==w**p
                    for j,t in enumerate(s):
                        if not t:
                            continue
                        f=sequence[p*j%3]
                        factor,rem=divmod(f,t)
                        assert rem==0 and gcd(abs(t),abs(factor)) in (1,p)
                        assert gcd(abs(t),w)==1
                        divisions+=1
                    count+=1
    print(count,"integral coordinate systems;",divisions,"exact Lucas factorizations")


if __name__=="__main__":
    main()

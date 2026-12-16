"""Check the signed-orbit classification and the integral top-degree sequence."""

from math import factorial

from sympy import primerange


def orbit(t, p):
    return {t, pow(t,-1,p), 1-t, pow(1-t,-1,p), 1-pow(t,-1,p), t*pow(t-1,-1,p)}


def mul(a, b):
    # A pair denotes u+v*phi, with phi^2=phi+1.
    u,v = a
    z,w = b
    return u*z+v*w, u*w+v*z+v*w


def evaluate(coefficients, value):
    total = (0,0)
    for c in reversed(coefficients):
        a,b = mul(total,value)
        total = a+c,b
    return total


def integer_sequences(limit):
    fib, luc = [0,1], [2,1]
    for _ in range(limit):
        fib.append(fib[-1]+fib[-2])
        luc.append(luc[-1]+luc[-2])
    stirling = [1]
    kappa = [0,1]
    for d in range(1,limit+1):
        stirling = [0]+[j*(stirling[j] if j<len(stirling) else 0)+stirling[j-1]
                        for j in range(1,d+1)]
        a = sum(factorial(j-1)*stirling[j]*fib[j] for j in range(1,d+1))
        b = sum(factorial(j-1)*stirling[j]*luc[j] for j in range(1,d+1))
        z = evaluate(kappa,(0,-1))
        w = evaluate(kappa,(-1,1))
        assert (z[0]-w[0],z[1]-w[1])==(a,-2*a)
        assert (z[0]+w[0],z[1]+w[1])==(-b,0)
        assert 0<a<=factorial(d)*3**(d-1)
        derivative = [j*kappa[j] for j in range(1,len(kappa))]
        kappa = [0]+derivative+[0]
        for i,v in enumerate(derivative):
            kappa[i+2] -= v


if __name__=="__main__":
    integer_sequences(75)
    slopes = 0
    for prime in primerange(7,250):
        p = int(prime)
        for t in range(2,p):
            g = {v%p for v in orbit(t,p)}
            signed = -t%p in g
            assert signed == (not ((t*t+1)*(t*t-t-1)*(t*t+t-1))%p)
            if not (t*t-t-1)%p:
                overlap = g & {-v%p for v in g}
                assert len(overlap)==4
                assert {-v%p for v in g}-g == {-t*t%p,-pow(t,-2,p)%p}
            slopes += 1
    print("integral weights:",75,"signed-orbit slope checks:",slopes)

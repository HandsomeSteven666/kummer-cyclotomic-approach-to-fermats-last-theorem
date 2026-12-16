"""Enclosing interval checks for the small roots of X^4-3X^3+5X^2-3X+1."""

from math import gcd

from flint import acb, arb, ctx


def main():
    ctx.prec = 160
    y = acb(3, -arb(3).sqrt())/2
    root = (y-(y*y-4).sqrt())/2
    radius = abs(root)
    assert 0 < root.imag and arb(5806)/10000 < radius < arb(5807)/10000
    assert radius**2/(1-radius**2) < arb(51)/100
    assert (1+radius)/(1-radius**3)-1 < arb(97)/100

    horizon = 24
    short = {2**i*3**j: root**(2**i*3**j-1) for i in range(5) for j in range(3)
             if 2**i*3**j <= horizon}
    missing = sum(radius**(k-1) for k in range(1,horizon+1) if gcd(k,35)==1 and k not in short)
    missing += radius**horizon/(1-radius)
    assert missing < arb(61)/10000
    inverse = {1: acb(1), 2: -root, 3: -root**2, 4: root**2-root**3}
    windows = ((1, radius.sqrt(), 936), (2, radius.sqrt(), 786), (4, arb(1), 994))
    for cutoff, discount, bound in windows:
        residual = {}
        mass = arb(0)
        for d, coefficient in inverse.items():
            if d > cutoff:
                continue
            mass += abs(coefficient)
            for s, value in short.items():
                residual[d*s] = residual.get(d*s, acb(0))+coefficient*value
        boundary = sum(abs(value) for m, value in residual.items() if m>cutoff)
        assert discount*boundary + missing*mass < arb(bound)/1000
        print(f'D={cutoff}: certified error < {bound}/1000')

    at_two = acb(7,45)/acb(7,-45)
    at_three = acb(49,37)/acb(49,-37)
    for missing_prime in (5,7):
        coeff = [acb(0)]*3
        for m in range(1,49):
            exponents = []
            remaining = m
            for p in (2,3,missing_prime):
                exponent = 0
                while remaining % p == 0:
                    exponent += 1
                    remaining //= p
                exponents.append(exponent)
            if remaining == 1:
                i,j,k = exponents
                coeff[k] += root**(m-1)*at_two**i*at_three**j
        assert abs(coeff[0])+abs(coeff[2])+radius**48/(1-radius) < arb(3749)/100000
        assert abs(coeff[1]) > arb(3763)/100000
        print(f'q={missing_prime}: certified strict Rouche inequality')


if __name__ == '__main__':
    main()

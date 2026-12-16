"""Check the local calculations for the simultaneous descent, using integers only."""

from math import comb, isqrt


def v2(n):
    return (n & -n).bit_length() - 1


def integral_term(coefficient, x, degree, denominator, bits):
    """Evaluate coefficient*x**degree/denominator for the integral terms used here."""
    twos = v2(denominator)
    modulus = 1 << bits
    numerator = coefficient * pow(x, degree, modulus << twos)
    assert numerator % (1 << twos) == 0
    return ((numerator >> twos) * pow(denominator >> twos, -1, modulus)) % modulus


def trace_and_pairings(p):
    genus = (p - 1) // 2
    # Columns of log(B_j)/2 in F_2, obtained from the full trace series mod 4.
    columns = []
    for j in range(1, genus + 1):
        column = 0
        for k in range(1, genus + 1):
            total = 0
            # For n>=4 every integral q>2n satisfies q-v2(q)>=3.
            for n in range(4):
                q, remainder = divmod(k + p * n, j)
                if remainder == 0:
                    total += integral_term((-1)**n * comb(2*n, n), 2, q, q, 2)
            assert total % 2 == 0
            column |= ((total // 2) % 2) << (k - 1)
        predicted = 1 << (j - 1)
        if 2*j <= genus:
            predicted |= 1 << (2*j - 1)
        assert column == predicted
        columns.append(column)

    def symbols(n):
        # Reduce the Hilbert-symbol indices by the norm recurrences of Lemma 7.5.
        first, second = n, n
        while first != 1:
            first = (first + first % 2) // 2
        while second not in (1, 3):
            second = (second + 3 * (second % 2)) // 2
        return first | ((second == 3) << 1)

    values = []
    for index in (1, 2, genus):
        target = 1 << (index - 1)
        symbol = 0
        for j, column in enumerate(columns, start=1):
            if target & (1 << (j - 1)):
                target ^= column
                symbol ^= symbols(p - 2*j)
        assert target == 0
        values.append(symbol)
    image = {0}
    for value in values:
        image |= {old ^ value for old in image}
    return len(image).bit_length() - 1


def check_disks(p, h, odd_part):
    # A genuine local Fermat solution to the working precision, with a=1.
    bits = 2*h + 8
    # Extra precision covers the divisions in the integrated series.
    work_bits = max(bits + 20, p*h + 12)
    modulus = 1 << work_bits
    c = (1 << h) * odd_part
    b = -pow(1 + pow(c, p, modulus), pow(p, -1, 1 << (work_bits-2)), modulus)
    assert (1 + pow(b, p, modulus) + pow(c, p, modulus)) % modulus == 0
    x1, x2 = (-c * pow(b, -2, modulus)) % modulus, (-b*c) % modulus
    # Square root of -b, with the root chosen to be 1 mod 4.
    root = 1
    for level in range(3, bits + 7):
        if ((root*root + b) >> level) & 1:
            root += 1 << (level - 1)
    assert (root*root + b) % (1 << (bits + 7)) == 0
    w = c * pow(root, -1, 1 << (bits + 7))
    infinity, near, summed = [], [], []
    for k in range(1, (p - 1)//2 + 1):
        left = right = far = 0
        n = 0
        while True:
            degree = k + p*n
            far_degree = p - 2*k + 2*p*n
            # Monotone lower bounds for the valuations of this and later terms.
            if (h*degree - (degree.bit_length()-1) >= bits
                    and h*far_degree - 4*n >= bits):
                break
            coeff = (-1)**n * comb(2*n, n)
            left += integral_term(coeff, x1, degree, degree, bits)
            right += integral_term(coeff, x2, degree, degree, bits)
            far -= integral_term(coeff, w, far_degree, (16**n)*far_degree, bits)
            n += 1
        assert far % (1 << h) == 0
        infinity.append((far >> h) & 1)
        if h >= 2:
            assert left % (1 << h) == (left+right) % (1 << (2*h)) == 0
            near.append((left >> h) & 1)
            summed.append(((left+right) >> (2*h)) & 1)
    assert infinity == [0]*(len(infinity)-1) + [1]
    if h >= 2:
        assert near == [1] + [0]*(len(near)-1)
        assert summed == [0, 1] + [0]*(len(summed)-2)


def obstruction(p):
    m = p.bit_length() - 1
    d = 1 + int(p % 3 == 2 or (m//2) % 2 == 1)
    epsilon = int(pow(2, p-1, p*p) == 1)
    return d, d-epsilon, (p-1)*(d-epsilon)


if __name__ == "__main__":
    primes = [p for p in range(11, 201) if all(p % t for t in range(2, isqrt(p)+1))]
    for p in primes:
        assert trace_and_pairings(p) == obstruction(p)[0]
        for h in (1, 2, 3, 5):
            for odd_part in (1, 3, -5):
                check_disks(p, h, odd_part)
        assert (2*(p-1)-2)**2 > 4*(1 + p*(p-1)//2)
        generators = 2 * (p - 1)
        relation_excess = p*(p-1)//2 + 2*p - 1
        assert generators**2 > 4*(generators + relation_excess)
    for p, expected in {37: (1, 1, 36), 59: (2, 2, 116), 67: (2, 2, 132),
                        1093: (2, 1, 1092), 3511: (2, 1, 3510)}.items():
        assert obstruction(p) == expected
        print(p, *expected)
    print(f"Checked {len(primes)} trace matrices and {12*len(primes)} local triples.")

"""Finite certificate for the rank-six bicyclic split class group lower bounds.

Fold the odd head labels at the midpoint of Z/e, and mark both endpoints.
Compress each gap of length >42 to 43 or 44 of the same parity. Reflection
on the other half gives an even circle retaining all the signed distances
of absolute value at most 42, and all parities. At least one original gap
is >42 since e>2**31-1; there are at most three gaps in the half circle.
Every comparison below has the form b-a=c mod e, |c|<=41, for original
labels a,b in {0, +/-d, +/-t}. The bound therefore transfers back unchanged.
"""

from itertools import combinations


DISTANCE = 42
MIXED_WEIGHT = 20
LOW_NEGATIVE_ODDS = (1, 3, 5, 7, 9, 11, 13, 21, 23)


def represents_long_circle(e, *heads, modulus=2):
    half = e // 2
    marks = sorted({0, half, *(min(t, e-t) for t in heads)})
    largest_gap = max(b-a for a, b in zip(marks, marks[1:]))
    return DISTANCE < largest_gap <= DISTANCE + modulus


def split_bound(e, ranks):
    def units(j):
        residue = j % e
        return ranks.get(residue, 0) + (residue % 2 == 0) + (residue == 1)

    def cyclic(i):
        result = 0
        for t, multiplicity in ranks.items():
            count = multiplicity
            result += 2 * count
            for m in range(2, 9):
                if i == 3 and m == 2:
                    loss = int(t == e-6)
                elif i == 3 and m == 3:
                    loss = int(t == e-8)
                else:
                    loss = units(t+i*m)
                count = max(0, count-loss)
                result += count
                if not count:
                    break
        return result

    mixed = 0
    for t, count in ranks.items():
        known = {(0, 0), (1, 0), (0, 1)}
        for a, b in ((2, 0), (3, 0), (1, 1), (2, 1)):
            if t + 3*a + 5*b < e:
                known.add((a, b))
        for a in range(1, (MIXED_WEIGHT - 5)//3 + 1):
            for b in range(1, (MIXED_WEIGHT - 3*a)//5 + 1):
                loss = sum(units(t + 3*i + 5*j)
                           for i in range(a+1) for j in range(b+1)
                           if (i, j) not in known)
                mixed += max(0, count-loss)
    return cyclic(3) + cyclic(5) - 6 + mixed


def spectra(e):
    heads = set(range(7, e, 2)).difference(e-i for i in LOW_NEGATIVE_ODDS)
    for d in sorted(heads):
        u = (1-d) % e
        if not represents_long_circle(e, d):
            continue
        yield "C", {d: 3, u: 3}
        opp = e-d
        if opp != d and opp in heads:
            yield "A", {d: 3, opp: 1, u: 2}
            yield "D", {d: 2, opp: 1, u: 2, (1+d) % e: 1}
    for d, t in combinations(sorted(heads), 2):
        if represents_long_circle(e, d, t):
            yield "B", {d: 2, t: 2, (1-d) % e: 1, (1-t) % e: 1}


def main():
    minima = {}
    examples = {}
    cases = dict.fromkeys("ABCD", 0)
    for half in range(DISTANCE + 1, 3*(DISTANCE + 2) + 1):
        for family, ranks in spectra(2*half):
            assert sum(ranks.values()) == 6
            cases[family] += 1
            bound = split_bound(2*half, ranks)
            if family not in minima or bound < minima[family]:
                minima[family] = bound
                examples[family] = (2*half, ranks)
    for family in "ABCD":
        print(f"{family}: {cases[family]} representatives, minimum "
              f"{minima[family]}, attained in the model at {examples[family]}")
    assert cases == {"A": 136, "B": 9120, "C": 149, "D": 136}
    assert minima == {"A": 64, "B": 56, "C": 75, "D": 58}

    # In the cubic branch both the circumference and the chosen head
    # have prescribed residues modulo three. Preserve gaps modulo six.
    cubic = {"A": [], "D": []}
    collision_bounds = {}
    for half in range(DISTANCE + 1, 2*(DISTANCE + 6) + 1):
        e = 2*half
        if e % 3:
            continue
        heads = set(range(7, e, 2)).difference(e-i for i in LOW_NEGATIVE_ODDS)
        for d in sorted(heads):
            opp = e-d
            if d % 3 != 1 or opp == d or opp not in heads:
                continue
            if not represents_long_circle(e, d, modulus=6):
                continue
            u = (1-d) % e
            collision = (2*d + 10) % e == 0, (2*d - 14) % e == 0
            for family, ranks in (("A", {d: 3, opp: 1, u: 2}),
                                  ("D", {d: 2, opp: 1, u: 2, (1+d) % e: 1})):
                value = split_bound(e, ranks)
                cubic[family].append(value)
                key = family, collision
                collision_bounds[key] = min(collision_bounds.get(key, value), value)
    cubic_results = {key: (len(values), min(values)) for key, values in cubic.items()}
    print("Cubic branch (representatives, minimum):", cubic_results)
    assert cubic_results == {"A": (48, 72), "D": (48, 59)}
    for family, expected in (("A", [72, 79, 76]), ("D", [59, 61, 62])):
        conditions = [(True, False), (False, True), (False, False)]
        assert [collision_bounds[family, flags] for flags in conditions] == expected


if __name__ == "__main__":
    main()

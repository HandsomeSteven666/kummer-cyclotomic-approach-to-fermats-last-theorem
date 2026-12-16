"""Rebuild the head and two mixed Pollaczek minor resultants for 129 and 130."""

from argparse import ArgumentParser
from math import gcd, prod
from time import monotonic

from flint import ctx

from verify_common_factors_of_the_two_pollaczek_minors import exponent_blocks, polynomial_determinant
from verify_first_case_pollaczek_large_prime_denominators import independent_determinant
from verify_first_case_prime_pollaczek_rows_above_99 import stripped


PREVIOUS_BOUND = 122204863959751338448016688817314
DATA = {
    129: ((1743, 1766, 1839), (449080, 462591), {
        2: 58, 3: 10, 5: 4, 7: 16, 13: 10, 19: 16, 29: 20, 31: 2,
        43: 3, 211: 8, 463: 4, 883: 4, 967: 2, 1051: 2, 1093: 2,
        1933: 2, 3067: 2, 3319: 2, 4621: 2, 125287: 2, 257713: 2,
        368089: 2, 57835331: 2, 122620009: 2, 416532733: 2, 875143837: 2,
    }),
    130: ((1252, 1317, 1317), (181922, 182741), {
        2: 884, 3: 40, 5: 18, 7: 67, 13: 29, 17: 4, 19: 3, 29: 3,
        37: 4, 41: 2, 43: 2, 61: 1, 73: 1, 97: 1, 107: 4, 109: 2,
        421: 1, 433: 1, 769: 1, 8713: 1, 99817: 1, 25009393: 1,
        32088349: 1,
    }),
}


def check(n, degrees, bits, common):
    expected_degrees, expected_bits, factors = DATA[n]
    assert tuple(degrees) == expected_degrees and tuple(bits) == expected_bits
    assert all(1 < b <= PREVIOUS_BOUND and e > 0 for b, e in factors.items())
    assert prod(b**e for b, e in factors.items()) == common


def calculate(n, independent=False, crt_jobs=0, matrix_jobs=0):
    start = monotonic()
    head, tail = exponent_blocks(n)
    if independent:
        units = [j for j in range(1, n) if gcd(n, j) == 1]
        for offset, block in ((0, head), (n, tail)):
            for b, row in zip(units, block):
                m = b+offset
                by_residue = {n*a % m: a for a in range(1, m+1)}
                candidates = [by_residue[j % m] for j in units]
                least = min(candidates)
                assert row == [a-least for a in candidates]
    determinant = independent_determinant if independent else polynomial_determinant
    if matrix_jobs:
        from functools import partial
        from pollaczek_polynomial_determinant_crt import polynomial_determinant_crt
        determinant = partial(polynomial_determinant_crt, jobs=matrix_jobs)
    original = stripped(head, 125, determinant)
    degrees, bits, common = [original.degree()], [], 0
    print(n, "head", original.degree(), "seconds", round(monotonic()-start, 1), flush=True)
    for row in (0, -1):
        changed = head.copy()
        changed[row] = tail[row]
        mixed = stripped(changed, 125, determinant)
        degrees.append(mixed.degree())
        print(n, "row", row, "degree", mixed.degree(), "seconds", round(monotonic()-start, 1), flush=True)
        if crt_jobs:
            from pollaczek_trace_resultant_crt import exact_trace_resultant, resultant_bits_bound
            print(n, "certified CRT bound bits", resultant_bits_bound(original, mixed), flush=True)
            value = abs(exact_trace_resultant(original, mixed, crt_jobs))
        else:
            value = abs(int(original.resultant(mixed)))
        assert value
        common = gcd(common, value)
        bits.append(value.bit_length())
        print(n, "resultant bits", bits[-1], "seconds", round(monotonic()-start, 1), flush=True)
    print(n, "degrees", degrees, "bits", bits, "gcd", common, flush=True)
    return degrees, bits, common


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int, choices=(129, 130))
    parser.add_argument("--independent", action="store_true",
                        help="use the negative-radix determinant with reversed rows and columns")
    parser.add_argument("--crt-jobs", type=int, default=0,
                        help="compute the exact resultants by independent reciprocal CRT")
    parser.add_argument("--matrix-jobs", type=int, default=0,
                        help="reconstruct the determinants by modular polynomial matrices")
    args = parser.parse_args()
    ctx.threads = 3
    check(args.n, *calculate(args.n, args.independent, args.crt_jobs, args.matrix_jobs))

"""Reconstruct the two integer resultants and remove certified small factors."""

from argparse import ArgumentParser
import json
from math import gcd
from pathlib import Path

from verify_common_factors_of_the_two_pollaczek_minors import exponent_blocks
from verify_first_case_prime_pollaczek_rows_above_99 import stripped
from verify_first_case_pollaczek_large_prime_denominators import certify_prime


PREVIOUS_BOUND = 23508619214686598823745906014
DATA = Path(__file__).with_name("first_case_composite_denominators_above_111.json")
LATER = {int(n): spec for n, spec in json.loads(DATA.read_text(encoding="utf8")).items()}

# Divisors used for stripping do not have to be prime. A remaining cofactor
# below the preceding unconditional exponent bound is also a valid certificate.
SUPPORT = {
    100: (5,7,11,31,41,71,101,131,401,601,641,1951,2161,76421,21864341,34732500521,16914524481121),
    102: (2,3,5,11,13,31,41,53,61,73,97,173,193,229,241,2089,3457,15601,7712737,13004081,48741313),
    104: (2,3,5,7,13,17,19,37,61,67,73,97,109,181,409,661,733,769,5101,273193,413653,481501,804577,39272581),
    105: (2,3,5,7,13,31,37,61,73,97,193,598261),
    106: (2,3,7,13,37,53,173,1093,2731,3251,4889,8191,32579,85411,96331,379549,641949283,
          19684564069,428517686397709897,114387149207475844082136209),
    108: (7,13,19,29,31,37,73,79,109,127,199,271,307,577,1279,2593,24697,1914247,3671929,
          117132157,157470427,63112572037),
    110: (2,3,5,7,11,17,23,31,41,61,73,101,139,181,211,421,1381,3181,3761,5581,15641,
          16061,42278941,116737503721),
    111: (2,3,5,7,11,13,19,37,43,73,109,523,577,757,11113,17209,111637,561529,682777,47636569),
}


def check_support(n, common):
    divisors = SUPPORT[n] if n in SUPPORT else map(int, LATER[n]["divisors"])
    for divisor in divisors:
        assert divisor > 1 and common % divisor == 0
        if divisor > PREVIOUS_BOUND:
            certify_prime(divisor)
            assert pow(2, divisor-1, divisor**2) != 1
        while common % divisor == 0:
            common //= divisor
    assert 0 < common <= PREVIOUS_BOUND
    return common


def verify(n):
    head, tail = exponent_blocks(n)
    cutoff = 55 if n <= 111 else 125
    first = stripped(head, cutoff)
    degrees, bits, common = [first.degree()], [], 0
    for position in (0, -1):
        rows = head.copy()
        rows[position] = tail[position]
        mixed = stripped(rows, cutoff)
        value = abs(int(first.resultant(mixed)))
        assert value
        bits.append(value.bit_length())
        degrees.append(mixed.degree())
        common = gcd(common, value)
    size = common.bit_length()
    if n in LATER:
        assert common == int(LATER[n]["gcd"])
    common = check_support(n, common)
    print(n, "degrees", degrees, "resultant bits", bits, "gcd bits", size,
          "final cofactor", common, flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("n", nargs="*", type=int)
    parser.add_argument("--support-only", action="store_true", help="check the saved gcds for n > 111")
    args = parser.parse_args()
    for n in args.n or sorted(LATER if args.support_only else SUPPORT.keys() | LATER.keys()):
        if args.support_only:
            print(n, "saved gcd and allowed cofactor", check_support(n, int(LATER[n]["gcd"])))
        else:
            verify(n)

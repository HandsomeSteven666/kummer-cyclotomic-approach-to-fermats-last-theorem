"""Check the translation recurrence and the multivariate gap inequality."""

import hashlib
import json
from collections import Counter
from math import comb
from pathlib import Path

from sympy import primerange

from finite_field_cup_row_checks import rank


ROOT = Path(__file__).resolve().parent


def zero_runs(rows, p):
    start = None
    for j in range(1, p):
        if j <= p-2 and all(row[j] == 0 for row in rows):
            if start is None:
                start = j
        elif start is not None:
            yield start, j-1
            start = None


def check_gaps(rows, p, binomial, counts):
    q = len(rows)
    for a, b in zero_runs(rows, p):
        support = [j for j in range(b+1, p-1) if any(row[j] for row in rows)]
        expected_rank = b-a+1
        matrix = [[binomial[n][j] for n in support] for j in range(a, b+1)]
        assert len(support) >= expected_rank+q-1
        assert rank(matrix, p) == expected_rank
        for row in rows:
            assert all(sum(row[n]*binomial[n][j] for n in support) % p
                       == binomial[p-1][j] for j in range(a, b+1))
        differences = [[(row[n]-rows[0][n]) % p for n in support] for row in rows[1:]]
        assert rank(differences, p) == q-1
        counts[f"gap_runs_q{q}"] += 1


def main():
    counts = Counter()
    for p in map(int, primerange(7, 152)):
        binomial = [[comb(n, j) % p for j in range(n+1)] for n in range(p)]
        weights = [[pow(a, -j, p) for a in range(1, p)] for j in range(1, p-1)]
        table = {}
        for v in range(2, p):
            row = [0]*p
            w = pow(1-v, -1, p)
            powers = [pow(v, a, p) for a in range(1, p)]
            for j in range(p-2, 0, -1):
                row[j] = w*(binomial[p-1][j]-sum(binomial[n][j]*row[n]
                                                  for n in range(j+1, p-1))) % p
                direct = -sum(a*b for a, b in zip(powers, weights[j-1])) % p
                assert row[j]*v % p == direct
                counts["coefficient_cross_checks"] += 1
            table[v] = row
            check_gaps([row], p, binomial, counts)
        visited = set()
        for v, row in table.items():
            inverse = pow(v, -1, p)
            if v < inverse:
                check_gaps([row, table[inverse]], p, binomial, counts)
            if v in visited:
                continue
            seed = [v, (1-inverse) % p, pow(1-v, -1, p)]
            orbit = set(seed + [pow(a, -1, p) for a in seed])
            visited.update(orbit)
            rows = [table[a] for a in sorted(orbit)]
            q = len(rows)
            top = [[1, *[r[j] for j in range(p-2, p-q-1, -1)]] for r in rows]
            assert rank(top, p) == q
            counts[f"orbit_top_rank_q{q}"] += 1
            check_gaps(rows, p, binomial, counts)

    p = 1009
    a, b = p-75, p-40
    forbidden = set(range(a, b+1))
    allowed = set(range(b+1, p-1))
    assert len({min(j, p-j) for j in forbidden | allowed}) == len(forbidden | allowed)
    assert len(forbidden) <= len(allowed) < len(forbidden)+5
    sources = ("FIRST_CASE_TRANSLATION_GAPS.md", "FIRST_CASE_PAIRED_SPECTRUM.md",
               "FIRST_CASE_LOCAL_GLOBAL_PAIRING.md", "first_case_translation_gap_checks.py",
               "finite_field_cup_row_checks.py")
    report = {
        "scope": "Finite polylogarithm identities and ranks, not actual Fermat states.",
        "counts": dict(counts),
        "synthetic_gap": {"p": p, "gap": [a, b], "allowed_above": len(allowed)},
        "full_FLT_proved": False,
        "input_sha256": {n: hashlib.sha256((ROOT/n).read_bytes()).hexdigest()
                         for n in sources},
    }
    (ROOT/"first_case_translation_gap_checks.json").write_text(
        json.dumps(report, indent=2)+"\n", encoding="utf-8")
    print(dict(counts))


if __name__ == "__main__":
    main()

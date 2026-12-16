"""Apply the terminal-row rank filtration to the frozen interior-minor residual set."""

import argparse
import gzip
import hashlib
import json
from itertools import combinations
from pathlib import Path

from verify_hho_interior_cup_minors import (
    degree_tests, early_bound, five_independent, partitions, PREVIOUS_CONTIGUOUS_BOUND,
)


def filtered_cost(p, cols, upper, cutoff):
    n = len(cols)
    if n > 5 or (n == 5 and not five_independent(p,cols,upper)):
        return False
    d = [p-r for r in cols]
    for groups in partitions(n):
        lo = [max(d[i]+3 for i in group) for group in groups]
        hi = [min(d[i]+upper[cols[i]] for i in group) for group in groups]
        if any(a > z for a,z in zip(lo,hi)):
            continue
        group_index = {i:g for g,group in enumerate(groups) for i in group}
        t = len(groups)
        candidates = []
        # Each candidate has a fixed cost plus a linear form in the shared heads.
        candidates.append((sum(cols)-t*p, [1]*t, n-t))
        for g,group in enumerate(groups):
            size = len(group)
            if size < 2:
                continue
            coefficients = [0]*t
            coefficients[g] = 2-size
            constant = (size-1)*p-min(d[i] for i in group)
            constant += sum(r for i,r in enumerate(cols) if i not in group)
            candidates.append((constant,coefficients,n-size))
        valid = False
        for constant,coefficients,u in candidates:
            for subset in combinations(range(n),u):
                slope = list(coefficients)
                value = constant
                for i in subset:
                    slope[group_index[i]] -= 1
                    value += d[i]
                value += sum(c*(z if c >= 0 else a) for c,a,z in zip(slope,lo,hi))
                if value >= cutoff:
                    break
            else:
                valid = True
                break
        if not valid:
            return False
    return True


def passes(p, rs):
    n = len(rs)
    if n > 6:
        return False
    b = 2 if p%3 == 1 else 0
    ord_budget = p+1-b
    upper = {r:early_bound(r) for r in rs}
    if filtered_cost(p,rs,upper,2*ord_budget+b+3*n):
        return True
    return any(filtered_cost(p,cols,upper,ord_budget+3*(n-1))
               for cols in combinations(rs,n-1))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache",type=Path,help="verified high-rank source rows from the previous scan")
    parser.add_argument("--output",type=Path)
    args = parser.parse_args()
    old = json.loads(Path(__file__).with_name("hho_interior_cup_minors.json").read_text(encoding="utf8"))
    old_digest, extra_digest, residual_digest = (hashlib.sha256() for _ in range(3))
    by_rank = {}
    with gzip.open(args.cache,"rt",encoding="ascii") as source:
        for line in source:
            p,*rs = map(int,line.split())
            n = len(rs)
            if p < PREVIOUS_CONTIGUOUS_BOUND or (p%3 == 1 and sum(r%3 == 1 for r in rs)<=1):
                continue
            if degree_tests(p,rs):
                continue
            encoded = f"{p}\n".encode("ascii")
            old_digest.update(encoded)
            row = by_rank.setdefault(n,{"previous_remaining":0,"additional":0,
                                        "remaining":0,"first_remaining":None})
            row["previous_remaining"] += 1
            if passes(p,rs):
                row["additional"] += 1
                extra_digest.update(encoded)
            else:
                row["remaining"] += 1
                residual_digest.update(encoded)
                if row["first_remaining"] is None:
                    row["first_remaining"] = [p, *rs]
    assert old_digest.hexdigest() == old["remaining_primes_ascii_lf_sha256"]
    extra = sum(row["additional"] for row in by_rank.values())
    remaining = sum(row["remaining"] for row in by_rank.values())
    assert remaining+extra == old["remaining"]
    data = {"previous_remaining_sha256":old_digest.hexdigest(),"additional":extra,
            "covered":old["covered"]+extra, "remaining":remaining,
            "additional_ascii_lf_sha256":extra_digest.hexdigest(),
            "remaining_ascii_lf_sha256":residual_digest.hexdigest(),"by_rank":by_rank}
    result = json.dumps(data,indent=2)+"\n"
    if args.output:
        args.output.write_text(result,encoding="utf8")
    print(result)


if __name__ == "__main__":
    main()

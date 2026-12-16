"""Count interior cup-minor certificates in the Hart–Harvey–Ong prime table."""

import argparse
import gzip
import hashlib
import json
from functools import lru_cache
from itertools import combinations
from pathlib import Path

from fermat_hho_wolstenholme_table import AUTHOR_MD5, PUBLISHED_COUNTS, scan_archive
from verify_hho_irregular_indices_mod_three import PREVIOUS_CONTIGUOUS_BOUND


def collect_table(table, cache):
    md5 = hashlib.md5()
    counts = [0]*len(PUBLISHED_COUNTS)
    tail, size = b"", 0
    with gzip.open(cache, "wb", compresslevel=1) as out:
        while chunk := table.read(2**20):
            md5.update(chunk)
            size += len(chunk)
            lines = (tail+chunk).split(b"\n")
            tail = lines.pop()
            for line in lines:
                rank = len(line.split())-1
                counts[rank] += 1
                if rank >= 4:
                    out.write(line+b"\n")
    assert not tail and counts == PUBLISHED_COUNTS and md5.hexdigest() == AUTHOR_MD5
    return {"indices_bytes": size, "indices_md5": md5.hexdigest(),
            "all_primes_by_rank": counts}


def early_bound(r):
    return min(1+2*((r-3)//9), (r-1)//2)


def separated(selected, upper):
    return all(big-small > upper[big]-3 for small,big in zip(selected,selected[1:]))


def independent_cost(cols, upper):
    """Upper bound for J on a proven independent set of at most four columns."""
    n = len(cols)
    best = sum(cols)-n*(n+2)
    for t in range(1,n+1):
        u = n-t
        for heads in combinations(cols,t):
            tail = sum(cols)-sum(heads)-u*(u+2)
            if separated(heads,upper):
                first = sum(upper[r] for r in heads)
            elif t == 2:
                first = max(heads)
            else:
                continue
            best = min(best,first+tail)
    return best


def five_independent(p, cols, upper):
    degrees = [r-2 for r in cols]
    maximum_order = min(min(upper[r]-1 for r in cols[:4]),
                        upper[cols[4]]-1-degrees[4]+degrees[3])
    if maximum_order < 2:
        return True
    a, b = 0, 0
    for degree in degrees[:4]:
        denominator = 1
        for other in degrees[:4]:
            if other != degree:
                denominator = denominator*(degree-other)%p
        term = pow(2,p-1-degree,p)*pow(denominator,-1,p)%p
        a += degree*term
        b += term
    if b%p == 0:
        return a%p != 0
    order = a*pow(b%p,-1,p)%p
    return not (2 <= order <= maximum_order and order%2 == 0)


@lru_cache(maxsize=None)
def partitions(n):
    if n == 0:
        return ((),)
    results = []
    for groups in partitions(n-1):
        results.append(groups+((n-1,),))
        for k,group in enumerate(groups):
            results.append(groups[:k]+(group+(n-1,),)+groups[k+1:])
    return tuple(results)


def adaptive_cost(p, cols, upper, cutoff):
    """Check the cost separately for every feasible equality pattern of first rows."""
    n = len(cols)
    if n > 5 or (n == 5 and not five_independent(p,cols,upper)):
        return False
    d = [p-r for r in cols]
    for groups in partitions(n):
        lo = [max(d[i]+3 for i in group) for group in groups]
        hi = [min(d[i]+upper[cols[i]] for i in group) for group in groups]
        if any(low>high for low,high in zip(lo,hi)):
            continue
        t = len(groups)
        u = n-t
        bound = sum(cols)-t*p+sum(hi)
        if u:
            # All new rows lie below p-min_i(first_i-d_i), and are distinct even rows.
            bound += max(u*max(d[i] for i in group)-hi[g]+(1-u)*lo[g]
                         for g,group in enumerate(groups))-u*(u-1)
        if bound < cutoff:
            continue
        # Equal-head groups yield one first and all but their smallest last row.
        smallest_a = min(lo[g]-max(d[i] for i in group) for g,group in enumerate(groups))
        for g,group in enumerate(groups):
            k = len(group)
            if k < 2:
                continue
            extra = n-k
            subtotal = (k-1)*p-(k-2)*lo[g]-min(d[i] for i in group)
            subtotal += sum(cols[i] for i in range(n) if i not in group)
            subtotal -= extra*smallest_a+extra*(extra-1)
            bound = min(bound,subtotal)
        if bound >= cutoff:
            return False
    return True


def block_cost(cols, upper, p, max_block):
    """Distinct early heads precede a certified independent block."""
    n = len(cols)
    best = None
    for q in range(min(max_block,n),0,-1):
        if separated(cols[q-1:],upper):
            if q == 5 and not five_independent(p,cols[:q],upper):
                continue
            cost = sum(upper[r] for r in cols[q:])+independent_cost(cols[:q],upper)
            best = cost if best is None else min(best,cost)
    return best


def degree_tests(p, rs):
    rank = len(rs)
    m, b = rank-1, 2 if p%3 == 1 else 0
    threshold = p+1-b
    upper = {r: early_bound(r) for r in rs}
    out = set()
    # The Wronskian bound and pairwise-separated intervals give a triangular minor.
    for cols in combinations(rs,m):
        if (separated(cols,upper) and
                sum(upper[r] for r in cols)-3*m < threshold):
            out.add("separated")
            break
    if (separated(rs,upper) and
            sum(upper.values())-3*rank < p+1):
        out.add("one_head")
    ordinary_count = p-2-b
    if separated(rs,upper) and sum(upper.values())-3*rank < 2*ordinary_count:
        out.add("full_separated")
    full = block_cost(rs,upper,p,4)
    if full is not None and full-3*rank < 2*ordinary_count+b:
        out.add("full_block")
    for cols in combinations(rs,m):
        partial = block_cost(cols,upper,p,4)
        if partial is not None and partial-3*m < threshold:
            out.add("partial_block")
            break
    if "full_block" not in out and "partial_block" not in out and rank >= 5:
        full = block_cost(rs,upper,p,5)
        if full is not None and full-3*rank < 2*threshold+b:
            out.add("five_extra")
        if "five_extra" not in out:
            for cols in combinations(rs,m):
                partial = block_cost(cols,upper,p,5)
                if partial is not None and partial-3*m < threshold:
                    out.add("five_extra")
                    break
    if not out and rank <= 6:
        if adaptive_cost(p,rs,upper,2*threshold+b+3*rank):
            out.add("adaptive_extra")
        elif any(adaptive_cost(p,cols,upper,threshold+3*m) for cols in combinations(rs,m)):
            out.add("adaptive_extra")
    if m > 4:
        return out
    # Every three or four distinct good columns are independent. Here rank is
    # 4 or 5 and any independent row minor on a subset extends to the rest.
    degree = sum(rs[:m])-6*m-m*(m-1)
    if degree < p-2-b:
        out.add("raw")
    if degree < threshold:
        out.add("symmetric")
    if "partial_block" in out:
        out.add("extension")
    return out


def tally(cache):
    conditions = ("raw","symmetric","extension","separated","one_head",
                  "full_separated","full_block","partial_block","five_extra","adaptive_extra")
    ranks = {}
    new_digest = hashlib.sha256()
    residual_digest = hashlib.sha256()
    with gzip.open(cache,"rb") as source:
        for line in source:
            p,*rs = map(int,line.split())
            k = len(rs)
            if k not in ranks:
                ranks[k] = {"total":0, "baseline":0, "candidate":0, "union":0,
                            "first_additional":None, "first_remaining":None,
                            "additions":dict.fromkeys(conditions,0)}
            row = ranks[k]
            row["total"] += 1
            if p < PREVIOUS_CONTIGUOUS_BOUND or (p%3 == 1 and sum(r%3 == 1 for r in rs)<=1):
                row["baseline"] += 1
                continue
            row["candidate"] += 1
            successes = degree_tests(p,rs)
            for key in successes:
                row["additions"][key] += 1
            if successes:
                row["union"] += 1
                new_digest.update(f"{p}\n".encode("ascii"))
                if row["first_additional"] is None:
                    row["first_additional"] = {"p":p, "indices":rs, "tests":sorted(successes)}
            else:
                residual_digest.update(f"{p}\n".encode("ascii"))
                if row["first_remaining"] is None:
                    row["first_remaining"] = {"p":p, "indices":rs}
    assert [ranks[k]["total"] for k in sorted(ranks)] == PUBLISHED_COUNTS[4:]
    baseline = sum(PUBLISHED_COUNTS[:4])+sum(row["baseline"] for row in ranks.values())
    additional = sum(row["union"] for row in ranks.values())
    return {"old_contiguous_exclusive_bound":PREVIOUS_CONTIGUOUS_BOUND,
            "baseline":baseline, "additional":additional, "covered":baseline+additional,
            "remaining":sum(PUBLISHED_COUNTS)-baseline-additional,
            "additional_primes_ascii_lf_sha256":new_digest.hexdigest(),
            "remaining_primes_ascii_lf_sha256":residual_digest.hexdigest(),
            "by_rank":ranks}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive",type=Path)
    parser.add_argument("cache",type=Path,help="temporary gzip file for verified rank ≥4 source rows")
    parser.add_argument("--output",type=Path)
    args = parser.parse_args()
    with args.archive.open("rb") as source:
        summary = scan_archive(source,lambda f: collect_table(f,args.cache))
    assert summary["archive_sha256"] == "5f65daf864e58adf3a7eaceed7a0fc6443de5250b607700d93b95c4d9206f5ca"
    summary.update(tally(args.cache))
    result = json.dumps(summary,indent=2)+"\n"
    if args.output:
        args.output.write_text(result,encoding="utf8")
    print(result)


if __name__ == "__main__":
    main()

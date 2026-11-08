"""Recompute the depth condition on a prefix of the published irregular table."""

import argparse
import bz2
import hashlib
import io
import json
import subprocess
import tarfile
import tempfile
import urllib.request
from pathlib import Path

from teichmuller_depth_scan import primes_through


ROOT = Path(__file__).resolve().parent
URL = "https://web.maths.unsw.edu.au/~davidharvey/research/twobillion.tar.bz2"


def table_prefix(bound):
    request = urllib.request.Request(URL, headers={"Range": "bytes=0-4194303"})
    opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
    with opener.open(request, timeout=45) as response:
        if response.status != 206 or not response.headers.get("Content-Range", "").startswith(
                "bytes 0-4194303/"):
            raise RuntimeError("Expected the first 4 MiB of the authors' archive")
        compressed = response.read()
    archive = bz2.BZ2Decompressor().decompress(compressed)
    with tarfile.open(fileobj=io.BytesIO(archive), mode="r:") as tar:
        member = next(member for member in tar if member.name == "twobillion/indices.txt")
        with tar.extractfile(member) as source:
            rows, digest = {}, hashlib.sha256()
            for line in source:
                p, *indices = map(int, line.split())
                if p > bound:
                    return rows, digest.hexdigest(), p
                if p in rows or indices != sorted(set(indices)):
                    raise ValueError(f"Invalid published row for {p}")
                if not all(k % 2 == 0 and 4 <= k <= p - 3 for k in indices):
                    raise ValueError(f"Invalid index in the published row for {p}")
                rows[p] = indices
                digest.update(line)
    raise RuntimeError("Archive prefix did not reach the next prime")


def direct_power_check(p, k):
    """Compare with the full Faulhaber sum modulo p^4."""
    modulus = p**4
    total = sum(pow(a, k * p, modulus) for a in range(1, p)) % modulus
    assert total % (p * p) == 0
    return total // (p * p) * pow(k, -1, p * p) % (p * p)


def half_sum_check(p, k):
    """Independent check using the two low exponents from the published test."""
    modulus = p * p
    factor = 2 * (pow(2, -k, modulus) - 1) % modulus
    if factor % p == 0:
        return None
    s, t = (sum(pow(a, n - 1, modulus) for a in range(1, (p + 1) // 2)) % modulus
            for n in (k, k + p - 1))
    assert s % p == t % p == 0
    scale = pow(factor, -1, modulus)
    return ((1 - k) * s + k * t) * scale % modulus


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--bound", type=int, default=200_000)
    parser.add_argument("--cxx", default="g++")
    args = parser.parse_args()
    if not 10_000 <= args.bound <= 1_000_000:
        parser.error("bound must be between 10,000 and 1,000,000")
    rows, input_hash, next_prime = table_prefix(args.bound)
    expected_primes = primes_through(next_prime)[1:]
    assert list(rows) + [next_prime] == expected_primes and next_prime > args.bound
    pairs = [(p, k) for p, indices in rows.items() for k in indices]
    print(f"Verified prime labels: {len(rows)}; published irregular pairs: {len(pairs)}",
          flush=True)
    with tempfile.TemporaryDirectory() as temp:
        binary = Path(temp) / "depth.exe"
        subprocess.run([args.cxx, "-std=c++17", "-O3", "-Wall", "-Wextra",
                        str(ROOT / "second_case_depth_sparse.cpp"), "-o", str(binary)],
                       check=True)
        result = subprocess.run(
            [str(binary)], input="".join(f"{p} {k}\n" for p, k in pairs),
            text=True, capture_output=True, check=True,
        )
    residues = [tuple(map(int, line.split())) for line in result.stdout.splitlines()]
    assert [(p, k) for p, k, _ in residues] == pairs
    assert all(0 <= value < p*p and value % p == 0 for p, k, value in residues)
    old = json.loads((ROOT / "teichmuller_depth_scan.json").read_text(encoding="utf-8"))
    assert old["bound"] == 10_000
    old_residues = [(row["p"], k, value) for row in old["profiles"]
                    for k, value in zip(row["irregular"], row["depth_residues"])]
    assert [item for item in residues if item[0] <= old["bound"]] == old_residues
    sample = [item for item in residues if item[0] <= 157]
    sample += residues[len(residues)//2:len(residues)//2+1] + residues[-2:]
    # Check every failure of the invertible half-sum factor separately.
    singular_base = [item for item in residues if pow(2, item[1], item[0]) == 1]
    for p, k, value in sorted(set(sample + singular_base)):
        assert value == direct_power_check(p, k)
        check = half_sum_check(p, k)
        assert check is None or check == value
    sources = ("SECOND_CASE_SPARSE_DEPTH.md", "second_case_depth_sparse.cpp",
               Path(__file__).name, "BERNOULLI_DEPTH_BRIDGE.md",
               "SECOND_ORDER_LIFT_DIGIT.md", "teichmuller_depth_scan.json")
    report = {
        "bound": args.bound,
        "prime_rows": len(rows),
        "next_prime": next_prime,
        "irregular_primes": sum(bool(indices) for indices in rows.values()),
        "published_archive_url": URL,
        "published_table_prefix_sha256": input_hash,
        "old_residues_checked": len(old_residues),
        "direct_check_pairs": [list(item[:2]) for item in sorted(set(sample + singular_base))],
        "pairs_with_noninvertible_half_sum_factor": [list(item[:2]) for item in singular_base],
        "deep_pairs": [[p, k] for p, k, value in residues if value == 0],
        "residues_mod_p_squared": residues,
        "input_sha256": {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
                         for name in sources},
    }
    output = ROOT / "second_case_depth_sparse_checks.json"
    output.write_text(json.dumps(report, separators=(",", ":"), indent=None) + "\n",
                      encoding="utf-8", newline="\n")
    print(f"Checked {len(residues)} depth residues, "
          f"{len(report['deep_pairs'])} deep pairs", flush=True)


if __name__ == "__main__":
    main()

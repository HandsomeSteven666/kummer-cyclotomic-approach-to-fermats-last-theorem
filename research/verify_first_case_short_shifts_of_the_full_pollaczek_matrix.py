"""Exact stabilization test for total-degree truncations of the Pollaczek rows."""

from argparse import ArgumentParser

from flint import fmpz_mat, nmod_mat

from verify_common_factors_of_the_two_pollaczek_minors import exponent_blocks


def image_dimension(blocks, cutoff, modulus=None):
    head, tail = blocks
    rows = head + tail
    h = len(head)
    shifts = [max(0, cutoff - max(row) + 1) for row in rows]
    row_count = sum(shifts)
    column_count = h * (cutoff + 1)
    matrix = (fmpz_mat(row_count, column_count) if modulus is None
              else nmod_mat(row_count, column_count, modulus))
    position = 0
    for row, count in zip(rows, shifts):
        for j in range(count):
            for column, exponent in enumerate(row):
                matrix[position, (exponent + j)*h + column] = 1
            position += 1
    return matrix.rank() - sum(shifts[h:])


def verify(n):
    blocks = exponent_blocks(n)
    head, tail = blocks
    h = len(head)
    s = sum(max(row) for row in tail)
    k = 2*n - 5
    assert max(map(max, head)) <= k and max(map(max, tail)) == k+1
    assert sum(max(0, k-max(row)+1) for row in head+tail) == h*(k+1)
    before, current, after = [image_dimension(blocks, j) for j in (k-1, k, k+1)]
    check_mod = image_dimension(blocks, k, 1009)
    assert before < current == after
    assert current == check_mod
    print(f"n={n:2d}, K={k:3d}, s={s:4d}, s-r={s-current:3d}, "
          f"r(K)-r(K-1)={current-before}, r_Q(K)=r_Q(K+1)=r_F1009(K)={current}",
          flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--start", type=int, default=4)
    parser.add_argument("--stop", type=int, default=50)
    opts = parser.parse_args()
    if not 4 <= opts.start <= opts.stop:
        parser.error("require 4 <= start <= stop")
    for n in range(opts.start, opts.stop+1):
        verify(n)

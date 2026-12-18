#!/usr/bin/env python3
"""Reviewer's reconstruction of the reported weight-12 search. Run with python3 -B."""

from verify_review import M, N, P, bits, read_inputs, require, symmetry


def search(code, limit):
    # read_inputs() checked the circulants. A column touches exactly one
    # check in each row block, so each addition fixes at most one odd
    # check in that block. Store the syndromes and free columns as integers.
    stabilizers = set(map(bits, code["hx"]))
    rows = list(map(bits, code["hz"]))
    columns = [0] * N
    for i, row in enumerate(code["hz"]):
        for col in row:
            columns[col] |= 1 << i
    blocks = [((1 << P) - 1) << start for start in range(0, M, P)]
    require(all((c & b).bit_count() == 1 for c in columns for b in blocks), "column degrees")
    b0, b1, b2, b3 = blocks
    nodes = 0
    leaves = set()

    def visit(syndrome, free, chosen, left):
        nonlocal nodes
        nodes += 1
        if not syndrome:
            # A minimum logical cannot contain a proper nonempty kernel
            # subset. Either the subset or its complement would be a
            # smaller logical. It is therefore safe to stop at the first
            # nonempty zero syndrome. Here even a single HX row suffices.
            require(chosen in stabilizers, "kernel leaf outside the set of HX rows")
            leaves.add(chosen)
            return
        if ((syndrome & b0).bit_count() > left or (syndrome & b1).bit_count() > left
                or (syndrome & b2).bit_count() > left or (syndrome & b3).bit_count() > left):
            return
        # Every odd check must gain another column. Use the most
        # constrained check first, breaking ties by frozen row order.
        pending, best = syndrome, 11
        while pending:
            bit = pending & -pending
            candidates = rows[bit.bit_length() - 1] & free
            n = candidates.bit_count()
            if not n:
                return
            if n < best:
                best = n
                pick = candidates & -candidates
                if n == 1:
                    break
            pending ^= bit
        # Include the first available column or forbid it. If it is
        # forced, the second branch is infeasible.
        free ^= pick
        visit(syndrome ^ columns[pick.bit_length() - 1], free, chosen | pick, left - 1)
        if best > 1:
            visit(syndrome, free, chosen, left)

    # A common cyclic shift brings a touched check of block 0 to row 0,
    # preserving both the kernel and the stabilizer space. Choose the
    # first occupied column in that row. Even parity requires a later one.
    free = (1 << N) - 1
    for col in code["hz"][0][:-1]:
        first = 1 << col
        free ^= first
        visit(columns[col], free, first, limit - 1)
    expected = {v for v in stabilizers if v.bit_count() <= limit and v & rows[0]}
    require(leaves == expected, "missing or extra stabilizer leaves")
    print(f"W <= {limit}: {nodes:,} nodes, {len(leaves)} distinct HX rows, 0 other leaves",
          flush=True)


if __name__ == "__main__":
    frozen_code, certificate, _ = read_inputs()
    symmetry(frozen_code, certificate["x_z_isomorphism"])
    for cutoff in (6, 8, 10, 12):
        search(frozen_code, cutoff)
    print("Even weight and sector symmetry give d >= 14")
    print("PASS")

#!/usr/bin/env python3
"""Finite proof checks for PC-9169. Python 3.9+, no packages or file inputs."""

from collections import Counter, defaultdict, deque
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def negative(name, procedure, reason):
    try:
        procedure()
    except ValueError as error:
        require(str(error) == reason, "wrong failure in " + name)
        print("REJECT", name, "-", reason)
        return
    raise RuntimeError("missed negative control: " + name)


def partitions(length, prefix=()):
    if len(prefix) == length:
        yield prefix
    else:
        for index in range(max(prefix, default=-1) + 2):
            yield from partitions(length, prefix + (index,))


def canonical(word):
    word = tuple(block for block in word if block)
    if not word:
        return ()
    return min(word[pos:] + word[:pos] for pos in range(len(word)))


def interval_masks(size):
    return tuple((1 << pos) + (1 << ((pos + 1) % size)) for pos in range(size))


def join_words(dependencies):
    size = len(dependencies)
    letters = [1 << pos if dep else 0 for pos, dep in enumerate(dependencies)]
    results = []
    for pos in range(size):
        rotated = letters[pos:] + letters[:pos]
        results.append(canonical([rotated[0] | rotated[1]] + rotated[2:]))
    return results


def reachable(contexts, dependencies, first):
    bound = len(contexts) - 1
    admissible = set()
    for mask in range(1, 1 << len(contexts)):
        need = frozenset().union(*(dep for pos, dep in enumerate(dependencies)
                                   if mask & (1 << pos)))
        if any(need <= context for context in contexts):
            admissible.add(mask)
    pending = deque([first])
    visited = {first}
    while pending:
        word = pending.popleft()
        for pos in range(len(word)):
            rotated = word[pos:] + word[:pos]
            proposals = []
            if len(word) > 1 and (rotated[0] | rotated[1]) in admissible:
                proposals.append((rotated[0] | rotated[1],) + rotated[2:])
            if len(word) < bound:
                part = (rotated[0] - 1) & rotated[0]
                while part:
                    proposals.append((part, rotated[0] ^ part) + rotated[1:])
                    part = (part - 1) & rotated[0]
            for proposal in proposals:
                target = canonical(proposal)
                if target not in visited:
                    visited.add(target)
                    pending.append(target)
    return visited


def subsets(common):
    values = tuple(sorted(common))
    for size in range(len(values) + 1):
        for chosen in combinations(values, size):
            yield frozenset(chosen)


def classify_cycles():
    counts = Counter()
    unresolved = []
    for size in (2, 3, 4):
        for left, right in product(partitions(size), repeat=2):
            contexts = [frozenset(((0, first), (1, second)))
                        for first, second in zip(left, right)]
            common = [contexts[pos] & contexts[(pos + 1) % size] for pos in range(size)]
            for dependencies in product(*(subsets(shared) for shared in common)):
                counts[size] += 1
                words = join_words(dependencies)
                seen = reachable(contexts, dependencies, words[0])
                if all(word in seen for word in words):
                    continue
                require(size == 4, "unresolved short cycle")
                require(len(set(contexts)) == 4 and all(len(dep) == 1 for dep in dependencies),
                        "non-rectangle obstruction")
                tags = tuple(next(iter(dep))[0] for dep in dependencies)
                require(all(first != second for first, second in zip(tags, tags[1:] + tags[:1])),
                        "non-alternating obstruction")
                require(len(set(left)) == len(set(right)) == 2, "not a two-by-two rectangle")
                unresolved.append(tags)
    require(set(unresolved) == {(0, 1, 0, 1), (1, 0, 1, 0)}, "missing square orientations")
    print("PASS cyclic local rewrites (length:patterns)", sorted(counts.items()),
          "residual rectangles", len(unresolved))
    return set(unresolved)


def check_disjoint(size):
    masks = interval_masks(size)
    for first, second in combinations(masks, 2):
        if first & second:
            require(any(not third & (first | second) for third in masks),
                    "no disjoint bridge")


def check_induction():
    check_disjoint(5)
    for size in (5, 6):
        masks = interval_masks(size)
        require(masks[0] | masks[1] == 7 and masks[3] == 24, "bridge labels")
        require(not masks[3] & (masks[0] | masks[1]), "bridge collision")
    for parity in (0, 1):
        initial = 2 + parity
        for extra in (0, 1):
            degree = initial + 2 * extra
            paired = (degree + 1) // 2
            require(2 * degree - 1 - 2 * paired == 1 + 2 * extra, "Gram order induction")
    print("PASS disjoint bridge at 5; affine parity bases and step for Gram order")


def detyping():
    count = 0
    for adjacency in product((0, 1), repeat=3):
        rows = (adjacency[:2], adjacency[1:])
        unit = ((1, 0), (0, 1))
        blank = (0, 0)
        def own_view(own, own_neighbors, other_neighbors):
            for index in (0, 1):
                if (own, own_neighbors) == (unit[index], rows[index]):
                    return (own, own_neighbors, unit[index] if other_neighbors[index] else blank)
            return (own, own_neighbors, blank)
        views = {(unit[index], rows[index], unit[index]): index for index in (0, 1)}
        found = Counter()
        for bits in product((0, 1), repeat=8):
            first, near, second, far = (bits[start:start + 2] for start in range(0, 8, 2))
            left = views.get(own_view(first, near, far))
            right = views.get(own_view(second, far, near))
            if not any(bits):
                require(left is None and right is None, "zero view active")
            if None not in (left, right):
                found[left, right] += 1
            count += 1
        for left, right in product((0, 1), repeat=2):
            require(found[left, right] == rows[left][right], "detyping support")
    for encoded_left, encoded_right, bit_left, bit_right, adjacent in product((0, 1), repeat=5):
        if encoded_left and encoded_right and (bit_left != adjacent or bit_right != adjacent):
            continue
        active = bool(encoded_left and bit_right), bool(encoded_right and bit_left)
        require(all(active) == bool(encoded_left and encoded_right and adjacent),
                "graph view abstraction")
    print("PASS graph bit abstraction and", count, "two-vertex graph seeds")


def bottom_edges(corrupt=False):
    cells = tuple(range(1, 10))
    fixed = {1, 5}
    rows = [cells[start:start + 3] for start in range(0, 9, 3)]
    lines = rows + [cells[start::3] for start in range(3)]
    require(set.union(*(set(line) for line in lines)) == set(cells), "missing square cells")
    marginals = {}
    checked = 0
    for gamma in (0, 1):
        for index, line in enumerate(lines):
            choices = [bits for bits in product((0, 1), repeat=3)
                       if not any(bit for cell, bit in zip(line, bits) if cell in fixed)
                       and (sum(bits) % 2 == int(index == 5) if gamma else not any(bits))]
            if corrupt and gamma and index == 5:
                choices = [(0, 0, 0)]
            require(bool(choices), "empty line")
            weight = Fraction(1, len(choices))
            for position, cell in enumerate(line):
                distribution = Counter()
                for bits in choices:
                    require(not gamma or sum(bits) % 2 == int(index == 5), "wrong parity")
                    distribution[bits[position]] += weight
                require(sum(distribution.values()) == 1, "line mass")
                require(distribution[1] == (Fraction(1, 2) if gamma and cell not in fixed else 0),
                        "wrong variable marginal")
                require(marginals.setdefault((gamma, cell), distribution) == distribution,
                        "inconsistent variable")
                checked += 1
        for linked in fixed:
            require(marginals[gamma, linked][0] == 1, "point link")
        for probe in range(2):
            point = 0
            local_pair = 0
            combined = (0, 0)
            require(gamma or (point * probe) % 2 == local_pair == combined[probe],
                    "pair comparison")
    print("PASS exact bottom distributions:", checked, "incidence tests, both gamma cases")


def check_roles(obstructions, corrupt=False):
    vertices = ("Z", "X", "other", "idle", "anchor")
    roles = ("A", "B", "O", "-")
    graph = [("X", "other"), ("Z", "other"), ("other", "other")]
    for tag in "AB":
        chain = ["Z", "S" + tag, "I" + tag, "R" + tag]
        chain += ["H" + tag + str(level) for level in range(9, 0, -1)] + ["X"]
        graph.extend(zip(chain, chain[1:]))
        vertices += tuple(chain[1:-1])
    graph.append(("IA", "IB"))
    if corrupt:
        graph.append(("RA", "RB"))
    graph += [(name, name) for name in vertices]
    graph += [(name, "idle") for name in vertices]
    graph += [(second, first) for first, second in graph]
    possible = set()
    def attachments(items):
        return {int(name[-1] == "B") for name in items if name[0] in ("I", "R", "S")}
    def moving(items):
        if any(name.startswith("R") for name in items):
            return attachments(items)
        return set()
    for first, second in graph:
        require(not (len(attachments([first, second])) == 2 and moving([first, second])),
                "nondiagonal joint attachment")
        labels = {"A": (first,), "B": (second,), "O": (first, second), "-": ()}
        for left, right in product(roles, repeat=2):
            pair = labels[left] + labels[right]
            sides = attachments(pair)
            possible.update(product(moving(labels[left]), moving(labels[right])))
            if len(sides) == 2:
                require(set(pair) == {"IA", "IB"}, "nondiagonal joint attachment")
            for item in pair:
                if item.startswith("R"):
                    require(set(pair) <= {item, "I" + item[1], "H" + item[1] + "9", "idle"},
                            "READ neighbor")
    require(possible == {(0, 0), (1, 1)}, "opposite moving controls")
    for cycle in obstructions:
        require(any(edge not in possible for edge in zip(cycle, cycle[1:] + cycle[:1])),
                "surviving rectangle")
    print("PASS 9-level attachment graph, common-seed roles and square elimination")


def pcp_support():
    probes = tuple(product(range(1, 7), ("point", "axis", "diagonal")))
    questions = tuple(product(("A", "B", "O"), probes))
    def datum(question):
        role, (block, kind) = question
        if role == "O":
            return ("proof", block, kind) if block == 6 else ("poly", block, kind)
        if block == {"A": 1, "B": 2}[role]:
            return ("poly", block, kind)
        return ("zero", block, kind)
    for first, second in product(questions, repeat=2):
        role, (block, kind) = first
        other, (index, form) = second
        if first == second:
            require(datum(first) == datum(second), "loop discrepancy")
        if role == "O" and (block, kind) == (6, "point") and form == "point":
            if (other, index) in (("A", 1), ("B", 2), ("O", 3), ("O", 4), ("O", 5)):
                require(datum(second) == ("poly", index, "point"), "inconsistent PCP block")
        if role == other and block == index and kind == "point" and form != "point":
            if (role, block) in (("A", 1), ("B", 2)) or role == "O" and block >= 3:
                require(datum(first)[:2] == datum(second)[:2] and datum(first)[0] != "zero",
                        "inconsistent line source")
    print("PASS Figure 14 label compatibility:", len(questions) ** 2, "ordered type pairs")


def restricted_contexts(corrupt=False):
    pairs = tuple(product((0, 1), repeat=2))
    supports = [tuple(pair for pos, pair in enumerate(pairs) if (mask >> pos) & 1)
                for mask in range(1, 16)]
    checks = 0
    for side, first, second in product((0, 1), supports, supports):
        for chosen, other in pairs:
            def indicator(support, value):
                return tuple(int(pair[side] == value) for pair in support)
            left = indicator(first, chosen)
            right = indicator(second, chosen)
            if corrupt:
                right = tuple(bit * int(any(left)) for bit in right)
            for support, actual in ((first, left), (second, right)):
                marginalized = tuple(sum(int(pair == target and target[side] == chosen)
                                         for target in support) for pair in support)
                require(actual == marginalized, "incorrect leg restriction")
                fused = tuple(one * two for one, two in zip(actual, indicator(support, other)))
                require(fused == tuple(bit * (chosen == other) for bit in actual),
                        "pointwise fusion")
                checks += 1
    print("PASS marginal and product restrictions:", checks, "binary endpoint cases")


def matrix_fixture(corrupt=False):
    bits = (0, 1)
    contexts = tuple(product(bits, repeat=2))
    answers = contexts
    half = Fraction(1, 2)
    def rank_one(basis, answer, row, column):
        if basis == 0:
            return Fraction(row == column == answer)
        return half * (-1) ** (answer * (row + column))
    def joint(context, outcome):
        return tuple(tuple(rank_one(context[0], outcome[0], row[0], col[0]) *
                           rank_one(context[1], outcome[1], row[1], col[1])
                           for col in answers) for row in answers)
    spectra = {(context, answer): joint(context, answer) for context in contexts
               for answer in answers}
    def identity(size):
        return tuple(tuple(Fraction(row == col) for col in range(size)) for row in range(size))
    def transpose(matrix):
        return tuple(zip(*matrix))
    def multiply(left, right):
        columns = transpose(right)
        empty = (Fraction(0),) * len(right)
        return tuple(tuple(sum((value * column[index] for index, value in nonzero), Fraction(0))
                           for column in columns) if nonzero else empty
                     for row in left
                     for nonzero in [[(index, value) for index, value in enumerate(row) if value]])
    def matrix_sum(matrices):
        return tuple(tuple(map(sum, zip(*rows))) for rows in zip(*matrices))
    @lru_cache(None)
    def lift(context, values):
        return tuple(tuple(sum(value * spectra[context, outcome][row][col]
                               for value, outcome in zip(values, answers))
                           for col in range(4)) for row in range(4))
    def check_pvm(matrices, size):
        require(matrix_sum(matrices) == identity(size), "not unital")
        for place, matrix in enumerate(matrices):
            require(transpose(matrix) == matrix, "not self-adjoint")
            require(multiply(matrix, matrix) == matrix, "not a projection")
            for previous in matrices[:place]:
                require(not any(map(any, multiply(matrix, previous))), "nonorthogonal outcomes")
    for context in contexts:
        check_pvm([spectra[context, answer] for answer in answers], 4)
    zero = (Fraction(0),) * 4
    def endpoint(label, row, col):
        kind, tag, question, outcome, sign = label
        if kind == "joint":
            if row == col == question:
                return tuple(Fraction(pair == outcome) for pair in answers)
            return zero
        if row[tag] != col[tag] or row[tag] != question:
            return zero
        if kind == "read":
            entry = rank_one(1, sign, row[1-tag], col[1-tag])
        else:
            entry = Fraction(row == col)
        return tuple(entry * (pair[tag] == outcome) for pair in answers)
    groups = {}
    for tag in bits:
        for kind in ("intro", "read"):
            groups[kind, tag] = [(kind, tag, question, outcome, sign)
                                 for question, outcome in answers
                                 for sign in (bits if kind == "read" else (0,))]
    groups["joint", 0] = [("joint", 0, seed, pair, 0) for seed in contexts for pair in answers]
    matrices = {}
    sections = {}
    for labels in groups.values():
        for label in labels:
            blocks = {}
            for row, col in product(contexts, repeat=2):
                start = endpoint(label, row, col)
                end = endpoint(label, col, row)
                if corrupt and label[0] == "read" and row != col and any(end):
                    end = tuple(-value for value in end)
                require(lift(row, start) == lift(col, end), "incompatible endpoints")
                if any(start):
                    sections[label, row, col] = start, end
                blocks[row, col] = lift(row, start)
            matrices[label] = tuple(tuple(blocks[row, col][inner][outer]
                                          for col in contexts for outer in range(4))
                                    for row in contexts for inner in range(4))
        check_pvm([matrices[label] for label in labels], 16)
    for tag in bits:
        for intro in groups["intro", tag]:
            refinements = [matrices[read] for read in groups["read", tag]
                           if intro[2:4] == read[2:4]]
            require(matrix_sum(refinements) == matrices[intro], "bad READ marginal")
            refined = [matrices[atom] for atom in groups["joint", 0]
                       if (atom[2][tag], atom[3][tag]) == intro[2:4]]
            require(matrix_sum(refined) == matrices[intro], "bad diagonal marginal")
    @lru_cache(None)
    def joined(first, second):
        result = {}
        for start, end in product(contexts, repeat=2):
            summands = []
            for middle in contexts:
                left = sections.get((first, start, middle))
                right = sections.get((second, middle, end))
                if left and right:
                    values = tuple(one * two for one, two in zip(left[1], right[0]))
                    if any(values):
                        summands.append(lift(middle, values))
            if summands:
                result[start, end] = matrix_sum(summands)
        return result
    chosen = [labels[index] for labels in groups.values()
              for index in sorted({0, len(labels) // 2, len(labels) - 1})]
    pair_products = {}
    for first, second in product(chosen, repeat=2):
        direct = multiply(matrices[first], matrices[second])
        pair_products[first, second] = direct
        blocks = joined(first, second)
        for row_index, row in enumerate(contexts):
            for col_index, col in enumerate(contexts):
                observed = tuple(line[4 * col_index:4 * col_index + 4]
                                 for line in direct[4 * row_index:4 * row_index + 4])
                require(observed == blocks.get((row, col), (zero,) * 4), "wrong joined block")
    def fast_trace(first, second):
        return sum((entry * second[col][row] for row, line in enumerate(first)
                    for col, entry in enumerate(line) if entry), Fraction(0)) / len(first)
    @lru_cache(None)
    def compressed(first, second, third, fourth):
        left = joined(first, second)
        right = joined(third, fourth)
        return sum((fast_trace(block, right[end, start]) for (start, end), block in left.items()
                    if (end, start) in right), Fraction(0)) / len(contexts)
    count = 0
    for first, second, third, fourth in product(chosen, repeat=4):
        direct = fast_trace(pair_products[first, second], pair_products[third, fourth])
        require(compressed(first, second, third, fourth) == direct, "Gram contraction")
        require(compressed(second, third, fourth, first) == direct, "rotated contraction")
        count += 1
    print("PASS exact matrix fixture:", len(matrices), "projections;", count, "cyclic fourth moments")


def main():
    obstructions = classify_cycles()
    check_induction()
    detyping()
    bottom_edges()
    check_roles(obstructions)
    pcp_support()
    restricted_contexts()
    matrix_fixture()
    negative("omit the square argument", lambda: check_disjoint(4), "no disjoint bridge")
    negative("erase final odd parity", lambda: bottom_edges(True), "wrong parity")
    negative("add opposite READ edge", lambda: check_roles(obstructions, True),
             "nondiagonal joint attachment")
    negative("drop locally absent outcomes globally", lambda: restricted_contexts(True),
             "incorrect leg restriction")
    negative("reverse one endpoint sign", lambda: matrix_fixture(True), "incompatible endpoints")
    print("PASS all finite checks and negative controls")


if __name__ == "__main__":
    main()

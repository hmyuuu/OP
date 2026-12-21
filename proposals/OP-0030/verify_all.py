#!/usr/bin/env python3
"""Exact finite checks for Hamiltonian routing of qubits on a star.

All times are integer multiples of pi/2. Analytic pulse identities reduce
the tested propagators to exact permutations and powers of i. This does
not optimize over arbitrary Hamiltonians. No input files or network needed.
"""
import os
for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[variable] = "1"

import argparse
from collections import deque
from fractions import Fraction
from itertools import permutations


class Invalid(ValueError):
    """Rejected certificate in the finite pulse library."""


def check(ok, message):
    if not ok:
        raise AssertionError(message)


def swap_word(destination):
    """Factor disjoint destination cycles into hub swaps in time order."""
    used = set()
    word = []
    for root in range(len(destination)):
        if root in used:
            continue
        cycle = []
        j = root
        while j not in used:
            used.add(j)
            cycle.append(j)
            j = destination[j]
        if len(cycle) > 1:
            if root == 0:
                word.extend(cycle[1:])
            else:
                word.extend(cycle + [root])
    return word


def distances(n):
    """BFS over configurations (token held by each site), swaps only."""
    start = tuple(range(n + 1))
    todo = deque([start])
    dist = {start: 0}
    while todo:
        state = todo.popleft()
        for j in range(1, n + 1):
            row = list(state)
            row[0], row[j] = row[j], row[0]
            neighbor = tuple(row)
            if neighbor not in dist:
                dist[neighbor] = dist[state] + 1
                todo.append(neighbor)
    return dist


def matmul(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(row, col))
                       for col in zip(*b)) for row in a)


def identity(d):
    return tuple(tuple(int(i == j) for j in range(d)) for i in range(d))


def involution_projector(u):
    # P=(I-U)/2 is a nonzero orthogonal projector if U=U^T, U^2=I, U!=I.
    unit = identity(len(u))
    check(tuple(zip(*u)) == u and matmul(u, u) == unit, "not an involution")
    p = tuple(tuple(Fraction(x-y, 2) for x, y in zip(a, b))
              for a, b in zip(unit, u))
    check(matmul(p, p) == p and any(any(row) for row in p), "bad projector")
    return p


def swap_bits(x, i, j):
    different = ((x >> i) ^ (x >> j)) & 1
    return x ^ (different << i) ^ (different << j)


def local_identities():
    # Local basis addresses are h + 2*l (hub in the low bit).
    # These matrices are specified separately from the bit simulator.
    swap = ((1, 0, 0, 0), (0, 0, 1, 0), (0, 1, 0, 0), (0, 0, 0, 1))
    out = ((1, 0, 0, 0), (0, 0, 0, 1), (0, 0, 1, 0), (0, 1, 0, 0))
    inward = ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 0, 1), (0, 0, 1, 0))
    for name, u in (("swap", swap), ("out", out), ("in", inward)):
        p = involution_projector(u)
        for x in range(4):
            y, phase = act(x, ((name, (1,), 1),))
            check(phase == 0, "local phase")
            for index in range(4):
                # Spectral calculus gives exp(-i*pi*P) = I - 2P.
                entry = int(index == x) - 2 * p[index][x]
                check(entry == int(index == y), "local propagator")
    # For two distinct leaves of the same fan pulse, commutation of their
    # two CNOTs implies commutation of the affine projectors. Check both
    # directions on all eight basis vectors of the union of the supports.
    for kind in ("out", "in"):
        a, b = (kind, (1,), 1), (kind, (2,), 1)
        for x in range(8):
            check(act(x, (a, b)) == act(x, (b, a)), "fan commutator")
    print("Local identities: 3 exact projector tests, 16 fan commutation checks")


def act(x, pulses):
    """Return basis address and phase exponent modulo 4 for validated pulses."""
    phase = 0
    for kind, leaves, _strength in pulses:
        if kind in ("swap", "bare"):
            x = swap_bits(x, 0, leaves[0])
            # exp(+i*pi*S/2) = i*S for S^2=I. The ordinary swap pulse
            # also includes a local identity term, contributing -i.
            phase += int(kind == "bare")
        elif kind == "out":
            for j in leaves:
                x ^= (x & 1) << j
        elif kind == "in":
            for j in leaves:
                x ^= (x >> j) & 1
        elif kind == "z":
            phase += 2 * ((x >> leaves[0]) & 1)
        else:
            raise Invalid("unsupported edge or pulse")
    return x, phase % 4


def verify(destination, pulses, budget):
    """A certificate uses a destination permutation and a list of triples.

    Each triple has a kind, a tuple of leaves and an integer edge strength.
    The center is implicit. Only the specified exact pulse family is accepted.
    """
    n = len(destination) - 1
    if (n < 1 or any(type(i) is not int for i in destination)
            or sorted(destination) != list(range(n + 1))):
        raise Invalid("bad destination permutation")
    elapsed = 0
    for kind, leaves, strength in pulses:
        if kind not in ("swap", "bare", "out", "in", "z"):
            raise Invalid("unsupported edge or pulse")
        if not leaves or any(type(j) is not int or not 1 <= j <= n for j in leaves):
            raise Invalid("invalid leaf or extra site")
        if len(set(leaves)) != len(leaves):
            raise Invalid("repeated edge")
        if kind in ("swap", "bare", "z") and len(leaves) != 1:
            raise Invalid("pulse requires one leaf")
        if type(strength) is not int or abs(strength) > 1:
            raise Invalid("edge norm exceeded")
        if strength != 1:
            raise Invalid("outside pulse library")
        elapsed += 1 if kind in ("swap", "bare") else 2
    if type(budget) is not int or elapsed > budget:
        raise Invalid("time exceeded")
    for x in range(1 << (n + 1)):
        expected = sum(((x >> j) & 1) << d for j, d in enumerate(destination))
        y, phase = act(x, pulses)
        if y != expected:
            raise Invalid("wrong permutation")
        if phase:
            raise Invalid("nonzero phase")
    return elapsed


def swap_schedule(word):
    return tuple(("swap", (j,), 1) for j in word)


def fan_pair(a, b):
    return (("out", (a, b), 1), ("in", (a, b), 1)) * 2


def finite_checks():
    local_identities()
    print("Serial hub swaps only: exact BFS diameter and constructive route checks")
    print("leaves   permutations   diameter   basis columns checked")
    for n in range(1, 8):
        dist = distances(n)
        checked = columns = 0
        bound = 3 * n // 2
        for destination in permutations(range(n + 1)):
            word = swap_word(destination)
            target = tuple(destination.index(i) for i in range(n + 1))
            result = list(range(n + 1))
            for j in word:
                result[0], result[j] = result[j], result[0]
            check(tuple(result) == target, "cycle order")
            check(dist[target] == len(word) <= bound, "swap count")
            checked += 1
            if n <= 5:
                verify(destination, swap_schedule(word), bound)
                columns += 1 << (n + 1)
        check(checked == len(dist) and max(dist.values()) == bound, "diameter")
        print(f"{n:6d} {checked:14d} {bound:10d} {columns:23d}")
    print("For 6 and 7 leaves only site permutations were replayed.")
    print("Simultaneous two-edge pulses: exchange leaf pairs, preserve the unknown hub")
    for n in (2, 4, 6, 8, 10):
        dest = [0]
        schedule = ()
        for a in range(1, n, 2):
            dest.extend((a + 1, a))
            schedule += fan_pair(a, a + 1)
        elapsed = verify(dest, schedule, 4 * n)
        check(elapsed == 4 * n, "fan time")
        print(f"leaves={n:2d} pairs={n//2} columns={1 << (n+1):4d} time={elapsed:2d}*(pi/2) exact")


def controls():
    swap = ("swap", (1,), 1)
    return {
        "leaf-link": ("unsupported edge or pulse", (0, 2, 1),
                      (("leaf-swap", (1, 2), 1),), 4),
        "ancilla": ("invalid leaf or extra site", (1, 0), (("swap", (2,), 1),), 1),
        "norm": ("edge norm exceeded", (1, 0), (("swap", (1,), 2),), 1),
        "duplicate": ("repeated edge", (0, 1, 2), (("out", (1, 1), 1),), 2),
        "budget": ("time exceeded", (0, 2, 1), fan_pair(1, 2), 7),
        "orientation": ("wrong permutation", (1, 2, 0), swap_schedule((2, 1)), 2),
        "hub": ("wrong permutation", (0, 2, 1), fan_pair(1, 2)[:-1], 8),
        "phase": ("nonzero phase", (1, 0), (swap, ("z", (1,), 1)), 3),
        "scalar": ("nonzero phase", (1, 0), (("bare", (1,), 1),), 1),
        "many-leaves": ("wrong permutation", (0, 2, 1, 4, 3),
                        (("out", (1, 2, 3, 4), 1), ("in", (1, 2, 3, 4), 1))*2, 8),
    }


def main():
    cases = controls()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reject", choices=sorted(cases))
    name = parser.parse_args().reject
    if name:
        try:
            verify(*cases[name][1:])
        except Invalid as error:
            print(f"REJECT {name}: {error}")
            return 1
        print("ERROR: accepted negative control")
        return 2
    finite_checks()
    for name, (reason, dest, pulses, limit) in cases.items():
        try:
            verify(dest, pulses, limit)
        except Invalid as error:
            check(str(error) == reason, f"unexpected failure for {name}: {error}")
            print(f"REJECT {name}: {error}")
        else:
            raise AssertionError(f"accepted {name}")
    print(f"PASS: exact finite checks and {len(cases)} negative controls.")
    print("No asymptotic claim or optimum over general Hamiltonians is certified.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

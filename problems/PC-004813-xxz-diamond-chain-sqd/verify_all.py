#!/usr/bin/env python3
"""Check PC-4813 with integers and rational numbers only. Python 3.8+."""
import os
import sys
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[key] = "1"

from fractions import Fraction as Q
from math import isqrt

if not __debug__:
    raise SystemExit("Run without -O or -OO.")


class Failed(Exception):
    pass


def check(ok, why):
    if not ok:
        raise Failed(why)


def ceildiv(a, b):
    return -((-a) // b)


def geometry(k, tilt=1):
    """Least significant bit at left end. A one is spin up."""
    m = 2*k + 1
    xs = [x for x in range(-m, m+1) for _ in range(2 - x % 2)]
    n = len(xs)
    edges = []
    for i in range(0, n-1, 3):
        l, u, v, r = [1 << j for j in range(i, i+4)]
        edges.extend([(l,u,3), (l,v,1), (u,r,-3), (v,r,-1), (u,v,0)])
    check(n == 6*k+4 and len(edges) == 5*m, "diamond geometry")
    a = (1 << (n//2)) - 1
    l, u, v, r = [1 << i for i in range(n//2-2, n//2+2)]
    names = (a, a ^ u ^ v, a ^ l ^ v, a ^ u ^ r, a ^ l ^ r, a ^ l ^ u ^ v ^ r)

    def weight(s):
        return sum(abs(x) for i, x in enumerate(xs) if ((a ^ s) >> i) & 1)

    def row(s):  # G = 80 times the shifted Hamiltonian
        z = {}
        diagonal = 164*weight(s) + 120
        for i, j, shift in edges:
            if bool(i & s) != bool(j & s):
                z[s ^ i ^ j] = 40
                diagonal -= 40 + tilt*shift
        for j in range(1, n, 3):
            diagonal += 2*tilt*(((s >> (j+1)) & 1) - ((s >> j) & 1))
        z[s] = diagonal
        return z

    return n, names, weight, row


def small_det(G, states, shift):
    """det(H_states + shift I), by the permutation expansion."""
    def rec(i, cols):
        if not cols:
            return 1
        total = 0
        x = states[i]
        for j, y in enumerate(cols):
            a = Q(G[x].get(y, 0), 80) + (shift if x == y else 0)
            if a:
                total += (-1)**j * a * rec(i+1, cols[:j]+cols[j+1:])
        return total
    return rec(0, states)


def below_test(G, states, upper):
    check(small_det(G, states, -upper) < 0, "no negative determinant witness")


def bracket(G, states, low, high):
    # Sylvester's criterion at the lower end, negative determinant at the upper.
    for j in range(1, len(states)+1):
        check(small_det(G, states[:j], -Q(low)) > 0, "Ritz lower bound")
    below_test(G, states, Q(high))
    print("  %s   (%s, %s)" % (''.join(chr(65+NAMES.index(s)) for s in states),
                                low, high))


def selection(G):
    a, b, c, d, e, f = NAMES
    check(NAMES == (31, 47, 55, 79, 87, 103), "bit convention")
    block = [[G[s].get(t, 0) for t in NAMES] for s in NAMES]
    check(block == [
        [0, 40, 40, 40, 0, 0], [40, 0, 40, 40, 0, 0],
        [40, 40, 48, 0, 40, 40], [40, 40, 0, 40, 40, 40],
        [0, 0, 40, 40, 164, 40], [0, 0, 40, 40, 40, 172]], "six-state block")
    check(G[a] == {a: 0, b: 40, c: 40, d: 40}, "first HCI shell")
    check(G[61][61] == 254, "external denominator")
    for x, row in G.items():
        check(row.get(a, 0) - row.get(b, 0) ==
              -40*(int(x == a)-int(x == b)), "singlet residual")
        if x not in NAMES[:4]:
            check(max(abs(row.get(y, 0)) for y in (a, b)) == 0, "HCI leak")
    margin = 1/(Q(10, 11) + 1) - Q(1, 2)
    crossing = 4*Q(51, 20)*margin
    check(margin > 0 and crossing == Q(17, 70) and 0 < crossing < 1,
          "positive complement and crossing")
    print("HCI   A -> ABCD -> ABCD, E = -1/2, max external score = 0")
    print("ABCD -> ABCDE   crossing at coupling squared =", crossing)
    print("Strict Ritz energy enclosures")
    bracket(G, (a, c, d, e), "-0.55135", "-0.55134")
    bracket(G, (a, b, c, d, e), "-0.57394", "-0.57393")
    bracket(G, NAMES, "-0.63896", "-0.63895")
    try:
        below_test(G, (a, c, d, b), Q("-0.55134"))
    except Failed as ex:
        print("Negative control passed. E replaced by B was rejected (%s)." % ex)
    else:
        raise Failed("negative control accepted")


def pd_lower(M):
    """Prove positivity by integer lower bounds on successive Schur complements.

    On the m indices with nonzero pivot column, subtract floor(v_i*v_j/d)
    plus m times the identity. The subtracted matrix dominates v*v^T/d
    because each remainder has magnitude < 1. Only lower triangles are used.
    """
    n = len(M)
    for i in range(n):
        d = M[i][i]
        check(d > 0, "nonpositive lower pivot")
        active = [(j, M[j][i]) for j in range(i+1, n) if M[j][i]]
        for r, (j, v) in enumerate(active):
            row = M[j]
            for l, u in active[:r+1]:
                row[l] -= (v*u) // d
            row[j] -= len(active)
    return n


def core_bounds(G):
    # K is H_10 with two boundary penalties. H_10 and K here use shifted energies.
    K = {x: dict(row) for x, row in G.items()}
    for x in G:
        K[x][x] -= 168*((1-(x & 1)) + (x >> 9))
    check({x for x in K if K[x][x] <= 0} == set(NAMES[:2]), "minimal diagonal")
    check(all(K[x][x] == 0 for x in NAMES[:2]), "diagonal at A,B")
    groups = [[] for _ in range(11)]
    for s, row in G.items():
        w = bin(s).count("1")
        groups[w].append(s)
        for y, val in row.items():
            check(G[y][s] == val and bin(y).count("1") == w, "spin blocks")

    def pd(label, matrix, shift, drop=(), penalty=0, keep=()):
        scale = 10**18
        alpha, beta = Q(shift)*scale, Q(penalty)*scale
        check(alpha.denominator == beta.denominator == 1, "scale")
        total = 0
        for group in groups:
            ids = [x for x in group if x not in drop]
            M = []
            for i, x in enumerate(ids):
                row = [matrix[x].get(y, 0)*(scale//80) for y in ids[:i+1]]
                row[i] += int(alpha) - (int(beta) if x not in keep else 0)
                M.append(row)
            total += pd_lower(M)
        check(total == 1024 - len(drop), "dimension")
        print("  %-30s  %d positive pivots" % (label, total))

    print("Core matrix inequalities, all magnetizations")
    pd("K + 0.7261 I", K, "0.7261")
    pd("K + 0.5 I off A,B", K, "0.5", drop=NAMES[:2])
    for size, pen, shift in [(2, "0.1", "0.791"), (4, "0.2", "0.744"),
                             (6, "0.3", "0.73401")]:
        pd("K - %s Q%d + %s I" % (pen, size, shift), K, shift,
           penalty=pen, keep=NAMES[:size])
    raised = {x: dict(row) for x, row in K.items()}
    raised[61][61] += 160
    pd("K + 2|X><X| + 0.721 I", raised, "0.721")
    pd("H10 + 0.725022 I", G, "0.725022")

    def act(v):
        return {x: sum(h*v[y] for y, h in G[x].items()) for x in v}

    v = {x: int(x in NAMES[:2]) for x in groups[5]}
    for _ in range(100):
        z = act(v)
        v = {x: 1600*v[x] - z[x] for x in v}
    z = act(v)
    upper = Q(sum(v[x]*z[x] for x in v), 80*sum(a*a for a in v.values()))
    check(Q("-0.725022") < upper < Q("-0.725021"), "variational upper")
    print("  H10 trial quotient in (-0.725022, -0.725021)")
    for size, pen, shift, mass in [(2,"0.1","0.791","0.33"),
                                  (4,"0.2","0.744","0.90"),
                                  (6,"0.3","0.73401","0.97")]:
        check(1 - (upper+Q(shift))/Q(pen) > Q(mass), "weight inequality")
    print("All lengths   -0.7261 < E0 < -0.725021, E1 = -0.5")
    print("All lengths   weights on AB > 0.33, ABCD > 0.90, ABCDEF > 0.97")

def rank_mod(rows, p=1009):
    """Lower bound on rational rank via elimination modulo a prime."""
    piv = {}
    for v in rows:
        for i, a in enumerate(v):
            if not a:
                continue
            if i not in piv:
                z = pow(a, -1, p)
                piv[i] = [(x*z) % p for x in v[i:]]
                break
            v[i:] = [(x-a*y) % p for x, y in zip(v[i:], piv[i])]
    return len(piv)


def symmetry(G):
    ids = [x for x in G if bin(x).count("1") == 5]
    d = len(ids)
    ix = {x:i for i,x in enumerate(ids)}
    rows = [[(ix[y],z) for y,z in G[x].items()] for x in ids]
    check(d == 252 and all(1009 % j for j in range(2, 32)), "rank parameters")

    def powers(x):
        v = [int(y == x) for y in ids]
        for _ in range(d):
            yield v
            v = [sum(h*v[j] for j,h in r) % 1009 for r in rows]

    cyclic = rank_mod(powers(NAMES[0]))
    check(cyclic == 252, "A must be cyclic")
    far, flip = [], []
    for x in ids[::47][:3]:
        mat = list(zip(*powers(x)))
        far.extend(list(mat[ix[y]]) for y in ids if bin(x ^ y).count("1") >= 6)
        flip.extend(list(mat[ix[y]]) for y in ids if (x ^ y) & 16)
    ranks = (cyclic, rank_mod(far), rank_mod(flip))
    check(ranks == (252, 248, 251), "commutant tests")
    print("Ten spins, M=0. Modular ranks (cyclic, distance >=6, u flip):", ranks)
    # Repeated weighted-graph color refinement. Only the two twins remain.
    col = {x:G[x][x] for x in ids}
    for _ in range(3):
        key = {x:(col[x], tuple(sorted(col[y] for y in G[x] if x != y))) for x in ids}
        num = {z:i for i,z in enumerate(sorted(set(key.values())))}
        col = {x:num[key[x]] for x in ids}
    check(len(num) == 251 and col[NAMES[0]] == col[NAMES[1]], "twin test")
    print("251 configuration colors. Sole nonsingleton = {A,B}.")
    # Negative control. In the isotropic untilted limit the dimer swap commutes.
    def swap(x):
        return x ^ 48 if bool(x & 16) != bool(x & 32) else x

    def swap_sym(row):
        return all({swap(y):z for y,z in row(x).items()} == row(swap(x)) for x in ids)
    check(swap_sym(geometry(1, 0)[3]) and not swap_sym(G.__getitem__), "rung swap")
    print("Negative control passed. Local swap symmetry only in undistorted control.")


def extra_bond():
    def action(x):
        return x ^ 18 if bool(x & 2) != bool(x & 16) else None
    check(action(NAMES[0]) is None and action(NAMES[1]) == 61, "X identity")
    check(all(action(x) not in NAMES for x in NAMES), "exchange compression")
    w = Q(1, 10000)
    check((Q(".725021")-Q(".721")-2*w)/2 > Q(".0019"), "X weight")
    check(1-(Q(".73401")-Q(".725021")+2*w)/Q(".3") > Q(".969"),
          "perturbed mass")
    check(Q(1, 40)-2*w*Q(237,10) > Q(1, 50), "perturbed sampling gap")
    print("Added exchange up to 1/10000. X weight > 0.0019 and six-state mass > 0.969.")

# Absolute vector scale. No floating point, including error bounds.
SCALE = 10**18
P = 18
STEPS = 237


def window(k):
    """Build the component of A at W <= 10. For k=3 also freeze both ends."""
    n, names, weight, row = geometry(k)
    a = names[0]
    free = (1 << n) - 1
    if k == 3:
        free ^= 1 | (1 << (n-1))
    ids = [a]
    index = {a: 0}
    for x in ids:
        for y in row(x):
            if y not in index and not ((a ^ y) & ~free) and weight(y) <= 10:
                index[y] = len(ids)
                ids.append(y)
    inside, outside = [], {}
    for i, x in enumerate(ids):
        neighbors = []
        rx = row(x)
        for y, g in rx.items():
            if x == y:
                continue
            check(g == 40, "exchange")
            if y in index:
                neighbors.append(index[y])
            else:
                outside.setdefault(y, []).append(i)
        inside.append((rx[x], neighbors))
    check(len(ids) == (196, 628, 756)[k-1], "window size")
    check(all(names[i] in index for i in range(6)), "missing central states")
    return [index[x] for x in names], inside, list(outside.values())


def poly_step(real, imag, inside, boundary, extra=None):
    # tau in [0,1] is time divided by 0.1. Inside generator -i G / 800.
    # Sum over degrees of integrated norm bounds on the full ODE residual.
    # In the full ten-spin simulation only, allow an extra 1/10000 exchange.
    multiplier = 1 if extra is None else 125  # 80/10000 = 1/125
    check(extra is None or not boundary, "extra bond needs full propagation")
    sr, si = real[:], imag[:]
    err = 0
    size = len(inside)
    for j in range(P+1):
        # Compute ||G_out w_j||, using G_out entries equal to 40.
        leak = 0
        for row in boundary:
            x = y = 0
            for i in row:
                x += real[i]
                y += imag[i]
            leak += x*x + y*y
        err += ceildiv(40*(isqrt(leak)+1), 800*(j+1))

        denom = 800*(j+1)*multiplier
        nr, ni = [], []
        tail = 0
        for i, (diag, row) in enumerate(inside):
            x = y = 0
            for b in row:
                x += real[b]
                y += imag[b]
            gr = diag*real[i] + 40*x
            gi = diag*imag[i] + 40*y
            if extra is not None:
                z = extra[i]
                gr = gr*multiplier + (real[z] if z is not None else 0)
                gi = gi*multiplier + (imag[z] if z is not None else 0)
            if j == P:
                tail += gr*gr + gi*gi
            else:
                ar, ai = gi // denom, (-gr) // denom
                nr.append(ar)
                ni.append(ai)
                sr[i] += ar
                si[i] += ai
        if j == P:
            err += ceildiv(isqrt(tail)+1, denom)
        else:
            err += isqrt(2*size)+1
            real, imag = nr, ni
    return sr, si, err


def dynamics(k):
    names, inside, boundary = window(k)
    n = len(inside)
    r, s = [0]*n, [0]*n
    r[names[0]] = SCALE
    err = 0
    for _ in range(STEPS):
        r, s, step_err = poly_step(r, s, inside, boundary)
        err += step_err
    check(err*125 < SCALE, "norm error >= 0.008")
    # Floors of final polynomial magnitudes, in units of 1/10000.
    mag = [(isqrt(x*x+y*y)*10000)//SCALE for x, y in zip(r, s)]
    central = [mag[i] for i in names]
    rest = max(mag[i] for i in range(n) if i not in names)
    a,b,c,d,e,f = central
    gaps = (min(a,c,d,e)-b, b-f, f-rest)
    # Max true amplitude in omitted set in l2 is < 0.008.
    # Subtract two endpoint errors and one unit for the floor.
    check((min(gaps)-1-250)*SCALE > 20000*err and f > 411,
          "insufficient amplitude gaps")
    print("  k=%s  dim=%d  boundary=%d  error < %d/10^6" %
          ("3+" if k == 3 else k, n, len(boundary), err*10**6//SCALE + 1))
    print("    floor(10000 |amplitude|)   A B C D E F other-max   ", *central, rest)
    return n


def finite_shots(smax):
    # Compare each member of a group to each member of the next group.
    # Entire exterior counts as ONE outcome.
    pairs = 4 + 1 + smax-6+1
    check(pairs <= 760, "number of comparisons")
    shots = 40000
    check(1000*760*2499**shots < 2500**shots, "shot failure bound")
    print("Each required amplitude-magnitude gap exceeds 1/50.")
    print("40000 independent shots. Joint failure probability < 1/1000.")




def example(G, added):
    """One reproducible inverse-CDF demonstration with certified rounding."""
    from random import Random
    from bisect import bisect_right
    ids = [x for x in G if bin(x).count("1") == 5]
    ix = {x:i for i,x in enumerate(ids)}
    inside = [(G[x][x], [ix[y] for y in G[x] if x != y]) for x in ids]
    extra = None
    if added:
        extra = [ix[x ^ 18] if bool(x & 2) != bool(x & 16) else None for x in ids]
    real, imag = [0]*len(ids), [0]*len(ids)
    real[ix[NAMES[0]]] = SCALE
    err = 0
    for _ in range(STEPS):
        real, imag, e = poly_step(real, imag, inside, [], extra)
        err += e
    # For any coordinate projection, squared norms differ by <= e(2+e).
    tol = err*(2*SCALE+err)
    total = 0
    cdf = [0]
    for x,y in zip(real,imag):
        total += x*x+y*y
        cdf.append(total << 64)
    counts = {x:0 for x in ids}
    prng = Random(4813)
    for _ in range(40000):
        draw = prng.getrandbits(64)*SCALE**2
        j = bisect_right(cdf, draw)
        check(1 <= j <= len(ids) and cdf[j-1]+(tol << 64) < draw < cdf[j]-(tol << 64),
              "unresolved CDF comparison")
        counts[ids[j-1]] += 1
    top = sorted(ids, key=lambda x:(-counts[x], x))
    check(set(top[:4]) == {NAMES[i] for i in (0,2,3,4)}
          and top[4:6] == [NAMES[1],NAMES[5]], "simulation frequencies")
    print("Illustration only. Ten spins, seed 4813, 40000 draws, lambda =",
          "1/10000" if added else "0")
    print("  counts A B C D E F and largest other:", *(counts[x] for x in NAMES),
          counts[top[6]])


if __name__ == "__main__":
    nspin, NAMES, _, core_row = geometry(1)
    core = {s: core_row(s) for s in range(1 << nspin)}
    selection(core)
    core_bounds(core)
    symmetry(core)
    extra_bond()
    print("Time 237/10. Certified polynomial propagation.")
    finite_shots(max(dynamics(k) for k in (1, 2, 3)))
    example(core, False)
    example(core, True)
    print("PASS")

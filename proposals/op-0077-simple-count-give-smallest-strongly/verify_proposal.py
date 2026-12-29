#!/usr/bin/env python3
"""Verifier for: does N(d) equal the counting bound L(d) for every d >= 3?

N(d) = smallest number of mutually orthogonal product states in C^d x C^d x C^d
such that every orthogonality-preserving measurement on any two parties
together is trivial ("strongest nonlocality").

Run:  python3 -I -B verify_proposal.py              all built-in checks, exit 0 if all pass
      python3 -I -B verify_proposal.py --check FILE exact check of a candidate set

FILE is JSON: {"dims": [dA, dB, dC], "states": [[a, b, c], ...]}.
Each of a, b, c is a list of dA, dB, dC entries. An entry is an integer or a
pair [re, im] of integers (a Gaussian integer). Vectors need no normalisation.

Exactness. Inner products use integer arithmetic. Ranks are computed modulo a
prime P = 1 (mod 4), with i mapped to a square root of -1. This map is a ring
homomorphism from the Gaussian integers, so rank mod P <= true rank. A set
that is ACCEPTED is therefore proved. Where a rank must be shown to be small,
the verifier uses rational arithmetic or exhibits an explicit measurement.
Python 3 standard library only, one thread, no network, no files written.
"""
import json
import sys
from fractions import Fraction
from itertools import product
from math import prod

P = 2147483629          # prime, P = 1 (mod 4); both facts are checked below
COUNT = 0


def ok(cond, text):
    global COUNT
    if not cond:
        print("FAIL", text)
        sys.exit(1)
    COUNT += 1
    print("[%02d] PASS  %s" % (COUNT, text))


# ---------------------------------------------------------------- arithmetic
def is_prime(n):
    if n < 2 or any(n % q == 0 and n != q for q in (2, 3, 5, 7, 11, 13)):
        return False
    d, s = n - 1, 0
    while d % 2 == 0:
        d, s = d // 2, s + 1
    for a in (2, 3, 5, 7):          # deterministic below 3 215 031 751
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def sqrt_minus_one():
    q = 2
    while pow(q, (P - 1) // 2, P) != P - 1:
        q += 1
    return pow(q, (P - 1) // 4, P)


IU = sqrt_minus_one()


def inner(u, v):
    """<u|v> as a pair of integers."""
    re = im = 0
    for (a, b), (c, d) in zip(u, v):
        re += a * c + b * d
        im += a * d - b * c
    return re, im


def rank_mod(rows, cap):
    piv = {}
    for v in rows:
        for c in range(len(v)):
            x = v[c]
            if x:
                base = piv.get(c)
                if base is None:
                    inv = pow(x, P - 2, P)
                    piv[c] = [y * inv % P for y in v]
                    break
                v = [(y - x * z) % P for y, z in zip(v, base)]
        if len(piv) >= cap:
            break
    return len(piv)


def rank_rational(rows):
    piv = {}
    for v in rows:
        v = [Fraction(x) for x in v]
        for c in range(len(v)):
            if v[c]:
                if c not in piv:
                    piv[c] = [y / v[c] for y in v]
                    break
                x = v[c]
                v = [y - x * z for y, z in zip(v, piv[c])]
    return len(piv)


# ---------------------------------------------------------------- the object
class Bad(ValueError):
    pass


def parse(dims, states):
    if not (isinstance(dims, (list, tuple)) and len(dims) == 3
            and all(type(d) is int and d >= 2 for d in dims)):
        raise Bad("dims must be three integers >= 2")
    if not isinstance(states, list) or not states:
        raise Bad("states must be a non-empty list")
    out = []
    for s in states:
        if not isinstance(s, (list, tuple)) or len(s) != 3:
            raise Bad("each state needs three local vectors")
        t = []
        for v, d in zip(s, dims):
            if not isinstance(v, (list, tuple)) or len(v) != d:
                raise Bad("wrong local dimension")
            w = []
            for x in v:
                if type(x) is int:
                    x = (x, 0)
                if not (isinstance(x, (list, tuple)) and len(x) == 2
                        and all(type(y) is int for y in x)):
                    raise Bad("entries must be integers or [re, im]")
                w.append(tuple(x))
            if all(x == (0, 0) for x in w):
                raise Bad("zero vector")
            t.append(w)
        out.append(t)
    return out


def orth_tables(S):
    n = len(S)
    return [[[inner(S[i][X], S[j][X]) == (0, 0) for j in range(n)]
             for i in range(n)] for X in range(3)]


def pair_vectors(S, X, unit):
    """w_i = tensor product of the two local vectors other than party X, mod P."""
    out = []
    for s in S:
        w = [1]
        for Y in range(3):
            if Y != X:
                w = [x * ((a + b * unit) % P) % P for x in w for a, b in s[Y]]
        out.append(w)
    return out


def analyse(dims, states):
    """Return (orthogonal, [(rank, needed, useful pairs)] for BC, AC, AB)."""
    S = parse(dims, states)
    n = len(S)
    O = orth_tables(S)
    if any(not (O[0][i][j] or O[1][i][j] or O[2][i][j])
           for i in range(n) for j in range(i)):
        return False, None
    res = []
    for X in range(3):
        D = prod(dims) // dims[X]
        w, wc = pair_vectors(S, X, IU), pair_vectors(S, X, P - IU)
        rows = [[x * y % P for x in w[i] for y in wc[j]]
                for i in range(n) for j in range(n) if i != j and not O[X][i][j]]
        res.append((rank_mod(rows, D * D - 1), D * D - 1, len(rows) // 2))
    return True, res


def accepted(dims, states):
    orth, res = analyse(dims, states)
    return orth and all(r == need for r, need, _ in res)


# ---------------------------------------------------------------- the bounds
def pairs_needed(D):
    """Fewest unordered useful pairs that can span the D^2-1 traceless operators."""
    return (D * D - 1 + 1) // 2


def counting_bound(dims, real=False):
    Ds = [prod(dims) // d for d in dims]
    need = sum(D * (D + 1) // 2 - 1 if real else pairs_needed(D) for D in Ds)
    n = 2
    while n * (n - 1) < need:       # every pair is useful for at most 2 of 3 cuts
        n += 1
    return n


def zhou_size(a, b, c):
    return 2 * ((a * b + b * c + a * c) - 3 * (a + b + c) + 12)


# ---------------------------------------------------------------- built-in sets
W333 = [
    [[1,0,0],[34,-17,-21],[2,1,-1]],
    [[1,0,0],[12,3,17],[3,2,0]],
    [[0,1,4],[0,3,1],[5,2,0]],
    [[1,-1,1],[1,0,0],[2,-3,1]],
    [[0,2,3],[0,0,1],[2,-5,0]],
    [[1,-2,-3],[1,-4,0],[2,-5,-1]],
    [[1,3,2],[12,3,17],[0,0,1]],
    [[5,4,-1],[13,-18,-6],[5,2,12]],
    [[0,2,-3],[1,0,0],[2,1,-1]],
    [[0,3,-2],[0,1,-3],[29,14,0]],
    [[5,3,-2],[4,1,-3],[14,-29,-1]],
    [[1,-1,1],[0,21,-17],[0,0,1]],
]
W334 = [
    [[1,1,[0,-1]],[3,5,0],[2,1,0,0]],
    [[1,0,-1],[5,-3,-3],[4,-5,3,0]],
    [[2,-1,2],[1,0,0],[14,-28,0,[0,-15]]],
    [[1,0,-1],[6,5,5],[0,0,0,1]],
    [[1,[0,1],1],[0,1,0],[0,0,1,[0,1]]],
    [[1,-1,0],[[2,1],0,2],[2,1,-1,0]],
    [[[2,4],[0,3],[1,-1]],[0,1,-1],[1,-2,0,0]],
    [[0,0,1],[5,-3,-3],[3,-6,-14,[0,14]]],
    [[1,[-1,-1],1],[0,1,0],[2,1,0,0]],
    [[1,[1,1],1],[10,-6,[-10,5]],[2,1,0,0]],
    [[1,-2,-2],[3,5,0],[1,-2,0,0]],
    [[1,2,0],[5,0,-6],[0,0,0,1]],
    [[2,-1,[-2,-1]],[0,1,-1],[0,0,0,1]],
    [[1,[-1,-1],1],[0,0,1],[4,-5,3,0]],
    [[1,1,[-1,1]],[3,5,0],[0,0,1,0]],
]
W335 = [
    [[[6,3],[-32,6],[-4,-31]],[1,-4,0],[0,0,0,1,0]],
    [[[4,1],[2,2],[0,-1]],[[10,12],[4,2],[-4,-7]],[1,-2,0,0,0]],
    [[1,[0,-3],-3],[[1,4],[-4,-7],[0,3]],[0,0,0,1,0]],
    [[0,0,1],[[1,2],0,[0,4]],[2,1,-1,0,0]],
    [[1,0,0],[[1,2],[-2,1],[0,4]],[0,1,0,0,0]],
    [[[1,1],[-2,-2],[0,1]],[4,0,[-2,-1]],[2,1,-1,0,0]],
    [[2,1,0],[4,[1,6],0],[0,0,1,0,0]],
    [[0,2,1],[[1,2],[-4,-2],[0,2]],[1,-2,0,0,0]],
    [[0,1,[0,1]],[0,0,1],[2,1,5,6,[0,-1]]],
    [[[4,2],[-1,-4],[2,8]],[[1,2],[2,-5],[2,1]],[1,-2,0,0,0]],
    [[[42,29],[16,-6],[-5,-4]],[1,-1,0],[0,0,0,0,1]],
    [[0,1,[2,2]],[[24,4],[0,-16],[-11,-8]],[2,1,-1,0,0]],
    [[[9,2],[-36,18],[-20,-37]],[3,1,0],[0,0,0,0,1]],
    [[1,-2,-3],[4,1,-3],[1,0,2,-2,0]],
    [[[10,2],[2,1],2],[1,1,[1,1]],[0,0,0,1,[0,6]]],
    [[1,[-1,2],[2,1]],[1,-3,[1,1]],[0,0,0,0,1]],
    [[[3,2],[0,1],1],[[24,4],[0,-16],[-3,-4]],[2,1,5,0,0]],
]
W344 = [
    [[1,-7,5],[[1,1],[0,1],0,0],[[6,8],[3,4],[15,2],0]],
    [[3,0,-1],[0,3,1,0],[1,-2,0,0]],
    [[[10,1],[-5,33],[-5,7]],[0,0,0,1],[1,[-2,1],[0,1],1]],
    [[1,3,3],[0,17,-3,0],[[2,6],[-2,3],[-4,-3],0]],
    [[[3,1],[0,-1],[1,1]],[[1,1],[0,1],0,[0,1]],[0,0,0,1]],
    [[3,-16,15],[1,[-1,-1],0,3],[2,1,-1,0]],
    [[[2,6],1,[0,2]],[1,0,0,0],[1,-2,0,0]],
    [[[2,1],[-1,1],[-3,-3]],[1,-4,0,0],[0,0,0,1]],
    [[[15,5],[0,-5],[0,49]],[0,0,0,1],[[2,2],[1,-2],[5,2],0]],
    [[1,-2,-3],[4,1,-3,0],[1,-1,1,-1]],
    [[1,0,1],[3,[-3,-3],[-17,-17],-3],[2,1,-1,0]],
    [[[14,4],[2,-3],[0,-5]],[12,3,17,[-15,-12]],[2,1,5,-5]],
    [[5,0,-1],[1,0,0,1],[2,1,-1,0]],
    [[1,-1,-1],[0,0,1,0],[[6,8],[3,4],[15,2],[18,6]]],
    [[1,[1,3],0],[0,0,0,1],[[4,10],[17,-10],[25,10],[30,12]]],
    [[3,2,-3],[1,[-1,-1],0,-1],[2,1,-1,0]],
    [[2,1,1],[3,[-3,-3],[-17,-17],0],[2,1,5,6]],
    [[1,[-2,12],3],[12,3,17,0],[1,-2,0,0]],
]
W444 = [
    [[4,-3,0,0],[0,1,[13,-20],0],[0,0,1,-1]],
    [[9,12,-5,2],[0,0,0,1],[0,2,0,-5]],
    [[23,-11,15,0],[[45,11],0,0,[20,-13]],[0,0,0,1]],
    [[0,0,0,1],[0,1,0,[0,1]],[0,5,0,2]],
    [[0,15,11,0],[[21,36],[13,20],[40,-26],0],[0,0,1,1]],
    [[0,1,0,-6],[0,1,0,[0,-1]],[15,-7,0,0]],
    [[23,-11,15,-50],[[21,36],[13,20],-1,0],[0,0,1,0]],
    [[25,-20,-53,0],[0,0,0,1],[7,15,47,6]],
    [[0,6,0,1],[0,0,0,1],[47,0,-7,0]],
    [[6,8,0,1],[0,0,1,0],[[2,1],0,[-2,-5],[2,5]]],
    [[23,-11,15,0],[0,1,[13,-20],0],[0,0,1,1]],
    [[0,0,1,0],[[21,36],[13,20],[40,-26],0],[2,[1,-2],0,0]],
    [[2,0,0,-9],[1,0,-2,0],[0,1,0,0]],
    [[4,-3,0,0],[2,[1,-4],1,0],[7,15,0,0]],
    [[0,0,0,1],[2,0,1,0],[[5,2],0,0,[-1,-2]]],
    [[0,0,1,0],[0,1,[13,-20],0],[[4,8],-8,[-9,2],[9,-2]]],
    [[9,12,0,2],[[2,2],0,[-21,36],0],[0,1,0,0]],
    [[0,0,0,1],[1,0,[21,-36],0],[[8,9],0,[0,34],[0,29]]],
    [[0,0,1,0],[[20,13],[-36,-21],0,[-45,11]],[1,5,-2,2]],
    [[[11,26],[23,23],[0,-23],0],[0,2,[0,1],0],[0,0,1,1]],
    [[53,0,25,0],[0,0,0,1],[2,0,1,0]],
]
W555 = [
    [[0,0,0,0,1],[[20,13],[0,-1],[-20,-13],0,0],[0,0,1,0,0]],
    [[0,3,0,0,-1],[2,0,4,0,1],[0,0,0,0,1]],
    [[4,-3,0,0,0],[0,1,[13,-20],0,0],[0,0,1,-1,0]],
    [[9,12,-5,2,0],[0,0,0,1,0],[0,2,0,-5,0]],
    [[0,0,0,0,1],[0,0,0,1,0],[0,0,0,1,0]],
    [[0,0,0,0,1],[2,-1,2,0,0],[0,1,0,0,0]],
    [[0,1,0,-6,0],[0,1,0,[0,-1],0],[15,-7,0,0,0]],
    [[1,0,0,0,0],[0,0,1,0,0],[0,0,0,0,1]],
    [[1,0,0,0,0],[0,0,0,0,1],[1,0,0,0,0]],
    [[0,0,[1,1],1,2],[0,0,0,0,1],[0,1,-2,0,0]],
    [[0,0,1,[1,-1],0],[0,0,0,0,1],[1,0,0,2,0]],
    [[2,0,[1,1],1,2],[0,0,0,0,1],[0,2,1,0,0]],
    [[0,0,0,0,1],[2,0,2,0,1],[1,0,0,2,0]],
    [[0,0,0,1,0],[0,1,0,[0,-1],0],[0,0,0,0,1]],
    [[0,0,[1,1],2,3],[0,0,0,0,1],[2,0,0,-1,0]],
    [[1,1,-1,0,0],[0,1,0,0,0],[0,0,0,0,1]],
    [[0,1,0,0,0],[0,0,0,0,1],[5,8,4,5,0]],
    [[0,0,0,1,0],[2,0,1,0,0],[[5,2],0,0,[-1,-2],0]],
    [[0,1,0,-6,0],[1,0,0,0,-2],[0,0,0,0,1]],
    [[0,12,-1,2,0],[2,0,-1,0,0],[0,0,0,0,1]],
    [[0,0,1,0,0],[1,0,0,0,0],[[2,4],-4,0,[9,-2],0]],
    [[0,0,1,0,0],[0,0,0,1,0],[0,0,0,0,1]],
    [[0,0,0,1,0],[1,0,-2,0,0],[[5,2],0,0,[-1,-2],0]],
    [[25,-20,-53,0,0],[0,0,0,1,0],[7,15,47,6,0]],
    [[0,0,0,0,1],[1,0,0,0,-2],[1,0,0,2,-10]],
    [[0,0,0,0,1],[0,[13,20],-1,0,0],[0,0,1,0,0]],
    [[0,1,0,-6,0],[0,1,0,[0,1],0],[15,-7,0,0,0]],
    [[23,-11,15,-50,0],[[21,36],[13,20],-1,0,0],[0,0,1,0,0]],
    [[1,0,0,0,0],[0,0,0,2,1],[0,0,0,0,1]],
    [[0,0,0,1,0],[1,0,[21,-36],0,0],[[8,9],0,[0,34],[0,29],0]],
    [[0,0,0,0,1],[0,0,0,1,0],[[9,1],0,47,0,47]],
    [[0,1,0,0,0],[0,0,0,0,1],[2,-2,-1,2,0]],
    [[0,0,0,0,1],[0,1,0,0,0],[0,0,0,0,1]],
    [[11,23,0,0,0],[1,0,0,0,0],[0,0,1,-1,0]],
    [[7,0,[-2,-2],-2,-4],[0,0,0,0,1],[0,2,1,0,0]],
    [[4,-3,0,0,0],[2,[1,-4],1,0,0],[7,15,0,0,0]],
    [[0,0,1,0,0],[[20,13],[-36,-21],0,[-45,11],0],[1,5,-2,2,0]],
    [[1,-2,-1,0,0],[0,1,0,0,0],[0,0,0,0,1]],
    [[0,0,1,0,0],[0,0,0,0,1],[0,0,0,0,1]],
    [[0,0,1,0,0],[0,1,[13,-20],0,0],[[4,8],-8,[-9,2],[9,-2],0]],
    [[0,0,0,0,1],[0,1,0,0,0],[1,0,0,2,0]],
    [[6,8,0,1,0],[0,1,0,0,0],[0,0,1,-1,0]],
    [[0,5,12,-24,15],[0,0,1,0,0],[0,0,0,0,1]],
    [[0,0,0,1,0],[0,1,0,[0,1],0],[0,0,0,0,1]],
    [[0,0,[1,1],-1,0],[0,0,0,0,1],[1,0,0,0,0]],
    [[1,0,0,0,0],[0,0,0,0,1],[0,0,0,1,0]],
    [[0,0,0,0,1],[28,22,-17,9,0],[0,1,0,0,0]],
    [[0,0,0,0,1],[2,1,0,0,0],[2,0,0,-1,0]],
    [[0,0,0,0,1],[0,0,0,1,0],[47,0,-7,0,[-2,1]]],
    [[0,0,2,1,0],[0,0,1,0,0],[0,0,0,0,1]],
    [[53,0,25,0,0],[0,0,0,1,0],[2,0,1,0,0]],
    [[[11,26],[23,23],[0,-23],0,0],[0,2,[0,1],0,0],[0,0,1,1,0]],
    [[0,0,0,0,1],[1,0,0,0,-2],[2,0,0,4,1]],
    [[0,0,0,0,1],[0,2,1,-3,0],[0,1,0,0,0]],
    [[23,-11,15,0,0],[0,1,[13,-20],0,0],[0,0,1,1,0]],
    [[[23,23],[-26,-11],0,0,0],[0,0,0,0,1],[0,1,-2,0,0]],
    [[1,0,0,0,0],[[1,4],-2,0,0,0],[1,0,0,0,0]],
    [[0,6,0,1,0],[0,0,0,1,0],[47,0,-7,0,0]],
    [[2,0,0,-9,0],[1,0,-2,0,0],[0,1,0,0,0]],
    [[0,0,[1,1],0,-1],[0,0,0,0,1],[0,1,0,0,0]],
    [[1,0,0,0,0],[5,0,0,-1,2],[0,0,0,0,1]],
    [[1,0,0,0,0],[1,0,0,1,-2],[0,0,0,0,1]],
    [[0,1,0,0,0],[0,0,0,1,0],[0,0,0,0,1]],
    [[0,0,1,0,0],[[21,36],[13,20],[40,-26],0,0],[2,[1,-2],0,0,0]],
    [[0,0,0,0,1],[4,0,-5,0,2],[1,0,0,2,0]],
    [[1,0,1,0,0],[0,1,0,0,0],[0,0,0,0,1]],
    [[0,0,1,[1,-1],[-1,1]],[0,0,0,0,1],[2,0,-2,-1,0]],
    [[1,0,0,0,0],[[2,8],-5,[1,4],0,0],[0,1,0,0,0]],
    [[11,23,0,0,0],[1,0,0,0,0],[0,0,1,1,0]],
]

# Table I of arXiv:2608.12785v1 (14 states, three qutrits)
G14 = [list(t) for t in zip(
    [[0,-1,2],[1,0,0],[0,2,-1],[0,1,0],[1,2,1],[1,0,0],[1,-1,1],[1,0,-1],[0,0,1],[1,0,-1],[1,-1,-2],[1,-1,1],[1,1,0],[0,1,0]],
    [[0,0,1],[1,-1,-2],[1,0,0],[0,-1,2],[1,0,-1],[1,-1,1],[1,0,0],[1,0,-1],[0,1,0],[1,1,0],[1,-1,1],[0,2,-1],[1,2,1],[0,1,0]],
    [[1,0,0],[2,1,-1],[2,1,-1],[0,1,0],[1,0,2],[1,3,0],[3,-1,5],[0,1,1],[1,1,0],[-1,1,-1],[0,0,1],[0,0,1],[0,1,1],[1,0,0]])]


def shi19():
    """Eq. (2) of Shi et al., Quantum 6, 619 (2022)."""
    xi, eta = ([1, 1, 0], [1, -1, 0]), ([0, 1, 1], [0, 1, -1])
    e0, e2, S = [1, 0, 0], [0, 0, 1], []
    for i, j in ((0, 1), (1, 0), (1, 1)):
        x, h = xi[j], eta[i]
        S += [[x, e0, h], [x, h, e2], [e2, x, h], [h, e2, x], [h, x, e0], [e0, h, x]]
    return S + [[[1, 1, 1]] * 3]


def zhou48():
    """Eq. (13) of Zhou, Gao and Yan, Phys. Rev. A 106, 052209 (2022), d = 4."""
    base = [((0,), (1,), (2, 3)), ((0,), (2,), (1, 2)), ((0,), (3,), (0, 2)),
            ((1,), (0,), (0, 1)), ((1,), (3,), (2, 3)), ((2,), (3,), (1, 2)),
            ((3,), (0,), (2, 3)), ((3,), (1,), (0, 1))]
    S = []
    for t in base:
        for c in range(3):
            for sg in (1, -1):
                s = []
                for x in t[c:] + t[:c]:
                    v = [0] * 4
                    v[x[0]] = 1
                    if len(x) == 2:
                        v[x[1]] = sg
                    s.append(v)
                S.append(s)
    return S


def che13():
    """Eq. (3) of arXiv:2106.08699v2: psi_0 ... psi_12."""
    z, o, t, m, k = [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, -1, 0], [0, 1, -1]
    return [[o, z, m], [z, m, o], [m, o, z], [o, t, k], [t, k, o], [k, o, t],
            [t, z, k], [k, t, z], [z, k, t], [z, t, m], [m, z, t], [t, m, z],
            [[1, 1, 1]] * 3]


def int_rank_real(S, X):
    """Exact rational rank of the operator family for real integer states."""
    O, n = orth_tables(parse([len(v) for v in S[0]], S)), len(S)
    Y, Z = [k for k in range(3) if k != X]
    w = [[a * b for a in s[Y] for b in s[Z]] for s in S]
    return rank_rational([[a * b for a in w[i] for b in w[j]]
                          for i in range(n) for j in range(n)
                          if i != j and not O[X][i][j]])


# ---------------------------------------------------------------- main
def self_test():
    print("== arithmetic ==")
    ok(is_prime(P) and P % 4 == 1 and IU * IU % P == P - 1,
       "P = %d is prime, P = 1 mod 4, and i maps to a square root of -1" % P)

    print("== counting bound L(d): least n with n(n-1) >= 3*ceil((d^4-1)/2) ==")
    ok([counting_bound((d,) * 3) for d in (3, 4, 5, 6)] == [12, 21, 32, 45],
       "L(3), L(4), L(5), L(6) = 12, 21, 32, 45")
    ok([counting_bound(t) for t in ((3, 3, 4), (3, 3, 5), (3, 4, 4))] == [15, 17, 17],
       "unequal dimensions: 15 for 3x3x4, 17 for 3x3x5, 17 for 3x4x4")
    ok(all(2 * counting_bound((d,) * 3) ** 2 >= 3 * (d ** 4 - 1)
           and (counting_bound((d,) * 3) - 2) ** 2 * 2 < 3 * d ** 4
           for d in range(3, 200)),
       "sqrt(3/2)*sqrt(d^4-1) <= L(d) < sqrt(3/2)*d^2 + 2 for 3 <= d < 200")
    ok(all(counting_bound((d,) * 3) > d * d + 1 for d in range(3, 200)),
       "L(d) is larger than d^2+1, the exact minimum with entangled states")
    ok(all(zhou_size(d, d, d) == 6 * d * d - 18 * d + 24 for d in range(4, 200))
       and zhou_size(4, 4, 4) == 48 and zhou_size(5, 5, 5) == 84,
       "published product sets have 6d^2-18d+24 states: 48 for d=4, 84 for d=5")
    ok(counting_bound((3, 3, 5), real=True) == 18 and counting_bound((3, 3, 3), real=True) == 12,
       "real amplitudes need at least 18 states in 3x3x5, and at least 12 in 3x3x3")

    print("== parity step for 3x4x4 with 17 states ==")
    n, need = 17, [pairs_needed(16), pairs_needed(12), pairs_needed(12)]
    ok(sum(need) == n * (n - 1) and n * (n - 1) // 2 - need[0] == 8 and 2 * 8 < n,
       "17 states force exactly 8 A-orthogonal pairs, so one state has no A-orthogonal partner")
    ok(2 * need[0] - 2 == 254 and 254 < 16 * 16 - 1,
       "that state costs two dimensions: rank <= 254 < 255, so 17 is impossible and 18 is the bound")

    print("== new explicit sets (exact) ==")
    for name, dims, S, size in (("3x3x3", (3, 3, 3), W333, 12), ("3x3x4", (3, 3, 4), W334, 15),
                                ("3x3x5", (3, 3, 5), W335, 17), ("3x4x4", (3, 4, 4), W344, 18),
                                ("4x4x4", (4, 4, 4), W444, 21)):
        orth, res = analyse(dims, S)
        ok(orth and len(S) == size and all(r == q for r, q, _ in res),
           "%s: %d orthogonal product states, ranks %s, useful pairs %s"
           % (name, size, "/".join(str(r) for r, _, _ in res), "/".join(str(u) for _, _, u in res)))
    ok(all(type(x) is int for s in W333 for v in s for x in v),
       "the 12-state set for 3x3x3 is real")
    ok(any(type(x) is not int for s in W335 for v in s for x in v) and len(W335) < 18,
       "the 17-state set for 3x3x5 is complex and beats every real set")

    orth, res = analyse((5, 5, 5), W555)
    ok(orth and len(W555) == 69 < zhou_size(5, 5, 5) and all(r == q for r, q, _ in res),
       "5x5x5: 69 orthogonal product states, ranks %s, so 32 <= N(5) <= 69"
       % "/".join(str(r) for r, _, _ in res))
    slack = {d: L * (L - 1) - 3 * pairs_needed(d * d) for d in range(3, 11)
             for L in [counting_bound((d,) * 3)]}
    ok(list(slack.values()) == [12, 36, 56, 36, 60, 18, 60, 6], "slack of the bound for d = 3..10: 12 36 56 36 60 18 60 6")

    print("== published sets (exact) ==")
    ok(len(shi19()) == 19 and accepted((3, 3, 3), shi19()), "19-state set of Quantum 6, 619 is accepted")
    ok(len(zhou48()) == 48 and accepted((4, 4, 4), zhou48()), "48-state set of PRA 106, 052209 is accepted")
    ok(accepted((3, 3, 3), G14), "14-state set of arXiv:2608.12785 is accepted")
    ok(accepted((3, 3, 3), [s for k, s in enumerate(G14) if k != 13]),
       "the same set without state 14 is accepted, so 14 is not the smallest size")

    print("== negative controls (all must be rejected) ==")
    ok(not any(accepted((3, 3, 3), W333[:k] + W333[k + 1:]) for k in range(12)),
       "3x3x3: every 11-state subset of the 12-state set is rejected")
    ok(not accepted((3, 3, 4), W334[1:]), "3x3x4: 14 of the 15 states are rejected")
    ok(not accepted((3, 3, 5), W335[1:]), "3x3x5: 16 of the 17 states are rejected")
    ok(not accepted((3, 4, 4), W344[1:]), "3x4x4: 17 of the 18 states are rejected")
    ok(not accepted((4, 4, 4), W444[1:]), "4x4x4: 20 of the 21 states are rejected")
    T = [[list(v) for v in s] for s in W333]
    T[5][0][0] += 1
    ok(analyse((3, 3, 3), T)[0] is False, "adding 1 to one amplitude of state 6 breaks orthogonality")
    ok(analyse((3, 3, 3), W333 + W333[:1])[0] is False, "a repeated state is rejected")
    basis = [[[int(k == x) for k in range(3)] for x in t] for t in product(range(3), repeat=3)]
    orth, res = analyse((3, 3, 3), basis)
    ok(orth and [r for r, _, _ in res] == [72, 72, 72],
       "the computational basis has 27 states but rank 72, not 80")
    # |00><00| on BC is an explicit nontrivial orthogonality-preserving effect for it
    good = all(not (s[0] == t[0] and s[1][0] * s[2][0] * t[1][0] * t[2][0])
               for i, s in enumerate(basis) for t in basis[:i])
    ok(good, "for that basis |00><00| on BC preserves orthogonality and is not proportional to 1")
    C = che13()
    orth, res = analyse((3, 3, 3), C)
    ok(orth and len(C) == 13 and [int_rank_real(C, X) for X in range(3)] == [73, 73, 73],
       "the 13 states of arXiv:2106.08699 Eq. (3) have exact rank 73, so a nontrivial measurement exists")
    pad = [[v + [0] for v in s] for s in G14]
    pad += [[[int(k == x) for k in range(4)] for x in t]
            for t in product(range(4), repeat=3) if max(t) == 3]
    orth, res = analyse((4, 4, 4), pad)
    ok(orth and len(pad) == 51 and not all(r == q for r, q, _ in res),
       "padding the 14-state set to 4x4x4 gives 51 orthogonal states and is rejected")
    bad = 0
    for dims, st in (((3, 3), W333), ((3, 3, 3), []), ((3, 3, 4), W333),
                     ((3, 3, 3), [[[0, 0, 0], [1, 0, 0], [1, 0, 0]]]),
                     ((3, 3, 3), [[[0.5, 0, 0], [1, 0, 0], [1, 0, 0]]])):
        try:
            analyse(dims, st)
        except Bad:
            bad += 1
    ok(bad == 5, "five malformed inputs are refused")
    print("ALL %d CHECKS PASSED" % COUNT)
    print("The question for all d is not decided by this program. The first open case is d = 5.")


def check_file(path):
    with open(path) as f:
        obj = json.load(f)
    try:
        dims, states = obj["dims"], obj["states"]
        orth, res = analyse(dims, states)
    except (Bad, KeyError, TypeError) as e:
        print("REJECTED: malformed input:", e)
        return 2
    n, L = len(states), counting_bound(dims)
    print("dims", dims, "states", n, "counting bound", L)
    if not orth:
        print("REJECTED: the states are not mutually orthogonal")
        return 1
    for cut, (r, need, u) in zip(("BC", "AC", "AB"), res):
        print("joint party %s: rank %d of %d, useful pairs %d" % (cut, r, need, u))
    if not all(r == need for r, need, _ in res):
        print("REJECTED: some joint party has no certificate of triviality")
        return 1
    print("ACCEPTED: only trivial orthogonality-preserving joint measurements exist")
    if dims[0] == dims[1] == dims[2]:
        print("this proves N(%d) <= %d; the bound is reached: %s" % (dims[0], n, n == L))
    return 0


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--check":
        sys.exit(check_file(sys.argv[2]))
    if len(sys.argv) != 1:
        print(__doc__)
        sys.exit(2)
    self_test()

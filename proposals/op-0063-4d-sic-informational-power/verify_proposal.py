#!/usr/bin/env python3
"""Exact and certified checks for the four-dimensional SIC entropy question.

Standard library only, single thread. No floating-point number decides a check.
Default run:       python3 -I verify_proposal.py
Test a candidate:  python3 -I verify_proposal.py --candidate FILE
FILE is JSON: four entries [re, im]; each number is an integer or a string "p/q".

Numbers live in K(i), K = Q(x), x^4 = 4x^2 + 1, x > 0, so x^2 = 2 + sqrt(5).
An element of K is a 4-tuple of rationals (coefficients of 1, x, x^2, x^3).
"""
import json, sys
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import isqrt

THRESHOLD = F(23795273174, 10**10)            # nats; the number in the question
BENCH = (60207792, 39006652, -65044214, 24955025)   # best known state, unnormalised

# ---------------------------------------------------------------- field K(i)
def kadd(a, b): return tuple(p + q for p, q in zip(a, b))
def kneg(a): return tuple(-p for p in a)
def kmul(a, b):
    c = [0] * 7
    for i, p in enumerate(a):
        if p:
            for j, q in enumerate(b):
                c[i + j] += p * q
    for d in (6, 5, 4):                       # x^d = 4 x^(d-2) + x^(d-4)
        c[d - 2] += 4 * c[d]; c[d - 4] += c[d]
    return tuple(c[:4])
K0, K1, KX = (0, 0, 0, 0), (1, 0, 0, 0), (0, 1, 0, 0)
def cadd(a, b): return (kadd(a[0], b[0]), kadd(a[1], b[1]))
def cneg(a): return (kneg(a[0]), kneg(a[1]))
def cmul(a, b):
    return (kadd(kmul(a[0], b[0]), kneg(kmul(a[1], b[1]))),
            kadd(kmul(a[0], b[1]), kmul(a[1], b[0])))
def conj(a): return (a[0], kneg(a[1]))
def cnum(re, im=0): return ((re, 0, 0, 0), (im, 0, 0, 0))
C0 = (K0, K0)
def dot(u, v):                                # <u|v>
    s = C0
    for a, b in zip(u, v): s = cadd(s, cmul(conj(a), b))
    return s
def abs2(a): return kadd(kmul(a[0], a[0]), kmul(a[1], a[1]))

SYM = {'1': cnum(1), '-1': cnum(-1), 'i': cnum(0, 1), '-i': cnum(0, -1), 'x': (KX, K0)}
ROWS = """x 1 1 1|x 1 -1 -1|x -1 1 -1|x -1 -1 1
i x 1 -i|i x -1 i|-i x 1 i|-i x -1 -i
i i x -1|i -i x 1|-i i x 1|-i -i x -1
i 1 -i x|i -1 i x|-i 1 i x|-i -1 -i x"""
SIC = [tuple(SYM[t] for t in r.split()) for r in ROWS.replace('\n', '|').split('|')]
NORM = (3, 0, 1, 0)                           # x^2 + 3 = 5 + sqrt5

def is_sic(vs):
    """16 vectors, equal norm N, |<u|v>|^2 = N^2/5, sum |v><v| = 4N I."""
    if len(vs) != 16: return False
    if any(dot(v, v) != (NORM, K0) for v in vs): return False
    n2 = kmul(NORM, NORM)
    for u, v in combinations(vs, 2):
        if tuple(5 * t for t in abs2(dot(u, v))) != n2: return False
    for a in range(4):
        for b in range(4):
            s = C0
            for v in vs: s = cadd(s, cmul(v[a], conj(v[b])))
            if s != ((tuple(4 * t for t in NORM), K0) if a == b else C0): return False
    return True

def det(m):
    if len(m) == 1: return m[0][0]
    s = C0
    for j, e in enumerate(m[0]):
        if e == C0: continue
        t = cmul(e, det([r[:j] + r[j + 1:] for r in m[1:]]))
        s = cadd(s, t if j % 2 == 0 else cneg(t))
    return s

# ------------------------------------------------- monomial symmetries of SIC
UNITS = [SYM[t] for t in ('1', 'i', '-1', '-i')]
def ray(v):
    """Representative of v up to a power of i: the entry x is made +x."""
    for u in UNITS:
        w = tuple(cmul(u, t) for t in v)
        if (KX, K0) in w: return w
    return None
INDEX = {ray(v): k for k, v in enumerate(SIC)}
def symmetries():
    out = {}
    for p in permutations(range(4)):
        for ph in product(range(4), repeat=3):
            f = (UNITS[0],) + tuple(UNITS[k] for k in ph)
            im = tuple(INDEX.get(ray(tuple(cmul(f[k], v[p[k]]) for k in range(4)))) for v in SIC)
            if None not in im and len(set(im)) == 16: out[im] = (p, (0,) + ph)
    return out
def compose(a, b): return tuple(a[k] for k in b)
def order(a):
    e = tuple(range(16)); g, n = a, 1
    while g != e: g, n = compose(a, g), n + 1
    return n
def find_z4xz4(group):
    """Two commuting elements of order 4 that act regularly on the 16 states."""
    o4 = [g for g in group if order(g) == 4]
    for a, b in combinations(o4, 2):
        if compose(a, b) != compose(b, a): continue
        s = set(); ga = tuple(range(16))
        for _ in range(4):
            gb = ga
            for _ in range(4): s.add(gb); gb = compose(b, gb)
            ga = compose(a, ga)
        if len(s) == 16 and {g[0] for g in s} == set(range(16)): return a, b, s
    return None
def twirl_is_scalar(sub, table):
    """Sum over the subgroup of U E_ab U^* equals (|sub|/4) delta_ab I."""
    for a in range(4):
        for b in range(4):
            acc = {}
            for g in sub:
                p, ph = table[g]              # (Uv)_k = f_k v_p(k), so U e_a = f_k e_k, p(k)=a
                r, c = p.index(a), p.index(b)
                acc[r, c] = cadd(acc.get((r, c), C0), cmul(UNITS[ph[r]], conj(UNITS[ph[c]])))
            for r in range(4):
                for c in range(4):
                    want = cnum(len(sub) // 4) if (a == b and r == c) else C0
                    if acc.get((r, c), C0) != want: return False
    return True

# ------------------------------------------------------- certified enclosures
Q = 10**45
def down(f): return F((f.numerator * Q) // f.denominator, Q)
def up(f): return -down(-f)
_s5 = isqrt(5 * Q * Q); S5 = (F(_s5, Q), F(_s5 + 1, Q))
_xl = isqrt((2 * Q + _s5) * Q); _xh = isqrt((2 * Q + _s5 + 1) * Q) + 1
XI = (F(_xl, Q), F(_xh, Q))
assert XI[0]**2 < 2 + S5[0] and XI[1]**2 > 2 + S5[1]
def enclose(a):
    lo = hi = F(a[0])
    for k in (1, 2, 3):
        c = F(a[k]); l, h = XI[0]**k, XI[1]**k
        lo += c * (l if c >= 0 else h); hi += c * (h if c >= 0 else l)
    return down(lo), up(hi)
def log_small(y):
    """Enclose ln y for 1 <= y <= 2: 2 atanh(z), z = (y-1)/(y+1) <= 1/3."""
    z = (y - 1) / (y + 1); zl, zh = down(z), up(z); lo = hi = F(0); pl, ph = zl, zh; n = 48
    for k in range(n):
        lo += down(pl / (2 * k + 1)); hi += up(ph / (2 * k + 1))
        pl, ph = down(pl * zl * zl), up(ph * zh * zh)
    return 2 * lo, 2 * (hi + up(ph * F(9, 8)))   # tail <= z^(2n+1)/(1-z^2)
LN2 = log_small(F(2))
def log_iv(y):
    y = F(y); assert y > 0; e = 0
    while y >= 2: y /= 2; e += 1
    while y < 1: y *= 2; e -= 1
    l, h = log_small(y); a, b = sorted((e * LN2[0], e * LN2[1])); return l + a, h + b
def eta(iv):
    """Enclose -p ln p for p in iv, a very narrow interval in [0, 1/4]."""
    l, h = max(iv[0], F(0)), iv[1]
    assert h < F(1, 3)                         # -p ln p increases on [0, 1/e]
    f = lambda p: (F(0), F(0)) if p == 0 else (-p * log_iv(p)[1], -p * log_iv(p)[0])
    return f(l)[0], f(h)[1]
def probabilities(psi, vs=SIC):
    """Exact numerators in K and the exact common denominator 4 N <psi|psi>."""
    n = dot(psi, psi); assert n[1] == (0, 0, 0, 0) and n[0] != K0
    return [abs2(dot(v, psi)) for v in vs], tuple(4 * t for t in kmul(NORM, n[0]))
def entropy(psi):
    nums, den = probabilities(psi); d = enclose(den); lo = hi = F(0)
    for a in nums:
        l, h = enclose(a); e = eta((max(l, F(0)) / d[1], h / d[0])); lo += e[0]; hi += e[1]
    return down(lo), up(hi)
def coincidence_ok(psi):
    """10 * sum(num^2) = den^2, i.e. sum p^2 = 1/10; and sum(num) = den."""
    nums, den = probabilities(psi); s = K0; t = K0
    for a in nums: s = kadd(s, kmul(a, a)); t = kadd(t, a)
    return t == den and tuple(10 * c for c in s) == kmul(den, den)
def show(f, k=13):
    s = '-' if f < 0 else ''; n = abs(f.numerator) * 10**k // f.denominator
    return f"{s}{n // 10**k}.{n % 10**k:0{k}d}"

# ---------------------------------------------------------------- small cases
def small_cases():
    # d = 2: tetrahedron on the Bloch sphere, input antipodal to one vertex.
    T = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    m = tuple(-t for t in T[0])                # p = (1 + m.t/3)/4
    p2 = sorted((1 + F(sum(a * b for a, b in zip(m, t)), 3)) / 4 for t in T)
    # d = 3: Hesse SIC (0,1,-w^k) and cyclic shifts, input e_1; numbers a + b w.
    S3 = []
    for k in range(3):
        w = [(1, 0), (0, 1), (-1, -1)][k]; mw = (-w[0], -w[1])
        for s in range(3):
            v = [(0, 0), (1, 0), mw]; S3.append(tuple(v[(j - s) % 3] for j in range(3)))
    n = lambda z: z[0]**2 - z[0] * z[1] + z[1]**2
    mul = lambda a, b: (a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0] - a[1]*b[1])
    cj = lambda a: (a[0] - a[1], -a[1])
    def ip(u, v):
        t = [mul(cj(a), b) for a, b in zip(u, v)]; return (sum(a for a, _ in t), sum(b for _, b in t))
    eq = all(n(ip(u, v)) == 1 for u, v in combinations(S3, 2)) and all(ip(v, v) == (2, 0) for v in S3)
    p3 = sorted(F(n(v[0]), 6) for v in S3)
    return p2 == [0] + [F(1, 3)] * 3, eq and p3 == [0] * 3 + [F(1, 6)] * 6

# ------------------------------------------------------------------ interface
def load(path):
    data = json.load(open(path)); assert len(data) == 4
    q = [(F(a), F(b)) for a, b in data]; assert any(a or b for a, b in q)
    return tuple(cnum(a, b) for a, b in q)
def candidate(path):
    lo, hi = entropy(load(path)); print(f"H in [{show(lo)}, {show(hi)}] nats (display truncated)")
    if hi < THRESHOLD: print("COUNTEREXAMPLE: H < 2.3795273174, the answer is NO"); return 0
    print("not a counterexample"); return 1

def main():
    bad = []
    def check(name, ok, info=''):
        print(('PASS ' if ok else 'FAIL ') + name + (f'  [{info}]' if info else ''))
        if not ok: bad.append(name)
    print('-- the measurement')
    check('16 states: equal norm, overlaps 1/5, resolution of identity', is_sic(SIC))
    minors = sum(det([list(v) for v in c]) != C0 for c in combinations(SIC, 4))
    check('every 4 of the 16 states are linearly independent', minors == 1820, f'{minors}/1820')
    table = symmetries(); z = find_z4xz4(sorted(table))
    check('Z4 x Z4 symmetry acts regularly on the 16 states', z is not None, f'{len(table)} monomial symmetries')
    check('orbit average of every operator is a multiple of I', z is not None and twirl_is_scalar(z[2], table))
    cc = [INDEX.get(ray(tuple(conj(t) for t in v))) for v in SIC]
    check('complex conjugation permutes the 16 states', None not in cc and len(set(cc)) == 16)
    print('-- best known state')
    psi = tuple(cnum(a) for a in BENCH); lo, hi = entropy(psi); l10 = log_iv(10); l16 = log_iv(16)
    check('sum p = 1 and sum p^2 = 1/10 exactly', coincidence_ok(psi))
    check('0 <= H(best) - 2.3795273174 < 4e-11 nats', THRESHOLD < lo and hi < THRESHOLD + F(4, 10**11), show(hi))
    wl, wh = l16[0] - hi, l16[1] - THRESHOLD
    check('W >= 0.3930614048 nats', wl > F(3930614048, 10**10), show(wl))
    check('W >= 0.56706 bits', wl / LN2[1] > F(56706, 10**5), show(wl / LN2[1]))
    check('H(best) in bits rounds to the published 3.433', F(34325, 10**4) < lo / LN2[1] and hi / LN2[0] < F(34335, 10**4), show(hi / LN2[0]))
    check('H(best) > ln 10, so a gap to the published bound remains', lo > l10[1], show(lo - l10[1]))
    if_yes = wh
    check('a YES answer fixes W to within 1e-10 nats', if_yes - wl < F(1, 10**10), show(if_yes))
    print('-- solved small cases')
    a, b = small_cases()
    check('d = 2: a state with p = (0, 1/3, 1/3, 1/3) attains ln 3', a)
    check('d = 3 (Hesse): a state with p = (0,0,0, 1/6 x 6) attains ln 6', b)
    print('-- negative controls (each false claim must be rejected)')
    wrong = list(SIC); wrong[0] = tuple(SYM[t] for t in 'x 1 1 -1'.split())
    check('one wrong sign: not a SIC', not is_sic(wrong))
    check('15 states: not a SIC', not is_sic(SIC[:15]))
    check('repeated state: not a SIC', not is_sic(SIC[:15] + SIC[:1]))
    check('determinant test sees a dependent set', det([list(SIC[0]), list(SIC[1]), list(SIC[2]), list(SIC[0])]) == C0)
    check('trivial group does not average to I', not twirl_is_scalar([tuple(range(16))], table))
    e = entropy(SIC[0]); check('a SIC state does not beat the threshold', e[0] > THRESHOLD, show(e[0]))
    e = entropy(tuple(cnum(t) for t in (1, 0, 0, 0))); check('a basis state does not beat the threshold', e[0] > THRESHOLD, show(e[0]))
    near = (BENCH[0] + 10**5,) + BENCH[1:]
    e = entropy(tuple(cnum(t) for t in near)); check('a shifted best state does not beat the threshold', e[0] > THRESHOLD, show(e[0]))
    check('claim "best state reaches ln 10" is false', not lo <= l10[1])
    check('claim "W = ln(8/5)" is not supported by the best state', not wl >= log_iv(F(8, 5))[0])
    check('logarithm enclosure: ln 16 = 4 ln 2, ln 10 = ln 2 + ln 5', l16[0] <= 4 * LN2[1] and 4 * LN2[0] <= l16[1]
          and l10[0] <= LN2[1] + log_iv(5)[1] and LN2[0] + log_iv(5)[0] <= l10[1] and l10[1] - l10[0] < F(1, 10**38))
    print('NOT DECIDED HERE: whether every state has H >= 2.3795273174 nats.')
    print('RESULT: ' + ('ALL CHECKS PASSED' if not bad else 'FAILED: ' + '; '.join(bad)))
    return 1 if bad else 0

if __name__ == '__main__':
    if len(sys.argv) == 3 and sys.argv[1] == '--candidate': sys.exit(candidate(sys.argv[2]))
    if len(sys.argv) != 1: sys.exit('usage: verify_proposal.py [--candidate FILE]')
    sys.exit(main())

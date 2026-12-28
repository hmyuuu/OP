#!/usr/bin/env python3
"""Exact verifier for the challenge to Physics Commons PC-3995.

Python standard library only.  All arithmetic is exact (Gaussian rationals).

Laboratory model, simulated directly in the Schroedinger picture:
  * each qubit has H = omega |1><1|;
  * coordinate times are integers and one time unit is a phase z = (3+4i)/5;
  * Alice's clock reads t.  Bob's clock reads t + delta;
  * each station runs its operations at chosen LOCAL readings;
  * Bob's phase convention is C = diag(1, conj(c)), c = exp(i chi).
The simulator does not use the claimed invariance.  The checks test it.
"""
import random, sys, time
from fractions import Fraction as Q

T0 = time.time()
passed = failed = 0
def check(name, ok, detail=""):
    global passed, failed
    passed += bool(ok); failed += (not ok)
    print(("ok    " if ok else "FAIL  ") + name + (f"  [{detail}]" if detail else ""))

# ---------- Gaussian rationals (re, im) and matrices ----------
O, I1, J = (Q(0), Q(0)), (Q(1), Q(0)), (Q(0), Q(1))
def mul(a, b): return (a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0])
def conj(a): return (a[0], -a[1])
def g(re, im=0): return (Q(re), Q(im))
def power(a, n):
    if n < 0: a, n = conj(a), -n          # only used for |a| = 1
    r = I1
    for _ in range(n): r = mul(r, a)
    return r
def mm(A, B):
    out = []
    for row in A:
        acc = [[Q(0), Q(0)] for _ in B[0]]
        for a, brow in zip(row, B):
            if a[0] or a[1]:
                for x, b in zip(acc, brow):
                    if b[0] or b[1]:
                        p = mul(a, b); x[0] += p[0]; x[1] += p[1]
        out.append([tuple(x) for x in acc])
    return out
def dag(A): return [[conj(A[i][j]) for i in range(len(A))] for j in range(len(A[0]))]
def kron(A, B): return [[mul(a, b) for a in ra for b in rb] for ra in A for rb in B]
def add(A, B): return [[(a[0]+b[0], a[1]+b[1]) for a, b in zip(x, y)] for x, y in zip(A, B)]
def scal(s, A): return [[(s*a[0], s*a[1]) for a in r] for r in A]
def tr(A):
    return (sum((A[i][i][0] for i in range(len(A))), Q(0)),
            sum((A[i][i][1] for i in range(len(A))), Q(0)))
def eye(n): return [[I1 if i == j else O for j in range(n)] for i in range(n)]
def diag(v): return [[v[i] if i == j else O for j in range(len(v))] for i in range(len(v))]
def sand(K, r): return mm(mm(K, r), dag(K))

Z1 = (Q(3, 5), Q(4, 5))                   # exp(i omega * one time unit)
X = [[O, I1], [I1, O]]
Y = [[O, (Q(0), Q(-1))], [J, O]]
ID = eye(2)
SX = {+1: scal(Q(1, 2), add(ID, X)), -1: scal(Q(1, 2), add(ID, scal(Q(-1), X)))}

# ---------- physical layer; qubit order is A1..An B1..Bn ----------
def phase_n(u, n):                        # diag(1,u) on each of n qubits
    out = [[I1]]
    for _ in range(n): out = kron(out, diag([I1, u]))
    return out
def free(t, n, z):                        # exp(-i H t) on 2n qubits
    return phase_n(power(z, -t), 2*n)
class Lab:
    """delta: Bob's clock offset. c: Bob's convention phase. z: qubit phase per unit."""
    def __init__(s, delta, c=I1, z=Z1): s.d, s.c, s.z = delta, c, z
    def run(s, rho, n, events):
        """rho at coordinate time 0 -> unnormalised state referred back to time 0."""
        now = 0
        ev = [(r, 'A', K) if w == 'A' else (r - s.d, 'B', K) for w, r, K in events]
        for t, who, K in sorted(ev, key=lambda e: e[0]):
            rho = sand(free(t - now, n, s.z), rho); now = t
            if who == 'A': full = kron(K, eye(2**n))
            else:
                C = phase_n(conj(s.c), n)
                full = kron(eye(2**n), mm(mm(C, K), dag(C)))
            rho = sand(full, rho)
        return sand(free(-now, n, s.z), rho)

def singlet(eta=I1):                      # |01> - eta |10>, delivered pair at time 0
    v = [O, I1, (-eta[0], -eta[1]), O]
    return [[(mul(a, conj(b))[0]/2, mul(a, conj(b))[1]/2) for b in v] for a in v]
def corr(lab, rho, ra, rb):               # <X_A X_B> at local readings ra, rb
    s = Q(0)
    for a in SX:
        for b in SX:
            s += a*b*tr(lab.run(rho, 1, [('A', ra, SX[a]), ('B', rb, SX[b])]))[0]
    return s
def cosw(n, z=Z1): return power(z, n)[0]
def noisy(rho, p): return add(scal(1-p, rho), scal(p/4, eye(4)))

W = (Q(5, 13), Q(12, 13))                 # generic extra phase, not a power of Z1

print("1. Offset and phase convention enter as one phase")
ok = True
for d in range(-3, 4):
    for c in (I1, W):
        for ra, rb in ((0, 0), (0, 1), (2, 5)):
            u = mul(power(Z1, rb - ra - d), conj(c))
            ok &= corr(Lab(d, c), singlet(), ra, rb) == -u[0]
check("raw singlets: <XX> = -cos(omega(tB-tA) - omega*delta - chi)", ok, "42 settings")

rng = random.Random(3995)
def rk(n): return [[g(rng.randint(-2, 2), rng.randint(-2, 2)) for _ in range(n)] for _ in range(n)]
rho2p = None
def two_pairs(r):                         # r_{A1B1} x r_{A2B2}, reordered to A1A2B1B2
    out = [[O]*16 for _ in range(16)]
    b = lambda a1, a2, b1, b2: 8*a1 + 4*a2 + 2*b1 + b2
    R = range(2)
    for a1 in R:
     for a2 in R:
      for b1 in R:
       for b2 in R:
        for a3 in R:
         for a4 in R:
          for b3 in R:
           for b4 in R:
            x, y = r[2*a1+b1][2*a3+b3], r[2*a2+b2][2*a4+b4]
            if x != O and y != O: out[b(a1, a2, b1, b2)][b(a3, a4, b3, b4)] = mul(x, y)
    return out
ok = differs = True; count = 0
for trial in range(4):                    # arbitrary joint Kraus strings on two noisy pairs
    ev = [('A', 0, rk(4)), ('B', 1, rk(4)), ('A', 3, rk(4)), ('B', 4, rk(4))]
    r2 = two_pairs(noisy(singlet(W), Q(1, 5)))
    base = tr(Lab(0, W).run(r2, 2, ev))
    for s in (1, -2):
        moved = tr(Lab(s, mul(W, power(Z1, -s))).run(r2, 2, ev))
        ok &= moved == base; count += 1
    differs &= tr(Lab(1, W).run(r2, 2, ev)) != base
check("(delta,chi) and (delta+s, chi-omega s): identical transcript weights", ok,
      f"{count} random two-pair, four-step instrument strings")
check("control: shifting delta alone changes the weights", differs)
check("control: raw singlets with a KNOWN common phase do read the offset",
      len({corr(Lab(d), singlet(), 0, 1) for d in range(-1, 2)}) == 3)
check("a delivered-pair phase eta = exp(-i chi) acts exactly like the convention phase chi",
      all(corr(Lab(d, W), singlet(), ra, rb) == corr(Lab(d), singlet(conj(W)), ra, rb)
          for d in range(3) for ra, rb in ((0, 1), (2, 5))))

print("2. Purification to the local-convention singlet erases the offset")
def quat(a, b, c, d):                     # (a + i b X + i c Y + i d Z)/2
    h = Q(1, 2)
    return [[(a*h, d*h), (c*h, b*h)], [(-c*h, b*h), (a*h, -d*h)]]
TW = [ID, scal(Q(1), [[J, O], [O, (Q(0), Q(-1))]]), [[O, J], [J, O]], [[O, I1], [g(-1), O]]]
TW += [quat(1, b, c, d) for b in (1, -1) for c in (1, -1) for d in (1, -1)]
check("12 twirl rotations are unitary", all(mm(U, dag(U)) == ID for U in TW))
def twirl(lab, rho, ra, rb):
    out = [[O]*4 for _ in range(4)]
    for U in TW: out = add(out, lab.run(rho, 1, [('A', ra, U), ('B', rb, U)]))
    return scal(Q(1, 12), out)
def local_view(lab, rho, ra, rb):
    """State seen at local readings (ra, rb), written in the local conventions."""
    ua, ub = power(lab.z, -ra), mul(power(lab.z, -(rb - lab.d)), lab.c)
    return sand(kron(diag([I1, ua]), diag([I1, ub])), rho)
def werner(F): return add(scal(F, singlet()), scal((1-F)/3, add(eye(4), scal(Q(-1), singlet()))))
def fid(r): return tr(mm(singlet(), r))[0]
CN = [[I1, O, O, O], [O, I1, O, O], [O, O, O, I1], [O, O, I1, O]]
YY, Y1 = kron(Y, Y), kron(Y, ID)
BR = [[[I1, O]], [[O, I1]]]
def ptrace2(r):                           # A1A2B1B2 -> A1B1
    out = [[O]*4 for _ in range(4)]
    for i in range(16):
        for j in range(16):
            if (i >> 2 & 1, i & 1) == (j >> 2 & 1, j & 1):
                k = 2*(i >> 3) + (i >> 1 & 1); l = 2*(j >> 3) + (j >> 1 & 1)
                out[k][l] = (out[k][l][0]+r[i][j][0], out[k][l][1]+r[i][j][1])
    return out
KA = [mm(Y1, mm(kron(ID, mm(dag(b), b)), mm(CN, YY))) for b in BR]
KB = [mm(kron(ID, mm(dag(b), b)), CN) for b in BR]
def bbpssw(lab, rho, ra, rb):             # Alice applies the Y flips; keep equal target bits
    r2 = two_pairs(rho); out = [[O]*4 for _ in range(4)]
    for a in (0, 1):
        # after Alice's Y the pair is Phi+-like, so equal Z bits signal success
        out = add(out, ptrace2(lab.run(r2, 2, [('A', ra, KA[a]), ('B', rb, KB[a])])))
    p = tr(out)[0]
    return scal(1/p, out), p
def Fnext(F):
    e = (1-F)/3
    return (F*F + e*e) / (F*F + 2*F*e + 5*e*e)

PT = (0, 1)                               # purification at local readings 0 (Alice), 1 (Bob)
cases = [(d, c) for d in (-1, 0, 1, 2) for c in (I1, power(Z1, -1), W)]
okW = okF = True; used = 0; same = {}
pn = Q(1, 10)
for d, c in cases:
    lab = Lab(d, c); r = twirl(lab, noisy(singlet(), pn), *PT)
    cosphi = mul(power(Z1, 1 - d), conj(c))[0]
    F = pn/4 + (1-pn)*(1+cosphi)/2
    okF &= fid(local_view(lab, r, *PT)) == F
    okW &= local_view(lab, r, *PT) == werner(F)
check("twirled pair = Werner state in the local view for every (delta,chi)", okW, f"{len(cases)} cases")
check("fidelity = p/4 + (1-p) cos^2(phi/2): capture needs known |phi| < 90 deg", okF, "p = 1/10")

ok = True; seen = []
for d, c in ((0, I1), (2, I1), (1, W)):   # all start above F = 1/2
    lab = Lab(d, c); r = twirl(lab, noisy(singlet(), pn), *PT)
    r1, p1 = bbpssw(lab, r, *PT); F0 = fid(local_view(lab, r, *PT))
    ok &= fid(local_view(lab, r1, *PT)) == Fnext(F0); seen.append(f"{float(F0):.3f}->{float(Fnext(F0)):.3f}")
check("full two-pair recurrence round follows the standard map F -> F'", ok, ", ".join(seen))

# phi = +theta and -theta (delta = 0 and 2, chi = 0, readings 0 and 1)
a, b = Lab(0), Lab(2)
ra1, pa = bbpssw(a, twirl(a, noisy(singlet(), pn), *PT), *PT)
rb1, pb = bbpssw(b, twirl(b, noisy(singlet(), pn), *PT), *PT)
ra1, rb1 = twirl(a, ra1, *PT), twirl(b, rb1, *PT)
rd = [(2, 3), (2, 5), (4, 1)]
check("known convention, offsets 0 and 2: same yield and same readout after one round",
      pa == pb and all(corr(a, ra1, *x) == corr(b, rb1, *x) for x in rd))
check("control: before purification the same readout separates offsets 0 and 2",
      any(corr(a, singlet(), *x) != corr(b, singlet(), *x) for x in rd))

def ideal(lab):                           # exact purification target, stored at time 0
    ua, ub = power(lab.z, PT[0]), conj(mul(power(lab.z, -(PT[1] - lab.d)), lab.c))
    return sand(kron(diag([I1, ua]), diag([I1, ub])), singlet())
ok = okfix = True
for d, c in cases:
    lab = Lab(d, c); r = ideal(lab)
    okfix &= twirl(lab, r, *PT) == r and bbpssw(lab, r, *PT)[0] == r
    ok &= all(corr(lab, r, *x) == -cosw((x[1]-PT[1]) - (x[0]-PT[0])) for x in rd)
check("target state is a fixed point of the local twirl and recurrence", okfix)
check("its readout is -cos(omega[(tB-t2)-(tA-t1)]): no delta, no chi", ok, f"{len(cases)} cases x 3 readouts")

# certified lower bound on fidelity after n rounds; F' is increasing on [1/2,1]
def down(x, k=10**12): return Q((x*k).__floor__(), k)
F, n = Q(4, 5), 0
grid = [Q(1, 2) + Q(i, 400) for i in range(201)]
check("recurrence map increases on the grid of [1/2,1]", all(Fnext(x) < Fnext(y) for x, y in zip(grid, grid[1:])))
while 1 - F > Q(1, 10**6) and n < 100: F, n = down(Fnext(F)), n+1
check("cos(phi)=3/5 start (F=4/5): infidelity below 1e-6", 1 - F < Q(1, 10**6),
      f"{n} rounds; 1000 pairs at two offsets differ by < 2e-3 in trace distance")

print("3. Exceptions and controls")
def sync_pur(d):                          # Bob purifies at the TRUE time, not at a local reading
    lab = Lab(d); return corr(lab, ideal(Lab(0)), 2, 3)
check("control: purification at a known true simultaneity keeps the signal",
      len({sync_pur(d) for d in (0, 1, 2)}) == 3)
def step(s):                              # clock stepped by s AFTER purification
    return corr(Lab(1+s), ideal(Lab(1)), 2, 5)
check("control: a clock step made after purification is visible", step(0) != step(1))
check("  ... but the offset present before the step is not",
      all(corr(Lab(d+1), ideal(Lab(d)), 2, 5) == step(1) for d in (-1, 0, 2)))
Z2 = W                                    # second species
def two(d, c1, c2, r1=None, r2=None):
    A, B = Lab(d, c1, Z1), Lab(d, c2, Z2)
    return tuple(corr(l, singlet(), 0, k) for l in (A, B) for k in (0, 1))
c0 = (Q(8, 17), Q(15, 17))
check("two species, independent conventions: offsets 0 and 1 are identical",
      two(0, c0, c0) == two(1, mul(c0, conj(Z1)), mul(c0, conj(Z2))))
beat = lambda d, c1, c2: mul(mul(power(Z1, -d), conj(c1)), conj(mul(power(Z2, -d), conj(c2))))
check("control: two species with ONE common convention phase do read the offset",
      beat(0, c0, c0) == beat(0, W, W) and beat(1, c0, c0) == beat(1, W, W)
      and beat(0, c0, c0) != beat(1, c0, c0))
bad = fid(local_view(Lab(-1), twirl(Lab(-1), singlet(), *PT), *PT))
check("control: |phi| > 90 deg starts below F = 1/2 and is not captured", bad < Q(1, 2) and Fnext(bad) < Q(1, 2), f"F={bad}")
# deliberately false claims must be rejected
false1 = all(corr(Lab(d), singlet(), 0, 1) == corr(Lab(0), singlet(), 0, 1) for d in (1, 2))
false2 = all(corr(Lab(d), ideal(Lab(d)), 2, 5) == -cosw(3 - d) for d in (1, 2))
false3 = two(0, c0, c0) == two(1, mul(c0, conj(Z1)), mul(c0, conj(Z1)))
check("rejected: 'raw pairs never carry the offset'", not false1)
check("rejected: 'purified pairs give -cos(omega(tB-tA-delta))'", not false2)
check("rejected: 'a single common phase can hide the offset for two species'", not false3)

print(f"{passed}/{passed+failed} checks ok")
print("RESULT: " + ("CHALLENGE CONFIRMED" if failed == 0 else "NOT CONFIRMED"))
print(f"time {time.time()-T0:.1f} s", file=sys.stderr)
sys.exit(failed != 0)

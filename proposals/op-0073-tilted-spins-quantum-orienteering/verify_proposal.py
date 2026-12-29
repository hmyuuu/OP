#!/usr/bin/env python3
"""Verifier for: is the balanced up/down word the best product state for sending a direction?

Standard library only, single thread.  Run:   python3 -I -B verify_proposal.py
Check a counterexample candidate:             python3 -I -B verify_proposal.py candidate.json

Score of a pure state psi of N spin-1/2 (see sources.md, Lemma 1):
  F(psi) = 1/2 + 1/2 max Tr[E B(psi)],  E >= 0,  Tr_{V_j} E_jj = (2j+1) 1  for every spin j,
  B(psi) = Int dR (z.Rz) U(R) psi U(R)^+   (a J_z-symmetric operator, stored as m-blocks).
Every F value below is a two-sided enclosure: a feasible E (lower) and a feasible dual Y (upper).
All spins and projections are stored doubled (j2 = 2j, m2 = 2m).
"""
import cmath, json, math, random, sys
from fractions import Fraction as Q
from math import factorial as f, sqrt

COUNT = 0
def check(name, ok, info=""):
    global COUNT
    if not ok:
        print("FAIL", name, info); sys.exit(1)
    COUNT += 1
    print("PASS %02d  %s%s" % (COUNT, name, "  [" + info + "]" if info else ""))

# ---------- small dense linear algebra ----------
def mul(A, B):
    Bt = list(zip(*B)); return [[sum(x*y for x, y in zip(r, c)) for c in Bt] for r in A]
def dag(A): return [[complex(x).conjugate() for x in c] for c in zip(*A)]
def eye(n, c=1.0): return [[c if i == k else 0.0 for k in range(n)] for i in range(n)]
def eigh(H):
    """Cyclic complex Jacobi. Returns eigenvalues and V (columns are eigenvectors)."""
    n = len(H); A = [[complex(x) for x in r] for r in H]; V = [[complex(x) for x in r] for r in eye(n)]
    for _ in range(60):
        off = sum(abs(A[i][k])**2 for i in range(n) for k in range(n) if i != k)
        if off < 1e-30: break
        for p in range(n):
            for q in range(p+1, n):
                a = abs(A[p][q])
                if a < 1e-18: continue
                ph = A[p][q]/a; th = (A[q][q].real-A[p][p].real)/(2*a)
                t = (1 if th >= 0 else -1)/(abs(th)+sqrt(th*th+1)); c = 1/sqrt(t*t+1); s = t*c
                for M in (A, V):
                    for r in M:
                        x, y = r[p], r[q]; r[p] = c*x-s*ph.conjugate()*y; r[q] = s*ph*x+c*y
                x, y = A[p][:], A[q][:]
                A[p] = [c*u-s*ph*v for u, v in zip(x, y)]; A[q] = [s*ph.conjugate()*u+c*v for u, v in zip(x, y)]
    return [A[i][i].real for i in range(n)], V
def inv_sqrt(S):
    w, V = eigh(S); n = len(w)
    return [[sum(V[i][k]*V[l][k].conjugate()/sqrt(max(w[k], 1e-15)) for k in range(n)) for l in range(n)] for i in range(n)]

# ---------- angular momentum ----------
def cg(j1, m1, j2, m2, J, M):
    """Clebsch-Gordan coefficient, doubled arguments (Racah formula)."""
    if m1+m2 != M or not abs(j1-j2) <= J <= j1+j2 or abs(m1) > j1 or abs(m2) > j2 or abs(M) > J: return 0.0
    h = lambda x: x//2
    pre = Q((J+1)*f(h(J+j1-j2))*f(h(J-j1+j2))*f(h(j1+j2-J)), f(h(j1+j2+J)+1))
    pre *= f(h(J+M))*f(h(J-M))*f(h(j1-m1))*f(h(j1+m1))*f(h(j2-m2))*f(h(j2+m2))
    s = Q(0)
    for k in range(h(j1+j2-J)+1):
        d = [k, h(j1+j2-J)-k, h(j1-m1)-k, h(j2+m2)-k, h(J-j2+m1)+k, h(J-j1-m2)+k]
        if min(d) >= 0: s += Q((-1)**k, math.prod(map(f, d)))
    return float(s)*sqrt(pre)

class Model:
    """Schur-Weyl basis of N spin-1/2, J_z blocks, and the projection on rank-one tensors."""
    def __init__(self, N):
        self.N = N; B = {1: [[[1.0, 0.0], [0.0, 1.0]]]}
        for n in range(2, N+1):
            C = {}
            for j, copies in B.items():
                for J in (j+1, j-1):
                    if J < 0: continue
                    for v in copies:
                        out = []
                        for M in range(J, -J-1, -2):
                            w = [0.0]*2**n
                            for s in (1, -1):
                                if abs(M-s) <= j:
                                    c = cg(j, M-s, 1, s, J, M)
                                    for i, x in enumerate(v[(j-M+s)//2]): w[2*i+(s < 0)] += c*x
                            out.append(w)
                        C.setdefault(J, []).append(out)
            B = C
        self.js = sorted(B); self.mult = {j: len(B[j]) for j in B}; self.ms = list(range(-N, N+1, 2))
        self.pos = {}; self.dim = {}; self.W = {}
        for m in self.ms:
            o = 0; self.pos[m] = {}; self.W[m] = []
            for j in self.js:
                if j >= abs(m):
                    self.pos[m][j] = range(o, o+self.mult[j]); o += self.mult[j]
                    self.W[m] += [c[(j-m)//2] for c in B[j]]
            self.dim[m] = o
        self.t = {}
        for j in self.js:
            for k in self.js:
                if abs(j-k) <= 2 <= j+k:
                    d = {m: cg(k, m, 2, 0, j, m) for m in range(-min(j, k), min(j, k)+1, 2)}
                    nn = sqrt(sum(x*x for x in d.values()))
                    if nn > 1e-12: self.t[j, k] = {m: x/nn for m, x in d.items()}
    def amp(self, psi): return {m: [sum(a*b for a, b in zip(r, psi)) for r in self.W[m]] for m in self.ms}
    def B(self, psi):
        a = self.amp(psi); out = {m: [[0j]*self.dim[m] for _ in range(self.dim[m])] for m in self.ms}
        for (j, k), t in self.t.items():
            for x in range(self.mult[j]):
                for y in range(self.mult[k]):
                    g = sum(c*a[m][self.pos[m][j][x]]*complex(a[m][self.pos[m][k][y]]).conjugate() for m, c in t.items())/3
                    for m, c in t.items(): out[m][self.pos[m][j][x]][self.pos[m][k][y]] += c*g
        return out
    def marg(self, E, j):
        n = self.mult[j]
        return [[sum(E[m][self.pos[m][j][x]][self.pos[m][j][y]] for m in range(-j, j+1, 2))/(j+1) for y in range(n)] for x in range(n)]
    def normalize(self, E):
        G = {m: [[0j]*self.dim[m] for _ in range(self.dim[m])] for m in self.ms}
        for j in self.js:
            q = inv_sqrt(self.marg(E, j))
            for m in range(-j, j+1, 2):
                for x, a in enumerate(self.pos[m][j]):
                    for y, b in enumerate(self.pos[m][j]): G[m][a][b] = q[x][y]
        return {m: mul(mul(G[m], E[m]), G[m]) for m in self.ms}
    def enclose(self, psi, tol=1e-9, itmax=4000, c=0.3):
        """Certified interval [lo, hi] for F(psi)."""
        B = self.B(psi); C = {m: [[x+(c if i == k else 0) for k, x in enumerate(r)] for i, r in enumerate(B[m])] for m in self.ms}
        E = self.normalize({m: eye(self.dim[m]) for m in self.ms}); best = (0.5, 1.0); D = 2**self.N
        for it in range(1, itmax+1):
            E = self.normalize({m: mul(mul(C[m], E[m]), C[m]) for m in self.ms})
            if it % 40: continue
            # primal: residual of the completeness relation is charged at its worst value
            r = max(abs(x-(i == k)) for j in self.js for i, row in enumerate(self.marg(E, j)) for k, x in enumerate(row))
            lo = 0.5+0.5*(sum(sum(E[m][a][b]*B[m][b][a] for a in range(self.dim[m]) for b in range(self.dim[m])).real for m in self.ms))-4*D*r-1e-13
            # dual: Y_j from complementary slackness, then shifted to be feasible
            BE = {m: mul(B[m], E[m]) for m in self.ms}; Y = {}; val = 0
            for j in self.js:
                X = self.marg(BE, j); n = len(X); Y[j] = [[(X[a][b]+X[b][a].conjugate())/2 for b in range(n)] for a in range(n)]
                val += (j+1)*sum(Y[j][a][a].real for a in range(n))
            sh = 0.0
            for m in self.ms:
                S = [[-x for x in row] for row in B[m]]
                for j in self.pos[m]:
                    for x, a in enumerate(self.pos[m][j]):
                        for y, b in enumerate(self.pos[m][j]): S[a][b] += Y[j][x][y]
                sh = max(sh, -min(eigh(S)[0]))
            best = (max(best[0], lo), min(best[1], 0.5+0.5*(val+D*sh)+1e-13))
            if best[1]-best[0] < tol: break
        return best

# ---------- states ----------
def ket(v):
    x, y, z = map(float, v)
    if z < -1+1e-15: return [0j, 1+0j]
    a = sqrt((1+z)/2); return [a+0j, complex(x, y)/(2*a)]
def product(vs):
    p = [1+0j]
    for v in vs: p = [a*b for a in p for b in ket(v)]
    return p
UP, DN = (0, 0, 1), (0, 0, -1)
def word(u, d): return [UP]*u+[DN]*d
def balanced(N): return word((N+1)//2, N//2)

# ---------- closed formulas ----------
def mu(j, m): return m*m/(j*(j+1)) if j else 0.0
def nu(j, m): return (j*j-m*m)/(j*sqrt(4*j*j-1))
def sector_score(w, m):
    """sum_j mu_j w_j + 2 sum_j nu_j sqrt(w_j w_{j-1}) for weights w[j] of an eigenvalue-m state."""
    return sum(mu(j, m)*x for j, x in w.items())+2*sum(nu(j, m)*sqrt(w[j]*w[j-1]) for j in w if j-1 in w)
def FA(N, m=None):
    J = N/2; m = (N % 2)/2 if m is None else m; F = lambda x: math.lgamma(x+1); w = {}
    j = m
    while j <= J:
        w[j] = (1+2*j)/(J+1+j)*math.exp(F(J-m)+F(J+m)-F(J-j)-F(J+j)); j += 1
    return 0.5+0.5*sector_score(w, m)
def jacobi(n, b, x):
    """P_n^{(0,b)}(x) by the three-term recurrence."""
    p0, p1 = 1.0, 0.5*(-b+(2+b)*x)
    if n == 0: return p0
    for k in range(2, n+1):
        c = 2*k+b; p0, p1 = p1, ((c-1)*(c*(c-2)*x-b*b)*p1-2*(k-1)*(k+b-1)*c*p0)/(2*k*(k+b)*(c-2))
    return p1
def FO(N, m=None):
    """(1 + largest zero of P_{J+1-m}^{(0,2m)})/2; the largest zero is found by scan and bisection."""
    m2 = N % 2 if m is None else round(2*m); n = (N-m2)//2+1; hi = 1.0; th = 0.0; st = 0.2/(n+m2+1)
    while True:
        th += st; lo = math.cos(th)
        if jacobi(n, m2, lo) < 0: break
        hi = lo
    for _ in range(80):
        mid = (lo+hi)/2
        if jacobi(n, m2, mid) < 0: lo = mid
        else: hi = mid
    return (1+hi)/2
J0 = 2.404825557695773
def ceiling(N):
    """Theorem 3: explicit upper bound on F for every product state of N spins."""
    best = 0.0
    for i in range(1, 785):
        d = i/1000; k = math.sin(2*d)/(2*d)*math.sin(1.5*d)/(1.5*d); best = max(best, k*k/(2*N+4*J0*J0/d**2))
    return 1-best

# ---------- direct group average, independent of the Clebsch-Gordan route ----------
def gauss(n):
    out = []
    for i in range(n):
        x = math.cos(math.pi*(i+0.75)/(n+0.5))
        for _ in range(60):
            p0, p1 = 1.0, x
            for k in range(2, n+1): p0, p1 = p1, ((2*k-1)*x*p1-(k-1)*p0)/k
            dp = n*(x*p1-p0)/(x*x-1); x -= p1/dp
        out.append((x, 2/((1-x*x)*dp*dp)))
    return out
def haar_B(psi, N):
    D = 2**N; A = [[0j]*D for _ in range(D)]; K = 2*N+2
    for x, w in gauss(N+2):
        c, s = sqrt((1+x)/2), sqrt((1-x)/2)
        for a in range(K):
            for g in range(K):
                p, q = cmath.exp(-1j*math.pi*a/K*2), cmath.exp(-1j*math.pi*g/K*2)  # angles over 4 pi, halved
                u = [[p*q*c, -p*q.conjugate()*s], [p.conjugate()*q*s, (p*q).conjugate()*c]]; v = list(psi)
                for b in range(N):
                    st = 1 << b
                    for i in range(D):
                        if not i & st: v[i], v[i | st] = u[0][0]*v[i]+u[0][1]*v[i | st], u[1][0]*v[i]+u[1][1]*v[i | st]
                h = w/2*x/K/K
                for i in range(D):
                    for k in range(D): A[i][k] += h*v[i]*v[k].conjugate()
    return A

# ---------- candidate counterexample ----------
def verify_candidate(obj, threshold=None, models={}):
    """Returns (accepted, reason). The state is a list of exact rational unit Bloch vectors."""
    try:
        if set(obj) != {"N", "bloch"}: return False, "keys must be exactly N and bloch"
        N = obj["N"]
        if type(N) is not int or not 3 <= N <= 7: return False, "N must be an integer from 3 to 7"
        if len(obj["bloch"]) != N: return False, "need N Bloch vectors"
        vs = []
        for v in obj["bloch"]:
            if len(v) != 3 or not all(type(x) in (str, int) for x in v): return False, "entries must be integers or 'p/q' strings"
            q = [Q(x) for x in v]
            if sum(x*x for x in q) != 1: return False, "Bloch vector is not exactly a unit vector"
            vs.append(q)
    except (KeyError, TypeError, ValueError, ZeroDivisionError): return False, "malformed"
    if N not in models: models[N] = Model(N)
    lo, hi = models[N].enclose(product(vs)); t = FA(N) if threshold is None else threshold
    return lo > t+1e-8, "F in [%.9f, %.9f], threshold %.9f" % (lo, hi, t)

def rnd_dir(r):
    z = r.uniform(-1, 1); a = r.uniform(0, 2*math.pi); s = sqrt(1-z*z); return (s*math.cos(a), s*math.sin(a), z)

def main():
    rng = random.Random(73); M = {N: Model(N) for N in (1, 2, 3, 4)}
    print("== A. operator model ==")
    for N in (2, 3, 4):
        rows = [r for m in M[N].ms for r in M[N].W[m]]
        e = max(abs(sum(a*b for a, b in zip(r, s))-(i == k)) for i, r in enumerate(rows) for k, s in enumerate(rows))
        check("N=%d coupled basis is orthonormal and complete" % N, len(rows) == 2**N and e < 1e-12, "error %.1e" % e)
    for N in (2, 3):
        psi = product([rnd_dir(rng) for _ in range(N)]); A = haar_B(psi, N); B = M[N].B(psi); e = 0
        for m in M[N].ms:
            for k in M[N].ms:
                X = mul(mul(M[N].W[m], A), dag(M[N].W[k]))
                e = max([e]+[abs(X[a][b]-(B[m][a][b] if m == k else 0)) for a in range(len(X)) for b in range(len(X[0]))])
        check("N=%d B(psi) equals the direct Haar integral, random tilted state" % N, e < 1e-11, "error %.1e" % e)
    lo, hi = M[1].enclose(product([UP])); check("N=1 gives F = 2/3", lo <= 2/3 <= hi and hi-lo < 1e-8)

    print("== B. published values ==")
    s = Q(2, 3)*Q(1, 3)+Q(1, 3)*Q(1, 15)+2*Q(2, 9)
    check("N=3 word: exact value 38/45", Q(1, 2)+s/2 == Q(38, 45) and abs(FA(3)-38/45) < 1e-14)
    check("N=2 word: (3+sqrt 3)/6", abs(FA(2)-(3+sqrt(3))/6) < 1e-14 and abs(FO(2)-FA(2)) < 1e-12)
    TA = {2: .7887, 3: .8444, 4: .8848, 5: .9069, 6: .9235, 7: .9342}; TO = {2: .7887, 3: .8449, 4: .8873, 5: .9114, 6: .9306, 7: .9429}
    check("F_A reproduces Table I of PRA 64 022305, N=2..7", all(abs(FA(N)-x) < 6e-5 for N, x in TA.items()))
    check("F_O reproduces Table I of PRA 64 022305, N=2..7", all(abs(FO(N)-x) < 6e-5 for N, x in TO.items()))
    check("N=3 entangled optimum is (6+sqrt 6)/10", abs(FO(3)-(6+sqrt(6))/10) < 1e-12, "gap to 38/45 = %.3e" % (FO(3)-38/45))
    check("parallel word gives (N+1)/(N+2), N=2..12", all(abs(FA(N, N/2)-(N+1)/(N+2)) < 1e-12 for N in range(2, 13)))
    check("among words the smallest |m| is strictly best, N=2..40", all(FA(N, m/2) > FA(N, m/2+1) for N in range(2, 41) for m in range(N % 2, N-1, 2)))
    check("F_A < F_O strictly, N=3..60", all(FO(N)-FA(N) > 1e-4 for N in range(3, 61)))
    check("entangled optimum strictly decreases in |m|, N=2..40", all(FO(N, m/2) > FO(N, m/2+1)+1e-9 for N in range(2, 41) for m in range(N % 2, N-1, 2)))

    print("== C. two-sided SDP certificates for words ==")
    for N in (2, 3, 4):
        for u in range((N+1)//2, N+1):
            lo, hi = M[N].enclose(product(word(u, N-u))); x = FA(N, u-N/2)
            check("N=%d word %s" % (N, "u"*u+"d"*(N-u)), lo-1e-12 <= x <= hi+1e-12 and hi-lo < 2e-8, "%.9f .. %.9f" % (lo, hi))

    print("== D. tilted product states: certified upper bounds below F_A ==")
    s3 = sqrt(3)/2; t = 1/sqrt(3)
    named = {"trine in the equator": [(1, 0, 0), (-.5, s3, 0), (-.5, -s3, 0)], "trine containing z": [UP, (s3, 0, -.5), (-s3, 0, -.5)],
             "orthogonal triad": [(1, 0, 0), (0, 1, 0), UP], "u, d, equatorial": [UP, DN, (1, 0, 0)],
             "tetrahedron": [(t, t, t), (t, -t, -t), (-t, t, -t), (-t, -t, t)], "u, u, d, equatorial": [UP, UP, DN, (1, 0, 0)],
             "u, d, x, -x": [UP, DN, (1, 0, 0), (-1, 0, 0)]}
    for name, vs in named.items():
        N = len(vs); lo, hi = M[N].enclose(product(vs), 1e-5, 800); check("N=%d %s" % (N, name), hi < FA(N)-1e-4, "F <= %.6f < %.6f" % (hi, FA(N)))
    for N, n in ((3, 40), (4, 12)):
        top = max(M[N].enclose(product([rnd_dir(rng) for _ in range(N)]), 1e-4, 400)[1] for _ in range(n))
        check("N=%d: %d random product states" % (N, n), top < FA(N), "largest upper bound %.6f" % top)
    top = 0
    for _ in range(16):
        vs = []
        for v in balanced(3):
            a = 0.3*rng.random(); b = rng.uniform(0, 2*math.pi); vs.append((math.sin(a)*math.cos(b), math.sin(a)*math.sin(b), v[2]*math.cos(a)))
        top = max(top, M[3].enclose(product(vs), 1e-6, 1200)[1])
    check("N=3: 16 random small tilts of the balanced word", top < FA(3), "largest upper bound %.7f" % top)
    ok = True
    for z in (.9, .3, -.6):
        a = M[3].enclose(product([UP, DN, (sqrt(1-z*z), 0, z)]), 1e-7)[1]; ok &= a <= (1+abs(z))/2*FA(3)+(1-abs(z))/2*FA(3)+1e-7
    check("Lemma 2 (one off-axis spin never helps), N=3", ok)

    print("== E. why the relaxation 'receiver is told m' cannot settle it ==")
    c, s = Q(675, 677), Q(52, 677); vs = [(s, 0, c), (1, 0, 0), (s, 0, -c)]; a = M[3].amp(product(vs)); tot = p = 0
    for m in M[3].ms:
        w = {j/2: sum(abs(a[m][i])**2 for i in M[3].pos[m][j]) for j in M[3].pos[m]}; p += sum(w.values()); tot += sector_score(w, abs(m)/2)
    rel = 0.5+tot/2
    check("rational tilted witness: relaxed score exceeds 38/45", c*c+s*s == 1 and abs(p-1) < 1e-12 and rel > 38/45+4e-4, "%.7f > %.7f" % (rel, 38/45))
    hi = M[3].enclose(product(vs), 1e-6, 2000)[1]; check("the true score of the same state is below 38/45", hi < 38/45-1e-3, "F <= %.6f" % hi)

    print("== F. explicit ceiling for all product states (Theorem 3) ==")
    check("Bessel zero: J_0(j0) = 0", abs(sum((-1)**k*(J0/2)**(2*k)/f(k)**2 for k in range(30))) < 1e-14)
    check("ceiling is consistent with F_A, N=1..400", all(FA(N) < ceiling(N) for N in range(1, 401)))
    N0 = next(N for N in range(3, 1000) if all(ceiling(K) < FO(K) for K in range(N, N+60)))
    check("ceiling alone separates product from entangled for N0 <= N < N0+60", 3 < N0 < 200, "N0 = %d" % N0)
    r = [N*(1-ceiling(N)) for N in (10**3, 10**5, 10**7)]
    check("N(1-ceiling) increases to 1/2", r[0] < r[1] < r[2] < .5 and .5-r[2] < 2e-3, "%.4f %.4f %.4f" % tuple(r))
    r = [N*(1-FA(N)) for N in (100, 101, 1000, 1001)]
    check("N(1-F_A) approaches 1/2, even and odd N", all(abs(x-.5) < .006 for x in r) and all(abs(x-.5) < .001 for x in r[2:]), "%.5f %.5f %.5f %.5f" % tuple(r))

    print("== G. candidate checker: controls ==")
    w3 = [["0", "0", "1"], ["0", "0", "1"], ["0", "0", "-1"]]
    ok, why = verify_candidate({"N": 3, "bloch": w3}, threshold=(3+1)/(3+2)); check("positive control: balanced word beats the parallel threshold 4/5", ok, why)
    bad = {"balanced word itself (equality is not a counterexample)": {"N": 3, "bloch": w3},
           "tilted witness of the relaxation": {"N": 3, "bloch": [["52/677", 0, "675/677"], [1, 0, 0], ["52/677", 0, "-675/677"]]},
           "equatorial tilted spin": {"N": 3, "bloch": [[0, 0, 1], [0, 0, -1], ["3/5", "4/5", 0]]},
           "over-long Bloch vector": {"N": 3, "bloch": [[0, 0, "11/10"], [0, 0, 1], [0, 0, -1]]},
           "mixed spin": {"N": 3, "bloch": [[0, 0, "9/10"], [0, 0, 1], [0, 0, -1]]},
           "floating-point entries": {"N": 3, "bloch": [[0.0, 0.0, 1.0], [0, 0, 1], [0, 0, -1]]},
           "wrong number of spins": {"N": 3, "bloch": w3+[["0", "0", "-1"]]},
           "N=2 (settled case)": {"N": 2, "bloch": w3[1:]},
           "state vector instead of Bloch vectors": {"N": 3, "amplitudes": [0, 1, 0, 0, 0, 0, 0, 0]},
           "claimed score supplied by the submitter": {"N": 3, "bloch": w3, "F": "0.9"}}
    for name, o in bad.items():
        ok, why = verify_candidate(o); check("rejects "+name, not ok, why)
    # negative controls on the certificates themselves
    amps = {j/2: 0 for j in (1, 3)}; x = 2*FO(3)-1; r = (x-1/3)/nu(1.5, .5); amps[.5], amps[1.5] = 1/(1+r*r), r*r/(1+r*r)
    a = [0.0]*8; m = 1
    for j in (1, 3):
        for i, b in enumerate(M[3].W[m][M[3].pos[m][j][0]]): a[i] += sqrt(amps[j/2])*b
    lo, hi = M[3].enclose(a); check("engine detects a real violation: the entangled N=3 optimum exceeds 38/45", lo > 38/45+4e-4 and abs(lo-FO(3)) < 1e-7, "%.8f .. %.8f" % (lo, hi))
    check("a false target 0.8450 for N=3 is refuted by F_O", FO(3) < .8450)
    check("a wrong diagonal coefficient m^2/sqrt(j(j+1)) misses the table value 0.8444", abs(.5+.5*(2/3*.25/sqrt(.75)+1/3*.25/sqrt(3.75)+4/9)-.8444) > 1e-3)
    print("ALL %d CHECKS PASSED" % COUNT)

if __name__ == "__main__":
    if len(sys.argv) > 1:
        with open(sys.argv[1]) as h: ok, why = verify_candidate(json.load(h))
        print("ACCEPTED" if ok else "REJECTED", why); sys.exit(0 if ok else 1)
    main()

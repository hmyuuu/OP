#!/usr/bin/env python3
"""Independent exact verifier for OP-0049 (Python standard library only, single thread).

  1. exact value of the tuned Fourier circuit                (16-4*sqrt7)/9
  2. exact SOS certificate, unimodular ("balanced") circuits  eta <= (16-4*sqrt7)/9
  3. exact SOS certificate, all circuits                      eta <= 27*kappa/4  (kappa rational)
  4. brute-force check of the reduction used in the proof
  5. negative controls (each corrupted input has to be rejected)

Floating point only proposes Cholesky factors; every accepted statement is checked in integers/rationals.
Exit status 0 iff every check passes and every negative control fails as it should."""
import copy, itertools, json, math, os, random, sys, time
from collections import defaultdict
from fractions import Fraction as Q
HERE = os.path.dirname(os.path.abspath(__file__)); T0 = time.time(); FAILED = []

def report(name, ok, info=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {name} {info}  ({time.time()-T0:.1f}s)", flush=True)
    if not ok: FAILED.append(name)

# ------------------------------------------------------------------ Q(sqrt7)
class K:
    __slots__ = ("a", "b")
    def __init__(s, a=0, b=0): s.a = Q(a); s.b = Q(b)
    @staticmethod
    def of(x):
        if isinstance(x, K): return x
        if isinstance(x, list): return K(Q(x[0]), Q(x[1]))
        return K(Q(x))
    def __add__(s, o): o = K.of(o); return K(s.a+o.a, s.b+o.b)
    __radd__ = __add__
    def __neg__(s): return K(-s.a, -s.b)
    def __sub__(s, o): return s + (-K.of(o))
    def __mul__(s, o): o = K.of(o); return K(s.a*o.a+7*s.b*o.b, s.a*o.b+s.b*o.a)
    __rmul__ = __mul__
    def inv(s): n = s.a*s.a-7*s.b*s.b; return K(s.a/n, -s.b/n)
    def __bool__(s): return bool(s.a or s.b)
    def __eq__(s, o): o = K.of(o); return s.a == o.a and s.b == o.b
    def __float__(s): return float(s.a)+float(s.b)*math.sqrt(7)
ROOT_BITS = 160
ROOT7 = math.isqrt(7 << (2*ROOT_BITS))            # floor(sqrt7 * 2^160)
def scaled(x, bits):
    """integer n with |x*2^bits - n| <= 1, x in Q or Q(sqrt7) (coefficients of sqrt7 below 2^70)"""
    x = K.of(x); assert abs(x.b) < 2**70
    y = x.a + x.b*Q(ROOT7, 1 << ROOT_BITS)        # error < 2^70 * 2^-160
    return math.floor(y*(1 << bits)+Q(1, 2))

# ------------------------------------------------------------------ exact positive definiteness
def positive_definite(M, bits=100, lbits=52):
    """Certify M>0. M symmetric list of lists over Q or Q(sqrt7).
    With A=int approximation (entry error <=1 in units 2^-bits), L integer lower triangular (units 2^-lbits):
    M = mu I + L L^T + E, and row sums of |E| (+n) below mu imply M>0."""
    n = len(M)
    if n == 0: return True
    A = [[scaled(M[i][j], bits) for j in range(i+1)] for i in range(n)]
    f = [[a/2.0**bits for a in r] for r in A]
    mu = min(f[i][i] for i in range(n))/2
    while mu > 2e-13:
        L = [[0.0]*n for _ in range(n)]; ok = True
        for i in range(n):
            Li = L[i]
            for j in range(i):
                Lj = L[j]; Li[j] = (f[i][j]-sum(map(float.__mul__, Li[:j], Lj[:j])))/Lj[j]
            d = f[i][i]-mu-sum(x*x for x in Li[:i])
            if d <= 0: ok = False; break
            Li[i] = math.sqrt(d)
        if ok:
            I = [[round(x*2**lbits) for x in r] for r in L]; sh = bits-2*lbits
            unit = Q(1, 1 << (2*lbits)); m = Q(mu); row = [Q(0)]*n
            for i in range(n):
                Ii = I[i]
                for j in range(i+1):
                    e = abs(Q(A[i][j], 1 << bits)-(m if i == j else 0)-unit*sum(map(int.__mul__, Ii[:j+1], I[j][:j+1])))
                    row[i] += e
                    if i != j: row[j] += e
            return all(r+Q(n, 1 << bits) < m for r in row)
        mu /= 4
    return False

# ------------------------------------------------------------------ sparse polynomials: dict exponent tuple -> coefficient
def add(a, b): return tuple(x+y for x, y in zip(a, b))
def pmul(p, q):
    r = defaultdict(int)
    for a, x in p.items():
        for b, y in q.items(): r[add(a, b)] += x*y
    return {k: v for k, v in r.items() if v}
def padd(*ps):
    r = defaultdict(int)
    for c, p in ps:
        for k, v in p.items(): r[k] += c*v
    return {k: v for k, v in r.items() if v}

class Ring:
    """homogeneous: exponents (u, ubar, v, vbar, w, wbar), 18 entries.
       flat: exponents of (u1/u0,u2/u0; v1/v0,v2/v0; w1/w0,w2/w0) on the torus, 6 entries."""
    def __init__(s, flat):
        s.flat = flat; s.one = (0,)*(6 if flat else 18); s.memo = {}
        def z(slot, p, bar=False):
            e = list(s.one)
            if flat:
                if p: e[2*slot+p-1] = -1 if bar else 1
            else: e[6*slot+3*bar+p] = 1
            return tuple(e)
        s.z = z; mon = lambda *t: {add(add(z(0, t[0]), z(1, t[1])), z(2, t[2])): 1}
        s.alpha = padd((1, mon(0, 1, 2)), (1, mon(0, 2, 1)))
        s.beta = padd((1, mon(1, 0, 2)), (1, mon(1, 2, 0)), (1, mon(2, 0, 1)), (1, mon(2, 1, 0)))
        s.C = pmul(s.alpha, s.conj(s.beta))
        s.D4 = padd((2, pmul(s.alpha, s.conj(s.alpha))), (2, pmul(s.beta, s.conj(s.beta))), (1, s.C), (1, s.conj(s.C)))
    def bar(s, k):
        return tuple(-x for x in k) if s.flat else k[3:6]+k[0:3]+k[9:12]+k[6:9]+k[15:18]+k[12:15]
    def conj(s, p): return {s.bar(k): v for k, v in p.items()}
    def images(s, k):
        """8 symmetries: exchange v,w ; exchange components 1,2 ; complex conjugation (flag)"""
        w = 2 if s.flat else 6; x = (k[:w], k[w:2*w], k[2*w:])
        for a in (x, (x[0], x[2], x[1])):
            k1 = a[0]+a[1]+a[2]
            k2 = tuple(k1[i^1] for i in range(6)) if s.flat else tuple(k1[i] for h in range(0, 18, 3) for i in (h, h+2, h+1))
            for q in (k1, k2): yield q, 1; yield s.bar(q), -1
    def canon(s, k, odd):
        r = s.memo.get((k, odd))
        if r is None:
            im = list(s.images(k)); best = min(q for q, _ in im)
            sg = {(f if odd else 1) for q, f in im if q == best}
            r = s.memo[k, odd] = (best, 0 if len(sg) == 2 else sg.pop())
        return r
    def average(s, p, odd):
        """group average of Re p (odd=False) or Im p (odd=True), in orbit coordinates"""
        r = defaultdict(int)
        for k, v in p.items():
            q, g = s.canon(k, odd)
            if g: r[q] = r[q]+(v if g > 0 else -v)
        return {k: v for k, v in r.items() if v}

def expand(ring, blocks):
    """sum over blocks of y^dagger H y, y=(m0, i t m1); returns t^0 part, t^1 part (coefficient of Im), t^2 part"""
    P = [defaultdict(int) for _ in range(3)]
    for m0, m1, H in blocks:
        n = len(m0); ps = [{tuple(k): 1} for k in m0]+[{tuple(k): v for k, v in q} for q in m1]
        cs = [ring.conj(p) for p in ps]
        for i in range(len(ps)):
            for j in range(i, len(ps)):
                h = H[i][j]
                if not h: continue
                part = (i >= n)+(j >= n); f = 1 if i == j and part != 1 else 2   # cross term: -2 t Im(conj(m0) m1) H
                for k1, v1 in cs[i].items():
                    for k2, v2 in ps[j].items():
                        q, g = ring.canon(add(k1, k2), part == 1)
                        if g: P[part][q] = P[part][q]+h*(v1*v2*g*f)
    return [{k: v for k, v in p.items() if v} for p in P]

# target:  P = R + 2 t N' Im C + t^2 N' D >= 0 for every real t   ==>   N'(Im C)^2/D <= R
def target_parts(ring, Np):
    im = ring.average(pmul(Np, ring.C), True)
    return {k: -2*v for k, v in im.items()}, {k: Q(v, 4) for k, v in ring.average(pmul(Np, ring.D4), False).items()}
def same(p, q):
    return all(K.of(p.get(k, 0)) == K.of(q.get(k, 0)) for k in set(p) | set(q))

# ------------------------------------------------------------------ flat certificate
HEX = {(1, 0), (0, 1), (1, -1), (-1, 0), (0, -1), (-1, 1)}
KAPPA_FLAT = K(Q(64, 9), Q(-16, 9))
def load(name):
    with open(os.path.join(HERE, name), encoding="utf-8") as f: return json.load(f)
def load_flat():
    d = load("cert_flat.json"); out = []
    for b in d["blocks"]:
        W = [[K.of(x) for x in c] for c in b["W"]]; n = len(W); S = [[None]*n for _ in range(n)]; it = iter(b["S"])
        for i in range(n):
            for j in range(i, n): S[i][j] = S[j][i] = K.of(next(it))
        out.append((b["m0"], b["m1"], W, S))
    return out
def check_flat(cert, kappa=KAPPA_FLAT, pd=True, verbose=True):
    ring = Ring(True); bl = []
    for m0, m1, W, S in cert:
        if pd and not positive_definite(S): return "S block not positive definite"
        n = len(S); J = len(W[0]); assert J == len(m0)+len(m1)
        nz = [[(i, W[p][i]) for i in range(J) if W[p][i]] for p in range(n)]
        X = [[K() for _ in range(J)] for _ in range(n)]            # X = S W^T
        for p in range(n):
            for q in range(n):
                if S[p][q]:
                    for i, x in nz[q]: X[p][i] = X[p][i]+S[p][q]*x
        H = [[K() for _ in range(J)] for _ in range(J)]
        for p in range(n):
            for i, x in nz[p]:
                for j in range(i, J): H[i][j] = H[i][j]+x*X[p][j]
        bl.append((m0, m1, H))
    R, X1, X2 = expand(ring, bl); T1, T2 = target_parts(ring, {ring.one: 1})
    if not same(X1, T1): return "t^1 identity fails"
    if not same(X2, T2): return "t^2 identity fails"
    if not K.of(R.get(ring.one, 0)) == kappa: return "constant term differs from kappa"
    for k in R:
        if k != ring.one and not any(k[2*s:2*s+2] in HEX for s in range(3)): return f"harmonic {k} is not killed by column orthogonality"
    if verbose: print("    flat certificate:", len(cert), "PSD blocks, sizes", [len(c[3]) for c in cert], "harmonics", len(R)-1)
    return None

# ------------------------------------------------------------------ universal certificate
def load_universal(): return load("cert_universal.json")
def norm_power(ring, slot, n):
    p = {ring.one: 1}
    for _ in range(n): p = pmul(p, {add(ring.z(slot, i), ring.z(slot, i, True)): 1 for i in range(3)})
    return p
def generator(ring, a, b, g):
    """class A: (traceless form in u)|u|^(2a-2) * monomial of bidegree (b,b) in v and in w
       class B: (traceless form in v)|v|^(2b-2) * monomial of bidegree (a,a) in u and (b,b) in w"""
    cls, (i, j), k, l, kp, lp, sg = g
    s = 0 if cls == 'A' else 1; d1 = b if cls == 'A' else a
    if cls not in 'AB' or sum(k) != d1 or sum(l) != d1 or sum(kp) != b or sum(lp) != b or min(k+l+kp+lp) < 0: raise ValueError("degree")
    form = lambda x, y: {add(ring.z(s, x), ring.z(s, y, True)): 1}
    T = form(i, j) if i != j else padd((1, form(i, i)), (-1, form(2, 2)))
    if i == j == 2: raise ValueError("trivial")
    rest = [0]*18; o = 1-s
    rest[6*o:6*o+3] = k; rest[6*o+3:6*o+6] = l; rest[12:15] = kp; rest[15:18] = lp
    return {q: sg*v for q, v in pmul(pmul(T, {tuple(rest): 1}), norm_power(ring, s, (a if s == 0 else b)-1)).items()}
def check_universal(d, kappa=None, pd=True, verbose=True):
    ring = Ring(False); a, b = d["a"], d["b"]; kappa = Q(d["kappa"]) if kappa is None else kappa; den = int(d["den"]); bl = []; sizes = []
    for B in d["blocks"]:
        J = len(B["m0"])+len(B["m1"]); H = [[0]*J for _ in range(J)]; it = iter(B["H"])
        for i in range(J):
            for j in range(i, J): H[i][j] = H[j][i] = next(it)
        if pd and not positive_definite([[Q(x, den) for x in r] for r in H]): return "H block not positive definite"
        bl.append((B["m0"], B["m1"], H)); sizes.append(J)
    R, X1, X2 = expand(ring, bl)
    Np = pmul(norm_power(ring, 0, a-1), pmul(norm_power(ring, 1, b-1), norm_power(ring, 2, b-1)))
    N = pmul(norm_power(ring, 0, 1), pmul(norm_power(ring, 1, 1), norm_power(ring, 2, 1)))
    T1, T2 = target_parts(ring, Np); sc = lambda p: {k: Q(v, den) for k, v in p.items()}
    if not same(sc(X1), T1): return "t^1 identity fails"
    if not same(sc(X2), T2): return "t^2 identity fails"
    tgt = defaultdict(Q)
    for k, v in ring.average(pmul(Np, N), False).items(): tgt[k] += kappa*v
    for g in d["generators"]:
        c = Q(g[7])
        try: p = generator(ring, a, b, g[:7])
        except ValueError: return "generator outside the null classes"
        for k, v in ring.average(p, False).items(): tgt[k] += c*v
    if not same(sc(R), tgt): return "t^0 identity fails"
    if verbose: print("    universal certificate: degree", (a, b), "blocks", len(sizes), "largest", max(sizes), "null generators", len(d["generators"]))
    return None

# ------------------------------------------------------------------ exact lower bound: algebra Q(sqrt7)[sigma, i, sqrt3]
C0 = K(8, -3); SIG2 = K(1)-C0*C0                   # cos(delta), sin(delta)^2
class Z:
    __slots__ = ("d",)
    def __init__(s, d): s.d = {k: v for k, v in d.items() if v}
    def __add__(s, o):
        r = dict(s.d)
        for k, v in o.d.items(): r[k] = r.get(k, K())+v
        return Z(r)
    def __mul__(s, o):
        r = {}
        for (a, b, c), x in s.d.items():
            for (e, f, g), y in o.d.items():
                v = x*y
                if a and e: v = v*SIG2
                if b and f: v = v*-1
                if c and g: v = v*3
                k = (a^e, b^f, c^g); r[k] = r.get(k, K())+v
        return Z(r)
    def conj(s): return Z({k: (v*-1 if k[1] else v) for k, v in s.d.items()})
    def rational(s): assert set(s.d) <= {(0, 0, 0)}, "not in Q(sqrt7)"; return s.d.get((0, 0, 0), K())
def zr(x): return Z({(0, 0, 0): K.of(x)})
OM = Z({(0, 0, 0): K(Q(-1, 2)), (0, 1, 1): K(Q(1, 2))}); S3I = Z({(0, 0, 1): K(Q(1, 3))}); IMAG = Z({(0, 1, 0): K(1)})
def fourier():
    pw = [zr(1), OM, OM*OM]; F = [[S3I*pw[j*k % 3] for k in range(3)] for j in range(3)]
    e = Z({(0, 0, 0): C0, (1, 1, 0): K(-1)})
    return [[e*r[0], r[1], r[2]] for r in F], F
def amplitudes(U, V, mul, plus, zero, sqrt_scale):
    """Expand creation operators directly.  Returns dict pattern -> (alpha,beta,|scale|^2) without the factor sqrt(prod z!)"""
    m, n = len(U), len(V); res = {}
    for star, sites in ((0, "A"), (1, "B")):
        for s1 in "AB":
            for s2 in "AB":
                cols = [(sites, 0), (s1, 1), (s2, 2)]
                rng = [range(m) if s == "A" else range(n) for s, _ in cols]
                for out in itertools.product(*rng):
                    x = None
                    for (s, c), o in zip(cols, out):
                        y = U[o][c] if s == "A" else V[o][c]; x = y if x is None else mul(x, y)
                    key = tuple(sorted((s, o) for (s, _), o in zip(cols, out)))
                    r = res.setdefault(key, [zero, zero]); r[star] = plus(r[star], x)
    return res
def fact(key): return math.prod(math.factorial(key.count(x)) for x in set(key))
def exact_fourier():
    U, V = fourier()
    for M in (U, V):
        for a in range(3):
            for b in range(3):
                s = zr(0)
                for r in M: s = s+r[a].conj()*r[b]
                if not s.rational() == int(a == b): return None
    tot = K(); prob = K()
    for key, (al, be) in amplitudes(U, V, lambda x, y: x*y, lambda x, y: x+y, zr(0), None).items():
        w = Q(fact(key), 4); A = (al*al.conj()).rational()*w; B = (be*be.conj()).rational()*w; C = al*be.conj()
        re = (C+C.conj()).rational()*(w/2); im = (IMAG*(C.conj()+C*zr(-1)))      # = 2 Im C
        im2 = (im*im).rational()*(w*w/4); D = (A+B)*Q(1, 2)+re*Q(1, 2); prob = prob+D
        if D: tot = tot+im2*D.inv()
        elif im2: return None
    return tot, prob

# ------------------------------------------------------------------ floating sanity checks of the reduction
def rand_iso(rng, m, flat=False):
    if flat:
        k = m; ph = [rng.uniform(0, 2*math.pi) for _ in range(3)]
        return [[complex(math.cos(t), math.sin(t))/math.sqrt(k) for t in (ph[c]+2*math.pi*j*c/k for c in range(3))] for j in range(k)]
    cols = []
    for _ in range(3):
        x = [complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(m)]
        for c in cols+cols: d = sum(a.conjugate()*b for a, b in zip(c, x)); x = [b-d*a for a, b in zip(c, x)]
        n = math.sqrt(sum(abs(b)**2 for b in x)); cols.append([b/n for b in x])
    return [[c[i] for c in cols] for i in range(m)]
def info(al, be, r=.5):
    C = al*be.conjugate(); D = (abs(al)**2+abs(be)**2)/2+r*C.real
    return C.imag**2/D if D > 1e-15 else 0.0
def eta_direct(U, V):
    return sum(info(math.sqrt(fact(k))/2*a, math.sqrt(fact(k))/2*b) for k, (a, b) in amplitudes(U, V, lambda x, y: x*y, lambda x, y: x+y, 0j, None).items())
def eta_reduced(U, V):
    t = 0.0
    for X, Y in ((U, V), (V, U)):
        for u in X:
            for v in Y:
                for w in Y:
                    t += info(u[0]*(v[1]*w[2]+v[2]*w[1]), u[1]*(v[0]*w[2]+v[2]*w[0])+u[2]*(v[0]*w[1]+v[1]*w[0]))/8
    return t

def main():
    print("OP-0049 verifier: exact arithmetic, single thread, standard library only")
    r = exact_fourier(); tgt = K(Q(16, 9), Q(-4, 9))
    report("Fourier circuit: orthonormal columns, eta = (16-4*sqrt7)/9 exactly, probabilities sum to 1", r is not None and r[0] == tgt and r[1] == 1, f"= {float(tgt):.12f}")
    flat = load_flat(); e = check_flat(flat)
    report("balanced circuits: eta <= kappa/4 = (16-4*sqrt7)/9 exactly", e is None and KAPPA_FLAT*Q(1, 4) == tgt, e or "")
    uni = load_universal(); e = check_universal(uni); eb = Q(uni["kappa"])*Q(27, 4)
    report("all circuits: certificate valid", e is None, e or f"eta <= {eb} < {math.ceil(eb*10**6)/10**6}")
    report("universal bound is below 2/3 and above the Fourier value", eb < Q(2, 3) and float(eb) > float(tgt))
    if len(sys.argv) > 1: report(f"universal bound is below claimed {sys.argv[1]}", eb < Q(sys.argv[1]))
    rng = random.Random(7); worst = 0; top = 0
    for m, n in ((3, 3), (3, 4), (4, 5)):
        for fl in (False, True):
            U, V = rand_iso(rng, m, fl), rand_iso(rng, n, fl); x, y = eta_direct(U, V), eta_reduced(U, V)
            worst = max(worst, abs(x-y)); top = max(top, x)
            if fl and x > float(tgt)+1e-12: worst = 9
    report("sector reduction agrees with direct photon counting (floating sanity check)", worst < 1e-12 and top <= float(eb), f"max diff {worst:.1e}, max eta {top:.4f}")
    print("Negative controls (a control passes when the corrupted input is rejected)")
    neg = lambda name, why: report("control: "+name, why is not None, f"-> rejected: {why}" if why else "-> WRONGLY ACCEPTED")
    neg("flat certificate with smaller kappa", check_flat(flat, KAPPA_FLAT+Q(-1, 10**9), pd=False, verbose=False))
    m0, m1, W, S = flat[-1]; S2 = [r[:] for r in S]; S2[0][0] = S2[0][0]+Q(1, 10**12)
    neg("flat certificate with one diagonal entry changed by 1e-12", check_flat(flat[:-1]+[(m0, m1, W, S2)], pd=False, verbose=False))
    S3 = [r[:] for r in S]
    for i in range(len(S3)): S3[i][i] = S3[i][i]+Q(-1, 1000)
    neg("flat block shifted by -1/1000", None if positive_definite(S3) else "not positive definite")
    neg("universal certificate with smaller kappa", check_universal(uni, Q(uni["kappa"])-Q(1, 10**9), pd=False, verbose=False))
    bad = dict(uni); bad["blocks"] = list(uni["blocks"]); big = max(range(len(bad["blocks"])), key=lambda i: len(bad["blocks"][i]["H"]))
    bad["blocks"][big] = dict(bad["blocks"][big]); bad["blocks"][big]["H"] = [bad["blocks"][big]["H"][0]+1]+bad["blocks"][big]["H"][1:]
    neg("universal certificate with one integer entry changed by 1", check_universal(bad, pd=False, verbose=False))
    bad = dict(uni); g = list(uni["generators"][0]); g[1] = [2, 2]; bad["generators"] = [g]+uni["generators"][1:]
    neg("generator with nonzero trace", check_universal(bad, pd=False, verbose=False))
    neg("indefinite test matrix [[1,2],[2,1]]", None if positive_definite([[Q(1), Q(2)], [Q(2), Q(1)]]) else "not positive definite")
    neg("singular test matrix [[1,1],[1,1]]", None if positive_definite([[Q(1), Q(1)], [Q(1), Q(1)]]) else "not positive definite")
    neg("claim that the Fourier value is 3/5", None if r[0] == Q(3, 5) else "exact value differs")
    U, V = rand_iso(random.Random(1), 3), rand_iso(random.Random(2), 3); V[0][0] *= 1.5
    s = sum(abs(q[0])**2 for q in V); neg("non-isometric input matrix", None if abs(s-1) < 1e-12 else f"column norm^2 {s:.3f}")
    print(f"{'ALL CHECKS PASSED' if not FAILED else 'FAILED: '+str(FAILED)}  total {time.time()-T0:.1f}s")
    return 1 if FAILED else 0
if __name__ == "__main__": sys.exit(main())

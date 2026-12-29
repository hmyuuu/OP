#!/usr/bin/env python3
"""Verifier for: How much sooner can adaptive control find which half of n spins feels a field?

Python 3 standard library only.   python3 -I -B verify_proposal.py [--candidate FILE.json]

Exactly half of n spins (a set x) feel H_x = (1/2) sum_{a in x} Z_a for a total time T.
EXACT = integers and fractions.  FLOAT = double precision, used for support only.
"""
import base64, itertools, json, math, random, sys, zlib
from fractions import Fraction as F
from math import comb

FAILED = []


def check(label, ok, kind="EXACT"):
    print(f"[{'PASS' if ok else 'FAIL'}] {kind:5s} {label}")
    if not ok:
        FAILED.append(label)


class Bad(Exception):
    pass


# ---------------------------------------------------------------- adaptive protocols (exact)
def solve(A, b):
    """Exact solution of a square rational system."""
    n = len(A)
    M = [list(map(F, r)) + [F(c)] for r, c in zip(A, b)]
    for i in range(n):
        p = next((r for r in range(i, n) if M[r][i] != 0), None)
        if p is None:
            raise Bad("singular weight equations")
        M[i], M[p] = M[p], M[i]
        inv = 1 / M[i][i]
        M[i] = [v * inv for v in M[i]]
        for r in range(n):
            if r != i and M[r][i] != 0:
                f = M[r][i]
                M[r] = [a - f * c for a, c in zip(M[r], M[i])]
    return [row[n] for row in M]


def class_sums(re, im, dist, k):
    """q_r = sum over ordered pairs (x,y) with |x minus y| = r of conj(v_x) v_y (always real)."""
    q = [0] * (k + 1)
    N = len(re)
    q[0] = sum(a * a + b * b for a, b in zip(re, im))
    for x in range(N):
        a, b, row = re[x], im[x], dist[x]
        acc_r, acc_i = [0] * (k + 1), [0] * (k + 1)
        for y in range(x):
            r = row[y]
            acc_r[r] += re[y]
            acc_i[r] += im[y]
        for r in range(1, k + 1):
            q[r] += 2 * (a * acc_r[r] + b * acc_i[r])
    return q


def verify_protocol(c):
    """Check an m-step protocol. Return T = m*theta. Raise Bad if it is not a perfect protocol."""
    n, m = c["n"], c["m"]
    if type(n) is not int or type(m) is not int or n < 2 or n % 2 or n > 14 or m < 1:
        raise Bad("n must be even, 2 <= n <= 14, and m >= 1")
    tau = F(c["tan_half"])
    if tau <= 0:
        raise Bad("tan(theta/2) must be positive")
    k = n // 2
    X = list(itertools.combinations(range(n), k))
    N = len(X)
    S = [frozenset(x) for x in X]
    dist = [[k - len(a & b) for b in S[:i]] for i, a in enumerate(S)]
    p, q = tau.denominator, tau.numerator          # exp(i theta) = (p+iq)^2 / (p^2+q^2)
    ur, ui, R = p * p - q * q, 2 * p * q, p * p + q * q
    pw = [(1, 0)]
    for _ in range(k):
        a, b = pw[-1]
        pw.append((a * ur - b * ui, a * ui + b * ur))
    ph = [(a * R ** (k - t), b * R ** (k - t)) for t, (a, b) in enumerate(pw)]
    V = c["vectors"]
    ins, outs = [], []
    for v in V:
        re, im, h, s = v["re"], v["im"], v["h"], v["step"]
        if len(re) != N or len(im) != N or not all(type(z) is int for z in re + im):
            raise Bad("each vector needs C(n,n/2) integer entries")
        if not (type(h) is int and 0 <= h <= n and type(s) is int and 0 <= s < m):
            raise Bad("bad h or step")
        ins.append([F(z, N) for z in class_sums(re, im, dist, k)])
        t = [sum(a < h for a in x) for x in X]     # spins 0..h-1 are 'up'
        r2 = [a * ph[j][0] - b * ph[j][1] for a, b, j in zip(re, im, t)]
        i2 = [a * ph[j][1] + b * ph[j][0] for a, b, j in zip(re, im, t)]
        outs.append([F(z, N * R ** (2 * k)) for z in class_sums(r2, i2, dist, k)])
    size = [comb(k, r) ** 2 for r in range(k + 1)]  # number of y at distance r from x
    A, b = [], []
    for s in range(m + 1):                          # Gram matrix before step s; s=m is the end
        for r in range(k + 1):
            row = [(ins[i][r] if V[i]["step"] == s else 0) - (outs[i][r] if V[i]["step"] == s - 1 else 0)
                   for i in range(len(V))]
            rhs = size[r] if s == 0 else (-1 if r == 0 else 0) if s == m else 0
            A.append(row)
            b.append(rhs)
    if "weights" in c:
        w = [F(z) for z in c["weights"]]
        if len(w) != len(V):
            raise Bad("wrong number of weights")
    else:                                           # find independent rows, solve, then re-check all rows
        rows, ech = [], []
        for i, r in enumerate(A):
            v = [F(z) for z in r]
            for piv, e in ech:
                if v[piv] != 0:
                    f = v[piv]
                    v = [a - f * d for a, d in zip(v, e)]
            piv = next((j for j, z in enumerate(v) if z != 0), None)
            if piv is not None:
                ech.append((piv, [z / v[piv] for z in v]))
                rows.append(i)
        if len(rows) != len(V):
            raise Bad("weights are not determined; give them explicitly")
        w = solve([A[i] for i in rows], [b[i] for i in rows])
    if any(z < 0 for z in w):
        raise Bad("negative weight")
    for r, rhs in zip(A, b):
        if sum(a * z for a, z in zip(r, w) if a != 0) != rhs:
            raise Bad("the Gram matrices do not match")
    return 2 * m * math.atan(float(tau)), w


def explicit_gram_test(c, w):
    """FLOAT test that does not use class sums: average over all n! relabellings, step by step."""
    n, m, k = c["n"], c["m"], c["n"] // 2
    X = list(itertools.combinations(range(n), k))
    N = len(X)
    idx = {x: i for i, x in enumerate(X)}
    th = 2 * math.atan(float(F(c["tan_half"])))
    perms = [[idx[tuple(sorted(g[a] for a in x))] for x in X] for g in itertools.permutations(range(n))]

    def twirl(step, after):
        G = [[0j] * N for _ in X]
        for v, z in zip(c["vectors"], w):
            if v["step"] != step:
                continue
            f = [complex(a, b) for a, b in zip(v["re"], v["im"])]
            if after:
                f = [f[i] * complex(math.cos(th * t), math.sin(th * t))
                     for i, t in enumerate(sum(a < v["h"] for a in x) for x in X)]
            for g in perms:
                for i in range(N):
                    for j in range(N):
                        G[g[i]][g[j]] += float(z) / len(perms) * f[i].conjugate() * f[j]
        return G

    def gap(P, Q):
        return max(abs(P[i][j] - Q[i][j]) for i in range(N) for j in range(N))
    e = gap(twirl(0, False), [[1] * N for _ in X])
    for s in range(1, m):
        e = max(e, gap(twirl(s - 1, True), twirl(s, False)))
    return max(e, gap(twirl(m - 1, True), [[float(i == j) for j in range(N)] for i in range(N)]))


# ---------------------------------------------------------------- fixed probe
def poly_mul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return r


def fixed_probe(n, t):
    """delta = pi - T with tan(delta/2) = t rational. Return (overlaps for r=0..n/2, P_w up to scale)."""
    c, s = (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)   # cos, sin of delta
    cosj = [F(1), c]
    for _ in range(n):
        cosj.append(2 * c * cosj[-1] - cosj[-2])
    Q = [cosj[abs(w - n // 2)] for w in range(n + 1)]
    out = []
    for r in range(n // 2 + 1):
        f = [F(1)]
        for _ in range(r):
            f = poly_mul(f, [1, -2 * c, 1])                 # 2 cos T = -2 cos delta
        for _ in range(n - 2 * r):
            f = poly_mul(f, [1, 1])
        out.append(sum(a * b for a, b in zip(f, Q)))
    return out, Q


def probe_state_gram(n, T):
    """FLOAT: build the 2^n amplitudes, apply the field, return the largest wrong Gram entry."""
    d, k = math.pi - T, n // 2
    P = [math.cos((bin(z).count("1") - k) * d) for z in range(2 ** n)]
    tot = sum(P)
    X = [sum(1 << a for a in x) for x in itertools.combinations(range(n), k)]
    e = 0.0
    for x in X:
        for y in X:
            g = sum(p * complex(math.cos(T * u), math.sin(T * u)) for z, p in enumerate(P)
                    for u in [bin(z & x).count("1") - bin(z & y).count("1")]) / tot
            e = max(e, abs(g - (x == y)))
    return e, min(P)


# ---------------------------------------------------------------- lower bound on T
def one_fault_time(m):
    """Lower bound on the time to find one faulty spin among m (sources.md, Section 3)."""
    s = math.sqrt(1 - 1 / m ** 2) if m % 2 else 1.0
    return 2 * math.acos(1 / math.sqrt(m)) / s


def rate_test(m, trials, rng):
    """FLOAT: d(phi)/dt <= 1/2 (sqrt(1-1/m^2)/2 for odd m) on random state families. Return largest ratio."""
    worst = 0.0
    for _ in range(trials):
        D = 2 ** m
        psi = [[complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(D)] for _ in range(m)]
        if rng.random() < .7:                               # start near a common state: the tight region
            base, e = psi[0], rng.random()
            psi = [[a + e * b for a, b in zip(base, v)] for v in psi]
        psi = [[a / math.sqrt(sum(abs(z) ** 2 for z in v)) for a in v] for v in psi]
        S = [sum(v[z] for v in psi) for z in range(D)]
        nS = math.sqrt(sum(abs(a) ** 2 for a in S))
        dS = [sum(-0.5j * (1 - 2 * (z >> x & 1)) * psi[x][z] for x in range(m)) for z in range(D)]
        rate = abs(sum((a.conjugate() * b).real for a, b in zip(S, dS))) / nS
        sinphi = math.sqrt(1 - (nS / m) ** 2)
        lim = 0.5 * (math.sqrt(1 - 1 / m ** 2) if m % 2 else 1)
        worst = max(worst, rate / (m * sinphi * lim))
    return worst


def tight_family(m, phi):
    """FLOAT: rate divided by its bound on the family that should saturate it (must be 1)."""
    zs = [z for z in itertools.product((1, -1), repeat=m) if abs(sum(z)) == m % 2]
    c = 1 / math.sqrt(1 - (m % 2) / m ** 2)
    psi = [[(math.cos(phi) - 1j * math.sin(phi) * c * (z[x] - sum(z) / m)) / math.sqrt(len(zs)) for z in zs]
           for x in range(m)]
    norm = max(abs(sum(abs(a) ** 2 for a in v) - 1) for v in psi)
    S = [sum(col) for col in zip(*psi)]
    nS = math.sqrt(sum(abs(a) ** 2 for a in S))
    dS = [sum(-0.5j * z[x] * psi[x][i] for x in range(m)) for i, z in enumerate(zs)]
    rate = -sum((a.conjugate() * b).real for a, b in zip(S, dS)) / nS
    bound = m * math.sqrt(1 - (nS / m) ** 2) * 0.5 / c
    return rate / bound, norm


DATA = {}
DATA[4] = r"""
c-
p0s;flgA5QN`le{V6HP0}W>QpzFH!voJdwD?DS_uEu$lS&jk(hM{(Uv`F^VGqF|e2+S;_aEE!?h^uNV^*FR5KjGO_&FRQv}ZUD{VxQCu!W!z4!xWbPOC%s
5>l&hTHOWjHX3bovsLT~6R}FoatBq~);P-
xB2kSEBO9#9Sm9cW35*&!*TOGw^fVcnXm$^hPR5NFT&<Q;<|@oGj(_TTWjX^GCs%56OG(F~S_<&<SEg|+mDGczG~?rq+AXC_{ddT#C5OBK@S-JgInH-
hk&ka9M$M&+d?OUU8LGSd0iv$eF#
"""
DATA[6] = r"""
c-p;I?QYvJ415>;rZ7?8@~afVPz)J5VC#l9=%1qRzM~Q+l3^=p1`IJTGG$vwi8|_CJ*z2_`lTjM>hSpd_382FcQq-S%a@X}BK5ZacKH4Bs-
}l`^?KO<QIjF{q$VcyvWJ)Hrr(a#4~+6)=%(N9gZkmz{~C_#aCRP!$p%Z>$3WJg!44jq&@hq2wA_hz)MYtQFb0hz589cYr&4gA9VPtRK;GfcU?>dfF!Z|f
8f)(pwWgg9_kz%FY-Wzwgj@&NUca`e&+995RLGY)=dQo8R_4?jV!z$dw#_9CKrtsFaBdu#EN-vS^RiwcZkTIq%YU(UHYG{CT{Rz1*Q)b;ZFAO~WJ)*;z+p
NY822uqjl;(*Np1$fCbTf_?V*j)b}FQ?KX0<S3qJvu6>@NV2F5b8pr0hwx#njUfv7tQD;)@5f{3ueMur4rV(~K`)Hxq%TIa}#?qqqZgqd=Q@;oLEUC02Ij
Z!FJ#qcF9x&t-2h2>dRAb_nw@%-H|m}*-
jiF)vo1NXsJSeHF*F~ND&G)Hb=(6xj%AXzCJ%?MoRVBFh58<?wsnNwg3>Hb%{zoxoAjWUwCu@J6bgLGk6s5R}REZhfM)X%36IS*jY*Gx-QI@y-
LvnB?grAU``vo5zV=;~oR3`r?DO{7e9bJY!ra{^~6Lors7k>c-yrz%Ds=aX7S<XBJ-I>l5~fogSi7B5?T485m19p(*q6e93q@2_Oag{Q^-
t=gD!B_c;5j>n>d)i&hPthvmngD8ZYMd7Nvp&JXPMJz3(uc4`9^-=bf5<;TDCq5|gb=h24(%gOg1;;&84*
"""
DATA[8] = r"""
c-rk+-LBjw5Plb5W7YiQ^D5C%6;-KHsZFaS%1xAa?|g&3i*3Mo*PCps$TPF&m|<+gz<dmR?LKrbL3Dq0FHUry-
+uV@{o6l(?_N6T{4YU{o#?*2`|b1JA3t?3Z@zY)KEL~?dl^LczI!pE`}mITO7S$;tLXlqFL^VFr@3CgiMiP%H=CN9Z4Ba8?xp)*2sI41^4!&G6z$YY_0)X
Kll0_Cy&UjqIU&D;Fo(tWc*bD?zsiW&&nk{Q$cGDK+W2vn8@a_>$5CjStTp-ksDz|(X`N6?j9w@$dTVHW(+~YAiG$;z(V)W2e`_vd6@v<>#wO0O(x4(W-
5WK3C4KDDldPc6rg9HSI>Hk7I*Oj8g)A1pF(DB0SSXHuNA-)hcYBaJkiNlD0~jY9b^J)r(L5gD1%nvz0#=LzT0<IY6xpbx;KZJqSD|?aD-1iT7xW}a-
eTwr<=Mts^)O(dCI`)xq;+$rN<0r!RT$Vqd_en<Jt@gCyy)pY@fe4GL9Yz3W7?GHMMe^EDe^r2f#ccuOCENPm0g9hYs^@XM@1OxEaCe_aZGzhkRz<cqwU{
NBO?~`Mc^KhO~Q?NKB8M<6_)%6o2_~)F1zGFbFf=5N1&B3YE3kPFGPK!%7VIQMKtU#)UO%6nPFJUF{Y9Q<6ef>7?}pGUyI?oK%xoZLcJOmtdc8C7X_;ond
F*hhF&FP*5s2bTSLW=R0h6kv4p~E$Xo6#ig`3Cvs2Ri-TMiV&<&c&&`){>Jf6PY5fkc=BB0*DQJN#kh#-
#n8;p29MHmJv(Ch=I#A&W)J15$L7r<!%N6}>(uMW#}4_(6*rH>U&m_VwO>M~VWJU2cLQIQ`_7HvRCL&S0n3uHhXqnRBc)J!-5F-^u8s7-
V!8hRW$5U9{KbdQQiLjk{u7%1<o-@4{e3k;H56;h*`M~hZ|oaN>>*jvz8ky2}pWjkI|I$onr`;KsR7DC$<>SY8p?ZWyR=_-
{PzbvHDO?+*UO|Gj~wuxy7Rwy?Pd)dbKWXIGJNFvQe^I(>Gt+U*s(^B^=JBOc@4o~txx4O3Dqg=A3`MRY}xn#b|T`38^QQXT?sfAi}ikyL^XWKiZn-
dFsKLDQbBD6su&X&dT8dc%tk{@pWkoJmG7u4*6@-my~h@b!$6|ZRnkT@;Ufm{r)uLw-iN?CGdL2*JsjUpHkyole)8C8xB6affw0F^N!qZ(L8fPnoiV^P9g
=vIPWSY?t`sYiaCVZ_?|2vf1-
))R;)@|;PscqA|4u_BU;5+jD=SEX8UZI9dpH0Y*toM*z?Wnd6S{{#g~{Uu4ExqvX=AUM&5%>*__AI0maxRT)Tg$Y82h)tEpyO0L=HUkD=I13o3*aiTfQd0
y$9Udd+Z=vW#?3W`!ofW%qJN0PR20q71Gw%R7a>bO8bv%{h^mIf#&hlZg??mLS4g(-&YzeTEx6=?tn%KoOvCihB_f=w=*jMw>r&wuFspX?-
Lg3Mi@lHPhnPeKsn0z#^^{1CmwIVDl4NE=epe-
k*Z>du(*zZo>9i?xfnbz1T32Jy9iZ67W?!a73#xP;+m2%L~V_e!&%+Rr82;yU&*A5xyGfcEShbC6UEe<<~SHWEJ&zxj1F*hA^)RL14oWc$qCXmDCoYfHLb
c$nv-
?~{3IcDk%FI+6~1JCmGLXM+lk37t&##)rhPH|mLaGjw|aOx$)M|2Ckz@cZ`YtTt)xh1tl^xL#%xnxV;U+LC*_0p8eT@R?E7d++D7Xrv?Nj@PO;1#i#{xwT
3rhjFYx9MM*<%8+ph#9X;(c?n>xFMjrgtb~z#EM&<$L5^&1?F55XEif?N$Vt64H_Em_Mws={K>;}ACNMOMH|7C??cCvbw5%hX@dhX?T3rU_{tT;Z|8ItSU
BHGrKxt!=U8dw%BW5!@xX^mZl?N(xu<TO%3Xa)Cn7ixdD=#<dg+$ZbnHEK>!m3zhP2tjuymU>cQ3toH!<O(`n9q(S9)kVj8o&x+00#yT%9%Cz28R5Q&u(7
O|`JtSzqk3Z>V0HA$_HL>h6>#RPJP2$LZo8(sr>?FU@QWBqQgZy7kfpCEbXCRa$Bw`<vqyog!mHKjAZNHS4W7?RxtYTmRRwwOyQ?na;zUA`l&)m`~`@Uh*
lOGlaDIsri^YCGZ=Q%2tf#cA~eb&^>kQw72l`N~CnpCpK>vU&Pt=j*ES7NY9O6r$liYp7&7EWFxH+kk&<_i4#*=V2cwA7IGLq#f*KJKFmooEwE8b#k^T-
<Nho%M{epY8s(OQCJivn*=M$jy-eO{n2v1Y04|PlBf-Qc9p#iq=7XUg`L?(XLbKW^=fk1MWqV?aR|_$bEwMK<+ITe7jkQBLI_}hRqRYio=|EPJ^JpsY3B0
)Pf^F4!iU6Cd69}jK`2#t2I&?!IY~-
)R5j#B}64WQeiVK_{RC%lvxJ9SPaFm44wAHM);uITVcZHmx%6iCit6qV<z0#?+8gx=BJ4?=0y(^3B*|lQBXL)^<^h$P*y<KH|KLN&j{q`@y&7YP
"""
DATA[10] = r"""
c-rlq?QZ0{k%sTZza>QcCeN(|2a6y$i!894T_gwj6Xf2vp0_B+Gt=YgZny3BSa4Ie)e>1O@k^|?-umamUmt!6+w$-~55JV<;rBoN^*{ddr~m%XhhH8-
D1XQ$JS-3Y`0dZX|L@=a{_x8m|M~Fu-+%kRhhOaazv%kE{bpywa{PS4pI?`U|FTx|$89-&KH<-
=|62CpAZR#<b2xZwN!D26(&|{&l;g67o)#O>)>Qg3Mp)LG?Vr$=FcN2@-
>~M*F3Q;&@@9X<)R$@}LW)bT%UZhqGwiaI%2GmEQns^UYs=cgSaNJj4wiY~nvltATXM@wP2^qd;xyVk@Gs~2p6mPuZY2-
$Ql`qDawty)O9DheBt)w&sYI6WUJX@<s(Br)vea6&M-
8Y0wMaqIRNU2Y=<Q;?y>&l3hS_77y@z4eJI`^v<KuC7&BHP9A3yIn@TWQOuY(2G8yrFjM>>^kHF!7a(97MYcU=?gvq<b=xpfNL&-Ph)A-
t3HDJy+X>H4WUpLj>hEiR2t8T+!vob9g`mbLe^q+FI{zu00)OY3ndWm$79OHA7JXiJRR$yiqHLWH>3?^?)&lXEM^{>rH>A+oDsH}q_0V$4g-
lv&xysBKA=trp8U?Ry}B%?`GDa<!7W5`XJl>3)%})@|HRMxJFICa>MMnYh-PVq|;Ae%G+nuDUivx4%NM(|HyiHgaK4Xk_ZG%I8HJLu8>+qE#nb#w&_YO=9
+c=GnGi80MX6W~N+&$uYu`hW#pbfysaxl}AHwMWgfB58C9?7hF<xhux_AgJ)+Yu`$HeTs)S>Qz&*}psuZ3$!I+ddk$P~YDBsA#Jq5BGYxB7Eb`PWD{kS|)
$$;#l}sZ!xMV7m!nHFs_@l59)-6*+MdqL(V|cQ^b<V!4exdI0TZ89?hR~E$hVo2@=u%2Wy=r`}aLP#Ae%hN*oZEQZug6D*$@k+-
|GHT#6noZ*8ne5m22nM2tZFGyfAKKc>?1pCQ)*n4p<HNq+No1hq)o0g&NZqhanQg1g<ayidUliFZP}2Y+A1AEHKJ=I^{GfHwB?lMyPmokPqm_Xb+w?5WXj
HMHou6(mgudKj-@?MwhGHapQdxu%hlcK_w@fCyxmz7HG!-
Eea4dJ`ObM$GG9h*#c)B;qxHVV*EEd<jrfKBJ9?I1|LD|y1s7XCU!s1je=lu69iC*pp9$J?pWi)Zx0kuiI?OZM;-|KG^4pJpJFE5MO(<RKxfdy@BK-
U=?!s+*&R_n_)4P~)7k<;7yRvrWJSuzs|Ga3yl{t0tz1r@YiBs0sc~#6e-
Xnak73}jr+4}h{Q?bF}mgyxLzqKs4*40OBFUQW?@$;hLwB_ZiPb}kIQnn@3Ez>>8a_dybxH=trIi2oFmY1Yw4L<ucFh*NWrD{w6_ej}ZDQ=nWNtRouxLuz
Py_`<>B+E<Eb5s6~Z5<&jB|Y~MPU?(w<!$GtTA%y8YvH%a<ws?VZ_=l%^m~<ijie{i(|I=sdnezX`><bnPP+28bJO$Ym3J-
tHn}|iiRp{aXRGf!6nW9bUwytm*R3_#y7swGZ1Jpg<!$GtT*q1IPQ<u%e&?pP)o;?Fl5f&I$?}qWPo*zkWBbxVJ}c$k&q^=3_uQ1WcviY6S#F)*xhY_A{3
;!KIjxs_lI11$o=Q(A`KU>L+nqHJAop=N4#(l=KOAP<!;JfM3fw*CY7}Zw4yLw*Wp}D9ag-%9!-
Ca{DF~|>H{rf)%?&uOfKn5XvE;B+`!BSyq@DzYi>WTjZVD{V@hG*s0FkvZF_FVASV2Fw>S)QdwIz1PW`IK5?2bOMj)@zZEmHFIr_DgndIvGen{5>$G$ocX
CX2Q=BhXCl2T3PPgkWQ9(x(XICFGN>C6=+n%s?*!*>J!k@TB30DpSGI{taa+eBT{)wbuP?U6i#0E6XFu$?x3AXiV4>mFG-RQ7RjR+b)q^$yY9G{;+bR@*1
k64O1&i1zT9##9OXOkX*om);{{M`dCBAF)w_X1>xk$36@F8AUCscq*Pf?S3piYoud`jdRr{ZAq;G6OV=}J$5oihCYUkh_6fZev{u;Ij^-
j*<03bO5`;tzR<d;m5U#xV3b!l&YZ_p(4goe3n5)&P1v*a}`$#JwW~gjXHQ)0pzO6glfm?uOd&}+qm#Ht<MON7m1?r66L59=~y0W+F_|0!F;hmN~qAuebU
U-~?Z#HSyI<Mi83}HgEifW7FL^t(S>-
v$tw+Sn37bn$dVyW%FkSV*mXL}Z4Pq<=Ib%}~Klud0Ss2eX`4(+O+fS}nM8cz`gt959sAv0@2rX|aM%m%K@vqlbkJYavp!>(N)(A7idn_#wnwHn?ald5i^
AwWfB6^H(kH+U{bCS)@ifvk3aM%imork<%?%wF41SL64dpVGys&8PtZl7rmX$QrZn7hn}}f}gV}9!#Ba3$nL18)2k%>lqyk6KG|dNN`6e(KnaiUr5Y5tp&
%YuZ2$7t^4E*0Nkc6E1(A^onaaDg;~>dIeh-ae~{V9hPE&r57wTTH^FuTvLEi+z(fp0(S|=8e)TPAdK-lF5HTR}h=(BWbW^^LRkRY>$II;A1y-
EeA`>>_Aok@#9(@j_%#*>}Cy(CFq&((`kr*$SIz=Fn85o(Ab94lKl%Cc=vlMp)NcKd-)$qDmR!M#iH2X3%Bx$JDjBZUZ*-
4GgN#q(J(s83I0=TRF@gP&w0)b3W%}$pQ8IX7+zWU%f757(2<PU{K3L54CfHUf<kq3n6Jdg-bngvYJx(BBdh%MqsKJ8e=@RJZ32;$*<VBM)P=;kC^4XdF%
HHxaTvT{in6M0f()=`9}55eH|L^OokxG%p2txq)K>+8xN&L(0Fmud(r-`#hm(3l$2LNdwP04k8wDzq+(?ufx3foH}r-ZmG}<`e0-
sQ_`7kXbePn0}MhscJ%@b1(<lgJp%L2N^WDRMr~yf1u@QjV5Z8K*J}~Azz3lg#W5W$Ak1{|7svpTZ&X)U})Y`57MNzXjofi{z4S@0`Qd!i$J-
NRCPFd>f)zDpSS2&aMf#7W!k5><SWQ12ZZ6{sN4g<#>ZtA=i_jYBt`33PE~>2<-W2=(5ABW|3HA-45Ge1YpT@di<@D>%f%-6g3*=4dXDp21FCjnp-Ivw((
Q8M_~bQeKgny)qu+REaCnOYWA2f@O<HT*Njmg$|LGq5#$N+@yzVc0NBSZGgnpCHr>yjweXgIXACWj?MENtHljPZZMtaG;=ceaB?=Qh^a`{0SA`?7u_~g}p
*TS!r`Mb~Z$rPzgf#*SYb6e{>pNlSj{*zDqymI!J-
*GaR_{HZV%KR#so>T6ZpJ%2Owm{YrFFhn}%3X4}VOAF(c&Y#X=blBoaemK#*xCF#9m;u5IqxpP<#(LS<>}Pb(r_M{iw+U`mow6fGdMTpEuEF_PM}-
ocWz49c)m)9a-
LDnJ<0NtdrzgOD~6;ML)cdgL8R^x_r<YPS$Nw7A!HF{wVgaY1?NGcY*SZha{eh5qa4N|H<Gb0pC_Yw$3&Gd!WY<Au;Z5k0hSX%$xv4rpRjR>b&40JY7${5
l5w&)Kmp69>~|RKd)tix_;?q9JUp0+aiC=|1F{tj+1q5qEVAotLg1`e<yOo+wLyclP3EeE84Wl=YO)CSNron(_=1~Pn6C%TnYO}`hv^{82t7o{RWYQ6S{%
~RWUb&@E2x&8yi8iE!N1e(Ze6W%kE6r}a-(2R6<7ksID0(0bqO+Sv?~0Otc>DVLpj~9cG@vF-&Lo>5?n*-HYJ2<G8aV`fF=qpWW@t4*uE-
8TA5<S#h>jlQfYZSHo;o#5m_66k*%nyU=}qIN|mWjTxKe~i>6LM5$BVHbXN8{*%ce4{n`rMFy&O)Nb3e{W}0lVF;;5S^;!m)fL^F^-
kzURk@bo7O1{%<(xcNH=a*f;8Z75nbelEd6y}p8gMytoQ^sIc$BxSL?h1r3rX_Fy9LjP96G>Xms*dRC+<soC9g{y~N-S215+(;(-
@2PcVI{+giDlXvSQC>R{App|n#KP^O@&uZ@dsA7^#Uns-Hr26aHAwlOm{o36<4VwO|aH!;axF>4%uVJriOrt5JdrAYl;Dp7VF8FiOVE6(}QSD@EcQ8)yQD
oUsiH^0+{%NDDlu&Nc&O)V_b4nNmh+`JZaW#vdQ_mi6~j<EizSb8a3;pqN|caJ@iW^YQD~3oMeW?N-
d<7Y?+)9gPWZctSHFHmmOxN!f>m>G>DyDM1FmzV?+cj%?{pkgb>Au2u`GJ5oJsUxW#=|qcB>kt#?ST^yb-MVU02z1CXLN5c%oi3EIPiYt5M&E{<kO;(u$q
y6DRyZ*=q$*~o?~yvyd~ghRI5uuRi0P1~BTpc|_E&8)B=-A<amfQJIA0bU`XN~1&9<SimflYkS{>uu2Nz(?xF;A(?{x-
w&wEnTep$`^y%ZThNFLt$QoKEXNNy19nOC<KP}ujnW=&0|G~6dPaw=k<*y0YWc=-
|z;CX9}ng4P6N|QxFPuo9H#gT><VeoL<wWV8+ct!)FLy84fhpI9+H<?mC+0lsLMRDW*-
RpeU$?kS$@K#ga)4=mlVmFc3_5P)i27ajadVwRl0d;4lj7BtUzHbfdX%iyFsDb<7PT%UX-
}(`d2$so{n%1rXzE?pk%fcvLMv@>Ky|6cdyRuY&ar=kCnHzBpP#OBPKFR`FUK#v<Sj6)n;U^G=zJoYIP*Eg%J2I#hPK%7PY%OwGW~m|X=a8%2;)pW(!Xn<
u9yLeV@~oLP&HPNxb+RV`T5#Wqk1ttr%}3B&YVw&5@_!L}pAI?$9!*;%+kPp~>fi@C6lJ-
!h7(b`1)deZ`kWu<j&M%G@45Tvu#xim=x!67R_f~ZFgQ!sm=_3=$x07s;@somBKK{%T1tI=8~y=xY_b_kJ9clGs~Bb2L<jyAOmVg^b{AV${OzSQmjZ%lgd
P}yOZ9eQ0a*JKnFmIW8BPY9yulWo!zw6b`Ng4$`)cl0K+Ql8WEI%m-&_$Ad=GtqP>#I&yo92UyXZQt=ZK7%>vMl;gH8%6)W`K;{%fkbN)eNA5pK6fb-
M=uHCB>a*9QT9nb@3*D;NX;n7%o?`|J~9ynW)c8O%bbMRY@MjYpT2_kGQA#gi;m+Fx9Eslbo_jh_p0>Bo|=|hCts)?hu1j-
c7^UF9jf~&(p_L$SM8<0#UUQ)baDgDhdCUo`y7YsS2;Hixe=jfQxF{mS;DN!W|Lw!!K751drjjYndA)_n_HUr+Cw}=--}k{8v-
be@uO1P7ThR@W1ieTM^y}`;Le)(H)50<Y$fS1BU2^C#^Ji*9&*W@`^bw-
H44iVn0&{xVBBEe(6`Wo`=hR<V_xeE|LCl~*Y0JJjY+O=P2P|%5Bl(WQoWug@3Gw+FNep^i-
yh7#&Rm%nzZ@s)Z%#c!@bM*28U5E_#6tmRAKif&_$oK$h}r)arxe%VH~};Lo3&R?nI0ieOkIYee&wRTe&Yt&rSdT_Dq4;DW<cM;8bU%m)v`H8K-
{UsoWRIeBx*1FFrqMwO(6mKfdG}fu2lnZA^Zub5bbhrI*}$X8M6U<oio-lU#n}^m!tE-kQHtxmQSfB7J}A8laBF*ZAY)q>GmvZj;Lu2YCuya`-
rszDXGuAA)dRU#3H+x7X<hlJq9IoJ>zv7)h?J;nG8NAo&G{8)kL!0oLYo(#H_;)p9;J0p|WX9jd!tb$2P%OYS|Do-
U#C5tHON9Eam@#3VU>KBxUVf8iAaMF7z}oT^+D0b=Cn4lBU}Ey>3|flZm5=4CD)3cl4nI|+N2<5(75f}Dt&^D<PN&9gkF6=*^H-
Et)xOO(^S=$auJFL^1>pB|@B?of<to!GWFIj-VV*4*b^j_PtqHi>JR-uQB!cMtz0nP3{I9%}&~Lfot{&3e!iIc&Eqm#Zqb=+&diW{Ae+_}bjFN^}fRN<@z
vphyD5b6A`j0+MgBK35Mpf!nP@5M+_3izLE*zJ(x{3zyxTn;7SJpq=IK!7tqR4$#l=_ySqMV0<%eEFP3Y?BQ8^N>qnxNe%Lw|5TL?;!u#^b9NRE5p3Y*x#
H(JBb>OCGISt&uo8Dfh6AEcrV2bg=>t?vb<KD~n|dT1O%zX0wR1Qy+__$DQ{h9@i1GBK9(a0+^Z-v!96iO-
0Mbcr+e1#>iiu*fcWDwoNCCIldO<Z(pF;RRqYzxGFPuC@OCe&2W*rr_hT-f0p~5aP{efl4goYt2XbHWYm_3qTuwm!O#}qJ}+9T5d^sw-EO*33U_Q(x5<cf
~IZZi~tJ^UzNR)>B;e4ls0DxQPHgR$os+>JS!_OMly83ZMYGeve%J1bw<5d~y}^`l4*%U;ZhB3UQykw%soj786_G;z)Hjxb|=D16Hn@GA`-
z(C%tJf4nEZvubDJ>8i^oN$4MZ5j6IMj1issWo=|9__y|#r7yNO_`0^gcXKF5sAsunJ<ttk)IkkqmtrO%gIyx3Bd_QX510II6{bmyDhvf-Gk1k#!W=|K@|
IkDyAy#WmbLb`CSA>!5wo&z|*3SHSiF5h!nZwi*g1Hik-$DEBr?rlpot<NP(<IG)^fvM@$Ga2nYR=a2Jf9P2T-
+XNM6jO&LD&(%Eq|pPo`s!))^_uF<tV6e|O=!u1}rh`i3-A-
t$`#m^9bn#WVglGG_IqH5q(QKb|wnLr<q7Ex~oA}L}Fk0ZhOGZglR08n{)R6`yUcPIS%8103u6n@$ArV#nPQ)<~}Bo4$W!TH@JDI!aB?f5wNj$~h`CDrwc
qXScgR3hbcQADMA5E0bo-<RQ+>qZ3&DbD2LS?i&&AEKwEaXh(1NTw&MpjL>C@We0TdBdaAqF2(Z>lM%2)WwiyTuZ3y@Z~&y-
f>{PJVaHc$H8wQuC%JI9VTN9|9Vs<MuVMLDr>BSdc*l?L|GFUS&GeDM64tJRH+_c=+R2U`Ue)O>dYjp;jG)#$zGC1(E>Nl<t)rptc4U8sECTLuplHhka%)
5VOAFC%&}sE<1Q%96!a*-uTtD`AR>bnt{NvXVmptBuBZw=q=-
d{C4CSw6CRUoI0v}m3MGZiscaKWX0BDQWw!RO;x0*Jr`lrO4pWfUV`8upQ;`;{$<<h$(@TyC(2yaJ0yb42vBcNqtfqYu-|0n@#a>Y~NsYbGe-
+imU)_pU<+*6pF3J*uZHY&4Cz^?M^Tl@Cp*t*ChT>Bt#nV)DD|?<I#>sQQCpclWg{lI3WwF@>7YEL>CRR5EI3wU;_h^f#&Do8HkF8q2>NS*6+Vs{k95Bi0
Sc>z4l_1irBC0eevuTsC1?HsY^@%$N%}T^4u%vb9?X6CN*V^_79i1n`D%u)GB~G`N|Dvf8!HozHwcgWujy8eliYKbKXcqQr2+qN)_iCH9dEw(VPj;y}UGL
;g#Bi_TD2r~k^6Ef6*Gu=RskoFBr7geanC}51o39K2?h^E^IAXg&j0hp4R*C-
ZsyI#E86NS3QD0WKbwd2PM9w>Zp9ue~!K4|lG3{2&;zWN{OXCUnYh&6;M1v&<mySz~2$WW_W$8VYx9+AmtE`vl4$U#sTEB_H#{*}vnyxUbZ5}#fQo==lJA
;po?k^c{71b(;w#cjC@zVS?T@jX?8M4ie(X~FvqMrmyB)rO|w~*K-
xgCLNwfC@ZD+D5+YV9t98b!#={)(S|vYAS6@o#d_Fm@bX>!A3pALnpr_c%Nr?tt@v9flWtR(B~q4zF_13jI#fp}L<UUB7aA^vQ|#s{JE}%<Zgn<!xuD(9c
SDBF4@0J2z41uhOBCZ__==@{)T`=J(WfcC>Ou@E6EvpZQ#Q+Ydhdy!5Vx-zb;!61Dm|efH|#fdtpzdn!FMIgh@{!gf|7X2Ln?CHJ10+{$&y;ZCJ`wVbaxg
wuyZb=RxzBM5oZtiGp+Co2XwtHiU?8p?%-+vIZ1!BGk4A3lzxZ&Svl2i$_bPKQo!uhWkt=`C_Om23_5>%aaVs9i`l
"""


def load(n):
    return json.loads(zlib.decompress(base64.b85decode("".join(DATA[n].split()))))


def report(c, T):
    n = c["n"]
    D = math.pi - T
    print(f"  n={n}, m={c['m']}: T = {math.degrees(T):.4f} deg, sqrt(n)*(pi-T) = {math.sqrt(n) * D:.4f}")


def candidate(path):
    with open(path) as fh:
        c = json.load(fh)
    try:
        T, _ = verify_protocol(c)
    except (Bad, KeyError, TypeError, ValueError, ZeroDivisionError) as e:
        print("REJECTED:", e if isinstance(e, Bad) else f"malformed file ({type(e).__name__}: {e})")
        return 1
    print("ACCEPTED: perfect identification of the faulty half (exact check)")
    report(c, T)
    n = c["n"]
    print(f"  best fixed probe: {180 * (1 - 1 / n):.4f} deg; proved lower bound: "
          f"{math.degrees(one_fault_time(n // 2 + 1)):.4f} deg")
    return 0


def rejected(c, why=None):
    try:
        verify_protocol(c)
    except Bad as e:
        return why is None or why in str(e)
    return False


def main():
    rng = random.Random(82)
    print("1. Best fixed probe: T_fixed(n) = pi(1 - 1/n)")
    for n in range(2, 13, 2):
        t_ok = F(math.tan(math.pi / (2 * n)) * 0.999).limit_denominator(10 ** 6)
        t_no = F(math.tan(math.pi / (2 * n)) * 1.001).limit_denominator(10 ** 6)
        o1, Q1 = fixed_probe(n, t_ok)
        o2, Q2 = fixed_probe(n, t_no)
        check(f"n={n:2d}: just above pi(1-1/n) all overlaps vanish and the weights are positive",
              o1[0] > 0 and not any(o1[1:]) and min(Q1) > 0)
        check(f"n={n:2d}: just below it the only solution has a negative weight",
              not any(o2[1:]) and min(Q2) < 0)
    for n in (2, 4, 6):
        e, mn = probe_state_gram(n, math.pi * (1 - 1 / n))
        check(f"n={n}: 2^n amplitudes give orthogonal outputs at pi(1-1/n) (error {e:.0e})",
              e < 1e-12 and mn > -1e-12, "FLOAT")

    print("\n2. Adaptive protocols (certified upper bounds on T)")
    res = {}
    for n in (4, 6, 8, 10):
        c = load(n)
        T, w = verify_protocol(c)
        res[n] = (c, T, w)
        check(f"n={n}: {c['m']}-step protocol identifies the faulty half perfectly", min(w) > 0)
        report(c, T)
        check(f"n={n}: faster than every fixed probe ({180 * (1 - 1 / n):.1f} deg)", T < math.pi * (1 - 1 / n) - 1e-6)
        check(f"n={n}: faster than finding ONE faulty spin among n ({math.degrees(one_fault_time(n)):.4f} deg)",
              T < one_fault_time(n) - 1e-6)
    e = explicit_gram_test(res[4][0], res[4][2])
    check(f"n=4: all Gram matrices agree when built entry by entry over 4! relabellings (error {e:.0e})", e < 1e-9, "FLOAT")

    print("\n3. Lower bound: T(n) >= time to find one faulty spin among n/2+1")
    for m in (2, 3, 4):
        r = rate_test(m, 300, rng)
        check(f"m={m}: rate inequality holds on 300 random families (largest ratio {r:.3f})", r <= 1 + 1e-9, "FLOAT")
    for m in (2, 3, 4, 5, 6):
        t = [tight_family(m, f) for f in (0.2, 0.7, 1.1)]
        check(f"m={m}: a symmetric family reaches the rate bound at three angles",
              all(abs(abs(r) - 1) < 1e-12 and e < 1e-12 for r, e in t), "FLOAT")
    for n in (2, 4, 6, 8, 10, 12):
        lb = one_fault_time(n // 2 + 1)
        up = res[n][1] if n in res else math.pi * (1 - 1 / n)
        check(f"n={n:2d}: {math.degrees(lb):8.4f} <= T(n) <= {math.degrees(up):8.4f} deg", lb <= up + 1e-12, "FLOAT")
    check("sqrt(n)*2*asin(1/sqrt(n/2+1)) < 2 sqrt 2 for even n <= 2000 and tends to it",
          all(math.sqrt(n) * 2 * math.asin((n / 2 + 1) ** -.5) < 2 * 2 ** .5 for n in range(4, 2001, 2))
          and abs(1e4 * 2 * math.asin((5e7 + 1) ** -.5) - 2 * 2 ** .5) < 1e-6, "FLOAT")

    print("\n4. Negative controls (each must be rejected)")
    good = res[4][0]

    def mutate(f):
        c = json.loads(json.dumps(good))
        f(c)
        return c
    wts = [str(z) for z in res[4][2]]

    def one_entry(c):
        c["weights"] = wts
        c["vectors"][-1]["re"][0] += 1
    check("one vector entry changed by 1, weights kept", rejected(mutate(one_entry), "do not match"))
    check("angle reduced below the proved lower bound", rejected(mutate(lambda c: c.__setitem__("tan_half", "1/4"))))
    check("correct vectors with explicit wrong weights",
          rejected(mutate(lambda c: c.__setitem__("weights", ["1"] * len(c["vectors"]))), "do not match"))
    wneg = list(wts)
    wneg[0] = "-1"
    check("a negative weight", rejected(mutate(lambda c: c.__setitem__("weights", wneg)), "negative"))
    check("last step deleted", rejected(mutate(lambda c: c.__setitem__("vectors", [v for v in c["vectors"] if v["step"] < c["m"] - 1]))))
    check("field switched off (h=0 everywhere)", rejected(mutate(lambda c: [v.__setitem__("h", 0) for v in c["vectors"]])))
    check("odd n", rejected(mutate(lambda c: c.__setitem__("n", 5)), "even"))
    check("true weights given explicitly are accepted",
          not rejected(mutate(lambda c: c.__setitem__("weights", wts))))
    check("claim 'fixed probes reach 130 deg at n=4' is false", 130 < 180 * (1 - 1 / 4))
    check("claim 'T(10) = 130 deg' is false (below the proved bound)", 130 < math.degrees(one_fault_time(6)), "FLOAT")

    print()
    if FAILED:
        print(f"{len(FAILED)} CHECK(S) FAILED")
        return 1
    print("ALL CHECKS PASSED. The limit of sqrt(n)*(pi - T(n)) is NOT decided by this program.")
    return 0


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--candidate":
        sys.exit(candidate(sys.argv[2]))
    if len(sys.argv) != 1:
        sys.exit("usage: verify_proposal.py [--candidate FILE.json]")
    sys.exit(main())

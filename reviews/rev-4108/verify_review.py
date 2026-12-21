#!/usr/bin/env python3
"""Independent audit of #4108. Standard library only, Python 3.10+.
No external input by default. --pinned-dir only reads JSON, never runs code.
The Decimal checks use guard digits, not machine-verified interval proofs.
Use --mutate NAME for an intentional nonzero exit on a faulty claim.
"""
import argparse
import json
import math
from decimal import Decimal as D, getcontext
from pathlib import Path

getcontext().prec = 72
args = argparse.ArgumentParser(description=__doc__)
args.add_argument("--pinned-dir", type=Path)
args.add_argument("--mutate", choices=["constant", "variance", "revival", "block", "ising", "gaussian"])
opt = args.parse_args()
pin = opt.pinned_dir
mut = opt.mutate
checked = set()
facts = {}


def require(condition, label):
    if not condition:
        raise SystemExit("FAIL " + label)


def read(name):
    p = pin / name
    require(p.is_file() and not p.is_symlink(), name)
    return json.loads(p.read_text(encoding="utf-8"))


cert = read("certificates.json") if pin else {}
candidate = read("candidate.json")["certified_bounds"] if pin else {}
prefixes = ["universal_constants"] + [
    "model1_noninteracting_qubits", "model2_noncommuting_4qubit_blocks",
    "model3_classical_1d_ising_boundary", "model4_canonical_bh_and_tfim",
    "model5_gaussian_and_subextensive"]


def compare(path, x, lo=None, hi=None):
    """Check supplied endpoints. When a pin is present check its rounding too."""
    x = D(x)
    if lo is not None:
        require(D(lo) <= x, f"{path} below {lo}, computed {x:.16g}")
    if hi is not None:
        require(x <= D(hi), f"{path} above {hi}, computed {x:.16g}")
    if pin:
        root, *keys = path.split(".")
        node = cert[prefixes[int(root)]]
        while len(keys)>1 and not (isinstance(node,dict) and ".".join(keys) in node):
            key = keys.pop(0)
            node = node[int(key)] if isinstance(node, list) else node[key]
        stem = ".".join(keys)
        found = False
        for key in [stem, stem+"_lower", stem+"_upper"]:
            if key not in node:
                continue
            found = True
            y = D(node[key])
            sign = 1 if "upper" in key else -1
            err = sign * (y-x)
            require(0 <= err < D(1).scaleb(y.as_tuple().exponent),
                    f"pin {path} {key}={y}, computed {x:.18g}")
            checked.add((path, key))
            facts[path,sign] = str(y)
        require(found, "missing pin field "+path)
    return x


def atan_inv(n):
    return sum(D(-1)**j / ((2*j+1) * D(n)**(2*j+1)) for j in range(65))


pi = 16*atan_inv(5)-4*atan_inv(239)
L = D(2).ln()
half = D("0.5")


def ch(t):
    t = D(t)
    return (t.exp()+(-t).exp())/2


def lc(t):
    return ch(t).ln()


def cos(t):
    t = t % (2*pi)
    if t > pi:
        t -= 2*pi
    term = s = D(1)
    for j in range(1, 52):
        term *= -t*t/(2*j*(2*j-1))
        s += term
    return s


def peak(a):
    # y=log(a+1/u^2) solves y=2-2a exp(-y), near 2.
    f = lambda y: y-2+2*a*(-y).exp()
    y = D(2)
    for _ in range(11):
        y -= f(y)/(1-2*a*(-y).exp())
    require(f(y-D("1e-55")) < 0 < f(y+D("1e-55")), "stationary bracket")
    u = 1/(y.exp()-a).sqrt()
    return u, u*y


ell = compare("0.l_star", D(3).sqrt()-1, ".732050807568", ".732050807569")
C = compare("0.C_star", 2*(pi*pi+8)*(1+2/ell)*ell.exp(), "277.3435738413",
            "277.3435738413" if mut=="constant" else "277.3435738414")
a = compare("0.a", 2*pi/C, ".022654879722", ".022654879723")
cut = compare("0.large_w_factor_pi_over_2Cm2pi", pi/(2*C-4*pi), ".005795005073", ".005795005074")
u, k = peak(a)
compare("0.u_star", u, ".369586618375", ".369586618376")
compare("0.kappa_a", k, ".736892901972", ".736892901973")
P = compare("0.prefactor_2kappa_over_sqrt_piC", 2*k/(pi*C).sqrt(), ".049928713838", ".049928713839")
print(f"constants C={C:.15f} a={a:.15f} cut={cut:.15f} u={u:.15f} k={k:.15f} P={P:.15f}")


def defect(F, x, y=0):
    return (F(x)+F(y))/2-F((D(x)+y)/2)


# Independent deterministic checks at interior points. These are not infima.
samples = 0
for left, right in [(-2, 0), (-2, 1), (-1, 1), (0, 3)]:
    for shift in [-7, 0, 3, 12]:
        def F(t):
            t = D(t)
            return shift*t + (((2*t).exp()+2+4*(-t).exp())/7).ln()
        M = max(F(left), F(right))
        b = M-F(D(left+right)/2)
        delta = defect(F, left, right)
        require(b >= M/2 and b >= delta-D("1e-65") and delta>0, "midpoint")
        for j in range(1, 64):
            z = D(j)/64
            G = (M-F(left+z*(right-left)))/cos(pi*(z-half))
            require(G >= 2*b/pi, "chord estimate")
            for S in [-1, 0, 15]:
                require((2*M+S)/(C*G) <= a+pi*max(S,0)/(2*C*delta), "split")
            samples += 1
print("pointwise chord and sign checks", samples)

# m=N/4096 active spins, N_S=N/4, f=1. Work per active spin.
sactive = 512*L
req = cut*sactive
lower = (sactive/(C*L)).ln()/pi
require(req>L and lower>0, "missing right cutoff")
print(f"variance counterexample: Delta/m <= {L:.9f} < required {req:.9f}, t24/W >= {lower:.12f}")
if mut=="variance":
    require(lower*100 <= P*sactive.sqrt(), "unconditional optimized ceiling using variance at zero")

# Two independent signs per block, coefficients 1 and sqrt(2).
# A near-revival with overlap bounded away from 1 per block.
t0sq = D(18)/44
tc = (D(".2")/3).sqrt()
require(tc**2<t0sq, "fourth moment window")
def logK(t):
    return 2*abs(cos(t)*cos(t*D(2).sqrt())).ln()
require(logK(tc)<D("-.1"), "initial crossing")
late = logK(5*pi)
print(f"revival per block: log K({tc:.10f})={logK(tc):.10f} < -0.1 < log K(5pi)={late:.10f}")
require(late < D("-.1") if mut=="revival" else D("-.1")<late<0,
        "first crossing does not imply sustained suppression")

# Model 1
def gamma(t):
    return lc(t)-2*lc(t/2)


for n, div, low in [(4, 6, ".730763930814"),(2, 2, "1.528570919480")]:
    # gamma(x)=log(1+tanh^2(x/2))
    t = ((L/div).exp()-1).sqrt()
    compare(f"1.x_triv_alpha_1_{n}", ((1+t)/(1-t)).ln(), low, D(low)+D("1e-12"))
d = compare("1.uniform_dm_s_lower", defect(lc, 2), ".228720543195")
thr = compare("1.uniform_thresh_s_upper", cut*L/2, hi=".002008395715")
uni = compare("1.uniform_h_ts_upper", P*ch(2)*(L/2).sqrt(), hi=".110583286572")
q = "1.case_alpha_1_4_bh_0_5."
g = compare(q+"gamma", gamma(half), ".058254899717", ".058254899718")
s = compare(q+"s_plus_per_site", L/8-3*g/4, ".042952222781", ".042952222782")
v = compare(q+"v0_per_site_lower", 1/(4*ch(half)**2)+3/(4*ch(D(".75"))**2), ".644051289452")
def spin(t, h=D(1)):
    return (lc(h*t)+3*(lc(h*(t+D(".25")))-lc(h/4)))/4
for side, y in [("left",-half),("right",half)]:
    compare(q+"dm_"+side+"_per_site_lower", defect(spin, y), cut*s)
compare(q+"large_w_thresh_per_site_upper", cut*s, hi=".000248908349")
bound = compare(q+"h_ts_cor1_upper_all_N", P*(s/v).sqrt(), hi=".012893860688")


def drop(fun, lo, hi):
    l, r = D(lo), D(hi)
    require(fun(l)>0>fun(r), "crossing "+lo+" to "+hi)
    for _ in range(80):
        m = (l+r)/2
        if fun(m)>0:
            l = m
        else:
            r = m
    return (l+r)/2


t1 = drop(lambda t: cos(t)**2*((ch(half)+cos(2*t))/(2*ch(half)))**3-half.sqrt(),
          ".211386611951", ".211386611952")
compare(q+"direct_eq13_h_tK", t1)
def trial(w):
    M = defect(spin, -w/2, w/2)
    return w/pi*((2+s/M)/C).ln()
sym = max(trial(D(i)/50) for i in range(1,50))
require(sym<=bound and sym >= D(".00750467"), "symmetric trial")
for j in range(4):
    stem = q+f"sym_strip_vs_ceiling.{j}."
    compare(stem+"h_ts_sym_lower_bound", sym)
    compare(stem+"h_ts_cor1_upper", bound)
    ns = D(10)**(j+1)
    compare(f"1.subextensive_kappa_half_bh_0_5_triviality.{j}.S_bh0.5_upper",
            ns*L/2-(ns**2-ns)*g, hi="-1.77720507")
print(f"M1 uniform={uni:.14f} test={bound:.14f} symmetric={sym:.12f} crossing={t1:.14f}")

# Model 2. Compute integer powers of -H by walks on a bit cube.
# Use scalar Taylor series of the trace. No eigenvectors or matrix exponential.
def powers(n, stop):
    states = range(2**n)
    rows = [[int(i==j) for j in states] for i in states]
    neighbors = [[i^(1<<b) for b in range(n)] for i in states]
    diag = [n-1-2*(((i^(i>>1))&((1<<(n-1))-1)).bit_count()) for i in states]
    for _ in range(stop+1):
        yield rows
        rows = [[diag[i]*r[j]+sum(rows[k][j] for k in neighbors[i]) for j in states]
                for i,r in enumerate(rows)]


def series(coeff, x):
    val = D(0)
    for j in range(len(coeff)-1, 0, -1):
        val = (val+coeff[j])*x/j
    return val+coeff[0]


bath = list(powers(3, 100))
def bath_entry(i, j, b):
    return series([r[i][j] for r in bath],b)
def z(b):
    return sum(bath_entry(i,i,b) for i in range(8))
def fidelity(b):
    return z(b/2)**2/(8*z(b))
f1 = compare("2.beta_1_0_f_beta1_sq_upper", fidelity(D(1)), hi=".4825360741")
compare("2.beta_1_0_s_plus_1_upper", f1.ln()+L/2, hi="-.3821260059")  # raw S
q = "2.beta_0_5."
f = compare(q+"f_beta1_sq", fidelity(half), ".7682809646", ".7682809647")
sb = compare(q+"s_plus_1", f.ln()+L/2, ".0829738169", ".0829738170")
B = [[bath_entry(i,j,D(".25")) for j in range(8)] for i in range(8)]
den = 2*z(D(".25"))
mom = [sum(B[i][j]*(r[i][j]+r[i+8][j+8]) for i in range(8) for j in range(8))/den
       for r in powers(4, 85)]
var = compare(q+"sigma1_sq_lower", mom[2]-mom[1]**2, "6.2766780020")
four = compare(q+"m4_1_upper", mom[4]-4*mom[1]*mom[3]+6*mom[1]**2*mom[2]-3*mom[1]**4,
               hi="95.7723667616")
t0 = compare(q+"cor3_t0_lower", (6*var/(four+3*var**2)).sqrt(), ".4195384721")
tb = compare(q+"cor3_tK_upper_all_m", (2*sb/var).sqrt(), hi=".1626000248")
require(tb<t0 and D("0.12")*14 < pi, "block time windows")
def Z(x, j=0):
    return series(mom[j:], x)
def block_log(t):
    return Z(t).ln()
fac = D(".035").exp()
def cell(i):
    b = D(i)/100
    m = b+D(".005")
    return (Z(m)*Z(m,2)/fac**2-max(Z(t,1)**2 for t in (b,b+D(".01"))))/(fac*Z(m))**2
vb = compare(q+"V_min_1_lower", min(map(cell,range(-30,30))), "2.7987716627")
db = compare(q+"large_w_thresh_1_upper", sb*cut, hi=".0004808337")
for side, y, lo in [("left","-.3",".0759474046"),("right",".3",".0588669637")]:
    compare(q+"dm_"+side+"_1_lower", defect(block_log,D(y)), max(120*db,D(lo)))
pb = compare(q+"ts_cor1_upper_all_m", P*(sb/vb).sqrt(), hi=".0085968071")
real = [x*(-1)**(i//2) if i%2==0 else D(0) for i,x in enumerate(mom)]
imag = [x*(-1)**(i//2) if i%2 else D(0) for i,x in enumerate(mom)]
def residual(t):
    weight = D(1) if mut=="block" else f
    return weight*(series(real,t)**2+series(imag,t)**2)-half.sqrt()
t2 = drop(residual, ".1147500407", ".1147500408")
compare(q+"direct_eq13_tK", t2)
print(f"M2 f^2={f:.13f} variance={var:.12f} m4={four:.12f} Vbound={vb:.12f}")
print(f"M2 t0={t0:.13f} window drop={tb:.13f} first={t2:.13f} ceiling={pb:.13f}")

# Model 3. The two allowed even subgraphs of a ring are empty and full.
# Check their sum against a spin enumeration including the bath weight.
def sh(x):
    return (x.exp()-(-x).exp())/2
for ns, ne, b, t in [(2,2,0,4),(2,2,5,4),(3,3,7,-2),(2,4,10,-3),(3,5,4,6)]:
    t, y = D(t)/10, D(b)/20
    weights = []
    for state in range(1<<(ns+ne)):
        spins = [1-2*((state>>i)&1) for i in range(ns+ne)]
        bonds = [a*b for a,b in zip(spins,spins[1:]+spins[:1])]
        weights.append((y*sum(bonds[ns:-1]), t*sum(bonds)))
    brute = sum((x+v).exp() for x,v in weights)/sum(x.exp() for x,v in weights)
    product = sum(fun(t)**(ns+1)*fun(t+y)**(ne-1) for fun in (ch,sh))/ch(y)**(ne-1)
    require(abs(brute-product)<D("1e-63"), "spin enumeration")
q = "3.uniform_all_beta_NS_ge_58."
r = 1/ch(2)**2
v58 = compare(q+"coeff_58_lower",57*r-4,".0270970166")
compare(q+"dm_large_58_lower",57*d-lc(2),"11.7120682148")
compare(q+"thresh_58_upper",58*thr,hi=".1164869515")
require(d>thr and 56*r<4, "size cutoff")
U = compare(q+"J_ts_cor1_upper_NS58",P*(29*L/v58).sqrt(),hi="1.3598824510")
q = "3.alpha_1_4_bh_0_5_N_ge_232."
U232 = compare(q+"J_ts_cor1_upper_N232",P*((232*s+g)/v58).sqrt(),hi=".9602674341")
Uinf = compare(q+"J_ts_cor1_asymp_limit_upper",P*(4*s/r).sqrt(),hi=".0778600321")
ct = cos(D(".25"))
R = (ch(half)+cos(half))/(2*ch(half))
require(0<R<1 and 0<ct<1,"finite-size direction")
e = (29*L+114*ct.ln()+173*R.ln())/232
if mut=="ising":
    e -= g*173/232
for N in [232,512]:
    # The omitted loop relative to the empty graph has modulus <= tan(.25)^(ns+1).
    err = ((1/ct**2-1).sqrt())**(N//4+1)
    base = L/8+(2*ct.ln()*(N//4+1)+R.ln()*(3*N//4-1))/N
    lo, hi = [base+2*(1+sgn*err).ln()/N for sgn in (-1,1)]
    require(hi < e, f"ring direct exponent at N={N}: {hi:.12f} exceeds {e:.12f}")
    if N==232:
        compare(q+"exact_log_K_over_Pscr_per_N_at_0_25_N232",base,"-.0170480758","-.0170480757")
        require(D("-.0170480758")<lo<hi<D("-.0170480757"), "loop error")
    print(f"M3 N={N} per-site log ratio={base:.14f} error < {hi-lo+D('1e-60'):.2E}")
compare(q+"log_K_over_Pscr_per_N_at_0_25_upper", e, hi="-.0165035748")
compare(q+"direct_eq13_J_tK_upper_all_N_ge_232", D(".25"))
print(f"M3 uniform={U:.13f} N232={U232:.13f} limit={Uinf:.13f} exponent={e:.13f}")

# Model 4. Integrated positive series for 2u sinh(bu) exp(-u^2).
b = 2*pi*D(2).sqrt()
term = b*pi.sqrt()/2
tot = term
for j in range(1, 170):
    term *= b*b*(j+half)/((2*j+1)*2*j)
    tot += term
exact = pi*(2*pi).sqrt()*(2*pi*pi).exp()
tail = (D(-625)+25*b).exp()/(1-b/50)
require(abs(tot/exact-1)+2*term/exact+tail/exact<D("1e-50"),"JT integral")
q = "4.jt_schwarzian_ads2."
compare(q+"lwf_thresh_unit_upper", cut)
compare(q+"S0_over_Sth_max_condition_lower",1/cut-1,"171.5624028464")
jt = compare(q+"ts_over_beta_upper_S0_zero", P*(D(27)/128).sqrt(),hi=".022931226079")
for p in range(1,5):
    F = lambda t: (half+t)**(-p)
    left,right = defect(F,-half/2),defect(F,half/2)
    target = cut*(p+1)/2
    require(left>right>target, "AdS cutoff")
    if p==1:
        compare(q+"dm_left_unit_lower",left)
        compare(q+"dm_right_unit_lower",right)
    q4 = f"4.ads_d_plus_1.{p-1}."
    compare(q4+"dm_right_over_thresh_lower", right/target)
    upper = compare(q4+"ts_over_beta_upper", P*(D(".75")**(p+2)/(2*p)).sqrt(),
                    hi=[".022931226079",".014042450768",".009929512162",".007447134122"][p-1])
    print(f"M4 p={p} right/threshold={right/target:.9f} ceiling={upper:.14f}")
require((half-D(".8")**4)*16/5>cut/2, "AdS induction")
# Test extension of the same number to S0/Sth=100 in the formal model.
Fjt = lambda t: D("1.5")*(half/(half+t)).ln()+2*pi*pi*(1/(half+t)-2)
dj = defect(Fjt, D(".25"))
trial_jt = (101*2*pi*pi/(C*dj)).ln()/(4*pi)
require(trial_jt>jt and dj<cut*101*2*pi*pi, "JT nonzero entropy caveat")
print(f"M4 JT S0=0 bound={jt:.14f}, S0/Sth=100 trial lower={trial_jt:.10f}")

# Thermodynamic pressure via periodic trapezoid. At |Im k|<=1,
# |Im(2x sin(k/2))|<0.94, and the logarithm has a single branch.
def pressure(x):
    return L+sum(lc(2*x*cos(pi*(D(j)/128-half))) for j in range(128))/128
q = "4.tfim_1d_critical_g1_J1_beta1."
for side, z, lb in [("left","-.4",".030860173244"),("right",".4",".013333569529")]:
    gap = defect(lambda t: pressure(t+half), D(z))
    compare(q+"dm_"+side+"_per_site_lower",gap,lb)
vt = compare(q+"v_min_per_site_lower",2/ch(D("1.8"))**2,".207116748076")
compare(q+"large_w_thresh_alpha1_upper",thr)
require(vt*D(".4")**2/8>thr,"TFIM cutoff without quadrature")
tf = compare(q+"J_ts_cor1_upper_alpha_1",P*(L/(2*vt)).sqrt(),hi=".064586314371")
compare(q+"J_ts_cor1_upper_alpha_1_4",tf/2,hi=".032293157186")

# Finite chains: exact integer trace moments of -2H. Combine orbits under
# rotation and global spin flip. No diagonalization or BLAS required.
def periodic_trace(n, g2):
    mask = (1<<n)-1
    def rotate(a):
        return (a>>1)|((a&1)<<(n-1))
    orbits = {}
    for a in range(mask+1):
        orbit = []
        for _ in range(n):
            orbit.extend([a,a^mask])
            a = rotate(a)
        key = min(orbit)
        orbits[key] = orbits.get(key,0)+1
    neighbors = [[i^(1<<j) for j in range(n)] for i in range(mask+1)]
    diag = [2*n-4*(i^rotate(i)).bit_count() for i in range(mask+1)]
    m = [0]*136
    for key, size in orbits.items():
        v = [0]*(mask+1)
        v[key] = 1
        for j in range(len(m)):
            m[j] += size*v[key]
            v = [a*b + g2*sum(v[k] for k in indices)
                 for a,b,indices in zip(diag,v,neighbors)]
    return series(m,D(".35"))


def jw(n,g2):
    g = D(g2)/2
    ans = 0
    for parity in (0,1):
        modes = []
        for i in range(n):
            c = cos(pi*(2*i+parity)/n)
            val = g-1 if i==parity==0 else (1+g*g-2*g*c).sqrt()
            modes.append(D(".7")*val)
        ans += math.prod(2*ch(t) for t in modes)+(2*parity-1)*math.prod(2*sh(t) for t in modes)
    return ans/2
jwerr = max(abs(periodic_trace(n,w)/jw(n,w)-1) for n in [4,6,8] for w in [1,2,3])
require(jwerr<D("1e-45"),"periodic spin trace")
print(f"M4 TFIM bound={tf:.14f}, 9 integer trace/JW comparisons max rel diff {jwerr:.3E}")

# Model 5
ug,kg = peak(2/C)
gauss = compare("5.gaussian_coeff_sym", (8/C).sqrt()*kg/pi,".039795486135",".039795486136")
compare("5.gaussian_coeff_thm1_upper", P)
compare("5.ratio_thm1_over_gauss_sym", P/gauss,"1.25463258","1.25463259")
factor = D("1.001") if mut=="gaussian" else D(1)
for j in range(1,501):
    t = D(j)/1000
    require(1-4*t*t+D("1e-65")>=factor*cos(pi*t), "Gaussian shape")
print(f"M5 Gaussian={gauss:.15f} ratio={P/gauss:.12f}")
# Check the scan geometry independently. M is the gap evaluated at tau=0.
def scan(slope_factor):
    best = 0.0
    for tilt in [0, .001, .01, .05, .1, .3, 1, 3, 10]:
        gap = lambda x: (4*x+2*tilt)*(1-x)
        grid = (1e-5+.99998*j/1999 for j in range(2000))
        G = min(gap(x)/math.sin(math.pi*x) for x in grid)
        # For fixed width and tilt the objective is increasing in M.
        M = max(1-4*(j/40)**2+tilt*(1+slope_factor*j/40) for j in range(21))
        if slope_factor == 2:
            require(abs(M-max(gap(.5-j/40) for j in range(21)))<1e-13, "shift geometry")
        for j in range(2500):
            width = .005+2.495*j/2499
            best = max(best, width/math.pi*math.log((2*M+8/width**2)/(float(C)*G)))
    return best
for factor in (4,2):
    value = scan(factor)
    require(round(value,10)==.0397949155, "Gaussian grid maximum")
    print(f"Gaussian scan M slope multiplier {factor}: {value:.12f}")
table = [
    ("-.199493",".025788")]*4 + [
    (".033206",".104950"),(".220202",".333478"),(".403804","1.050734"),(".587075","3.317252"),
    (".220202",".333478"),(".587075","3.317252"),(".953546","33.147494"),("1.320014","331.449174")]
for j,(low,high) in enumerate(table):
    n = 100**(j%4+1)
    gamma_index = j//4
    h = 1/D(n).sqrt().sqrt()**gamma_index
    sg = L/8-3*gamma(h/2)/4
    def F(t):
        return spin(t,h)
    require(min(defect(F,x/h) for x in (-half,half))>cut*sg, "scaled cutoff")
    curvature = h*h*(1/ch(half)**2+3/ch(half+h/4)**2)/4
    q = f"5.subextensive_benchmark.{j}."
    lb = compare(q+"fixed_strip_W_beta_4_ts_over_beta_lower",
                 (sg/(C*defect(F,D("-.125")))).ln()/(4*pi),low)
    ub = compare(q+"cor1_opt_strip_ts_over_beta_upper",2*P*(sg/curvature).sqrt(),hi=high)
    slope = D(gamma_index)/(8*pi)
    require(abs(slope-D(["0",".039789",".079577"][gamma_index]))<=D(".0000005"), "slope")
    if pin:
        row = cert[prefixes[5]]["subextensive_benchmark"][j]
        require(row["N"]==n and D(row["gamma"])==D(gamma_index)/4 and
                abs(slope-D(str(row["fixed_strip_slope_logN"])))<=D(".0000005"), "pin row metadata")
    print(f"M5 gamma={gamma_index/4} N={n} fixed trial={lb:.10f} optimized ceiling={ub:.10f}")
if pin:
    def endpoint_count(v):
        if isinstance(v, list):
            return sum(map(endpoint_count,v))
        if isinstance(v, dict):
            return sum(("lower" in name or "upper" in name)+endpoint_count(x)
                       for name,x in v.items())
        return 0
    require(len(checked)==endpoint_count(cert), "unaccounted directed fields")
    links = {
        "C_star_upper":"0.C_star", "prefactor_2kappa_over_sqrt_piC_upper":"0.prefactor_2kappa_over_sqrt_piC",
        "model1_uniform_h_ts_upper":"1.uniform_h_ts_upper", "model1_x_triv_alpha_1_4_lower":"1.x_triv_alpha_1_4",
        "model2_beta_0_5_ts_cor1_upper_all_m":"2.beta_0_5.ts_cor1_upper_all_m",
        "model2_beta_0_5_direct_tK_upper":"2.beta_0_5.direct_eq13_tK",
        "model3_NS_ge_58_J_ts_upper":"3.uniform_all_beta_NS_ge_58.J_ts_cor1_upper_NS58",
        "model3_alpha_1_4_bh_0_5_asymp_upper":"3.alpha_1_4_bh_0_5_N_ge_232.J_ts_cor1_asymp_limit_upper",
        "model4_jt_S0_zero_ts_over_beta_upper":"4.jt_schwarzian_ads2.ts_over_beta_upper_S0_zero",
        "model4_ads5_ts_over_beta_upper":"4.ads_d_plus_1.2.ts_over_beta_upper",
        "model4_tfim_crit_alpha_1_upper":"4.tfim_1d_critical_g1_J1_beta1.J_ts_cor1_upper_alpha_1",
        "model5_gauss_sym_lower":"5.gaussian_coeff_sym", "model5_gauss_sym_upper":"5.gaussian_coeff_sym",
        "model5_gauss_thm1_upper":"5.gaussian_coeff_thm1_upper"}
    for name, path in links.items():
        require(candidate[name] == facts[path, -1 if name.endswith("lower") else 1],name)
    print("pin comparisons:",len(checked),"directed endpoints and",len(links),"candidate fields")
print("PASS independent quantitative checks and counterexample tests")

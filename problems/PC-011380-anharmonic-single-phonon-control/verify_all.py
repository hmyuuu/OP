#!/usr/bin/env python3
"""PC-11380. Exact certificate, Python 3.9+ with no extra files or packages."""
import sys
from fractions import Fraction as F
from math import comb, isqrt

if not __debug__:
    raise SystemExit("Run without -O")

def require(ok, message):
    if not ok:
        raise ValueError(message)

# Exact pulse data. In each list, split after 93 entries into (u, v)
# control points. Units are 10^-7. Pad both ends of each block with
# three zeros. The physical linear drive is defined in force() below.
PULSE_48 = [
    -7608102, 13397769, 3587704, -9465792, -9493147, 11725961,
    -9022744, -3245816, 15788531, -6988692, -9480342, 6636716,
    5543589, -9423601, 1595139, 10530615, -9342179, -8214781,
    7071478, -5723596, 656093, 9133525, -9348832, 2673671,
    9368799, -4669609, 3600389, 3521930, -9369800, -3579347,
    6471395, -4727186, -498592, 9914008, -9370645, -1635272,
    8187868, -3611699, -1528174, 6950647, -6186055, -5119291,
    4190265, -1976760, -146592, 5320451, -6896189, 1402099,
    8570216, -4273034, -684944, 7092658, -7234525, -8079241,
    -2893348, -142500, 14212619, -3469532, -6948651, 14518894,
    2196230, 1279980, 7782878, -9486140, -2635629, 5515879,
    1982310, 4552483, -4977419, 2760429, 7853750, 2845954,
    11799199, -5712644, -7807984, 12215133, 2893667, -4863377,
    -2683113, 775897, -1102450, 5982657, -2920458, -1701231,
    13430187, -9497705, -9509765, 11195403, 4070248, -9509086,
    -9510041, 1868738, -5195470, 236275, 1405974, 1206345,
    -38141, -56999, -1201832, -3710961, 510141, 4037438,
    -3946805, -5715781, 897178, 2500176, 1074558, 103496,
    -3732618, -7073241, -4562355, -650239, 165895, 1503876,
    -844641, -4436154, -6610701, -2907211, -11277, 412213,
    -1086753, -2702674, -2779346, -1432959, -313253, -368202,
    -5423524, -7290225, -7212970, -785795, 1321634, -1176696,
    -3534886, -5619679, -4804568, -6773715, -3087087, 1466140,
    -283533, -4042884, -3894238, -1673902, -1882681, -2122729,
    -2522644, -3425255, -4325634, -4325494, -3568384, -6267103,
    -7378196, -7183981, -4713395, -2607684, -4550062, -6258574,
    -6876852, -6286814, -4591698, -2812408, -4868476, -7119742,
    -7444408, -7382975, -4355931, -3955990, -3434549, -972542,
    711770, -2176679, -7365177, -7214919, -7211279, 2521145,
    6816723, 2929933, -566391, -3476208, -7028679, -5474097,
    5088713, 5312513, -5938491, -7502661, -2550163, 6050311,
]
PULSE_42 = [
    -10008035, 9232709, 23431215, -10002483, -10004128, 1420109,
    5222234, -2121201, 8878000, 6746242, -10005306, -846253,
    23927997, -7998779, -6244831, 24003130, -10002840, -10015319,
    -10011053, 11141779, -3698803, -10002686, 6268714, 10223296,
    -3758977, -378203, 6346518, 6060908, -10001056, 86302,
    6366988, -9982471, -10001534, 4831094, 5029286, -10005673,
    -6697735, 24001795, -9067055, -10004137, -6312382, 11805517,
    -4877889, -3235720, 20248174, -9118581, -9969418, 14942068,
    2573723, 4570813, -3087020, -10002611, -5509529, 15758274,
    588726, -6527526, 13738677, 5422466, -8290517, 1986286,
    2987631, 3243422, -2363413, -607324, -4117180, 4531290,
    9003252, -3270694, 2635713, 16973303, -10002731, -10004424,
    4537311, 6677242, -6778164, -1783313, 5817136, -3014607,
    -5101717, 2500689, 9655943, -9181115, 2984541, 12197604,
    -10008793, -10013633, -3045751, 24004407, -10017750, -10042727,
    -10031582, 5476782, -6363426, -269153, 2387655, 4252424,
    3255560, 1427930, -1501312, -4429518, 756654, 7480049,
    7499347, 6530738, 4459882, 4940786, 4297121, 3420127,
    296254, -5956636, -6458935, 3246774, 7500606, 7503962,
    7494993, 320423, -7499305, -7501620, -7472605, 7497985,
    7500504, 7467544, 6682853, 257235, -5305249, -5220894,
    -788006, 2917521, 2099361, 2836929, 1643328, -7432753,
    -7500157, -7496136, -3719910, -895261, -642687, -3597626,
    -7501051, -7493257, -7495572, -7500024, -7500084, -7501688,
    -7501457, -5039140, 7470072, 7502713, 7497967, -4754603,
    -7502531, -7502608, -7493698, 1271010, 7243328, 7463297,
    4326685, -376764, -2259123, -1655860, -2207762, -867940,
    -1099485, -2538855, -1051972, 3564071, 5614354, -615837,
    -6195252, -7230826, -7077483, -7476976, -3022122, 4371055,
    4667110, 3008946, -2602271, -7320828, -7479276, 2990926,
    7219618, -6633727, -7504984, -7503648, 6519452, 7502193,
]

N, S, P = 64, 24, 22
Q = 10**23  # wavefunction lattice and matrix lattice
K = 96
AMP = 10**7
Z = [0] * (N + 6)

def up(x):
    return -(-x.numerator // x.denominator)

def root_up(x):
    return isqrt(x) + 1

def upper(x, digits=9):
    m = 10**digits
    a, b = divmod(up(x*m), m)
    return str(a) + "." + str(b).zfill(digits)

def lower(x, digits=9):
    m = 10**digits
    a, b = divmod(int(x*m), m)
    return str(a) + "." + str(b).zfill(digits)

def spline(block, l):
    # Coefficients on one small step, in powers of z in [0,1].
    a, b, c, d = block
    basis = [a+4*b+c, 3*(c-a), 3*(a-2*b+c), -a+3*b-3*c+d]
    return [sum(F(basis[j]*comb(j,i)*l**(j-i),6*AMP*S**j)
                for j in range(i,4)) for i in range(4)]

def polybound(coef):
    return max(abs(coef[0]), abs(sum(coef))) + sum(abs(x) for x in coef[2:])

def force(u, v, h):
    q = [a*F(25,6) for a in u]
    f = [0]*7
    for j in range(4):
        f[j] += v[j]-q[j]
        if j >= 2:
            f[j-2] -= j*(j-1)*q[j]/(h*h)
        for k in range(4):
            f[j+k] -= F(3,25)*q[j]*q[k]
    return polybound(q), polybound(f), polybound([i*f[i]/h for i in range(1,7)])

# Rounded upward/downward decisions use integers only. The entries
# below are floors of Q times the respective positive ladder factors.
X1 = [isqrt(Q*Q*(i+1)//2) for i in range(N+3)]
X2 = [isqrt(Q*Q*(i+1)*(i+2)//4) for i in range(N+3)]
X3 = [isqrt(Q*Q*(i+1)*(i+2)*(i+3)//8) for i in range(N+3)]

def scale(a,b):
    return a*b.numerator//b.denominator

def bands(u,v,h):
    # Diagonal then upper diagonals. Pad on the right for negative indices.
    require(all(abs(x)<=4 for x in u+v) and h<=F(1,40), "coefficient bound")
    out = []
    for l in range(4):
        d = h*(int(l==0)+u[l]/2)/2
        e = h*v[l]
        a = h*u[l]/2
        b = h*F(3,50) if l==0 else F(0)
        d0 = [scale(Q*(2*i+1),d) for i in range(N+3)]
        d1 = [scale(X1[i],e) + scale(X1[i]*(i+1),b) for i in range(N+3)]
        d2 = [scale(x,a) for x in X2]
        d3 = [scale(x,h/25) for x in X3] if l==0 else []
        out.append((d0,d1+[0],d2+[0,0],d3+[0,0,0]))
    return out

def apply(band, x, degree, count):
    a,b,c,d = band
    if degree == 0:
        return [a[i]*x[i]+b[i]*x[i+1]+b[i-1]*x[i-1]
                +c[i]*x[i+2]+c[i-2]*x[i-2]+d[i]*x[i+3]+d[i-3]*x[i-3]
                for i in range(count)]
    return [a[i]*x[i]+b[i]*x[i+1]+b[i-1]*x[i-1]
            +c[i]*x[i+2]+c[i-2]*x[i-2] for i in range(count)]

def h_times(b, c, j):
    w = [0]*(N+3)
    for l in range(max(0,j-P),min(j,3)+1):
        if l==0:
            w = apply(b[l],c[j],0,N+3)
        else:
            a = apply(b[l],c[j-l],l,N+3)
            w = [s+t for s,t in zip(w,a)]
    return w

def sumsq(v):
    return sum(t*t for t in v)

def advance(initial, b, damping):
    # All polynomial coefficients have denominator Q.
    # Keep the full defect at denominator Q**2, including three guard rows.
    re, im = [initial[0]], [initial[1]]
    defect = 0
    low = []
    size = []
    for j in range(P+4):
        x = h_times(b,im,j)
        y = [-a for a in h_times(b,re,j)]
        if j<=P:
            size.append(root_up(sumsq(re[j])+sumsq(im[j])))
        if j<P:
            den = (j+1)*Q
            dx = [(x[i]-damping[i]*re[j][i])//den for i in range(N)]
            dy = [(y[i]-damping[i]*im[j][i])//den for i in range(N)]
            re.append(dx+[0]*6)
            im.append(dy+[0]*6)
            for i in range(N):
                x[i] -= den*dx[i]
                y[i] -= den*dy[i]
        if j<=6:
            low.append(x+y)
        else:
            defect += root_up(sumsq(x)+sumsq(y))//(j+1)+1
    # L2 bound for terms through degree 6, exact Gram matrix.
    gram = sum((1 if i==j else 2)*(360360//(i+j+1))*
               sum(a*b for a,b in zip(low[i],low[j]))
               for i in range(7) for j in range(i+1))
    defect += root_up(gram//360360)
    # Per coefficient matrix entry error <= 4/Q, at most 7 entries
    # per row and column, four coefficients. Triangle bound in z.
    defect += 112*sum(size)
    require(sum(size)<=2*Q, "path norm bound")
    end = ([sum(v) for v in zip(*re)], [sum(v) for v in zip(*im)])
    return end, re, im, size, defect

def action(x,a):
    # One application of Q*(rounded position - a). a has denominator Q.
    return [X1[i]*x[i+1]+(X1[i-1]*x[i-1] if i else 0)-a*x[i]
            for i in range(min(len(x)-1,N+3))]

def point(c,l):
    # Floor at the end using denominator 4**P.
    return [sum(y*w for y,w in zip(col,WEIGHTS[l]))//(4**P)
            for col in zip(*c)]

WEIGHTS = [[l**j*4**(P-j) for j in range(P+1)] for l in range(5)]

def moments(initial, end, re, im, size):
    # Center the noise separately on each step. Exact Boole integration
    # through degree 5, higher terms charged using coefficient norms.
    mid = point(re,2),point(im,2)
    a = sum(sum(x*y for x,y in zip(v,action(v,0))) for v in mid)//(Q*Q)
    require(abs(a)<=2*Q, "noise centering bound")
    quad2 = quad4 = 0
    for l,w in enumerate((7,32,12,32,7)):
        pair = initial if l==0 else end if l==4 else mid if l==2 else (point(re,l),point(im,l))
        for x in pair:
            y = action(x,a)
            quad2 += w*sumsq(y)
            quad4 += w*sumsq(action(y,a))
    # Uniform bounds 14 and 14**2 on centered ladder actions up to N+1.
    high = sum(size[i]*sum(size[max(0,6-i):]) for i in range(P+1))
    # Squared norms in units 1/Q**2. The linear-in-Q margins cover all
    # rounding at the evaluation nodes and on the position matrix.
    m2 = quad2//(90*Q**2)+14**2*high+10**6*Q
    m4 = quad4//(90*Q**4)+14**4*high+10**8*Q
    return m2, root_up(m4),abs(a)

def run(pulse,T):
    require(len(pulse)==2*(K-3),"bad pulse length")
    a = [0]*3+pulse[:K-3]+[0]*3
    b = [0]*3+pulse[K-3:]+[0]*3
    h = F(T,K*S)
    damp = [int(Q*h*14*max(F(0),F(50*n-17*N,33*N))**3) for n in range(N)]
    vec = ([Q]+Z[1:],Z[:])
    resid = V = B = ac = 0
    mx = [F(0)]*3
    for k in range(K):
        for l in range(S):
            u,v = spline(a[k:k+4],l),spline(b[k:k+4],l)
            mx = list(map(max,mx,force(u,v,h)))
            end,re,im,size,r = advance(vec,bands(u,v,h),damp)
            m2,m4,cen = moments(vec,end,re,im,size)
            resid += r
            V += m2
            B += m4
            ac = max(ac,cen)
            vec = end
    endpoint = F(root_up(sum(sumsq(x)-x[1]**2 for x in vec)),Q)
    # Distance to a phase-aligned unit |1>, including norm loss.
    target_sq = sum(x[1]**2 for x in vec)
    radial = abs(Q-isqrt(target_sq))+1
    jump = F(root_up((int(endpoint*Q))**2+radial**2),Q)
    R = F(resid,Q*Q)
    A = V*h/Q**2
    B = B*h/Q
    print("T =",T,"max |q|, |f|, |df/ds| <=",*[upper(x,4) for x in mx])
    print("  terminal orthogonal norm <=",upper(endpoint),"integrated defect <=",upper(R))
    print("  centered second moment integral <=",upper(A,5),"fourth moment cost <=",upper(B,5))
    print("  centering shift <=",upper(F(ac,Q),5),"terminal jump <=",upper(jump))
    return jump,R,A,B,mx,F(ac,Q)


def tail_check():
    # Mehler at t=1/4 and |y| >= 16. e > 2.7.
    t = (4*4**63*2*F(3,2)**6*2*16**6*F(1,18)*F(10,27)**153)
    require((F(48,24))**2*t < F(1,10**18),"completion tail")

def fid(E,A,B,C,nbar,ds,de,err):
    return (1-2*A*ds-F(112,1000)*de-
            (E+B*ds+F(78,1000)*de+C*err)**2)/(1+nbar)

def budgets(T,jump,R,A,B,mx,centering):
    # Use the rounded caps in the proof, so the budgets can also
    # be checked independently without propagating the path.
    if T==48:
        cap = [F(4),F(68),F(230)]
        E,U,V,M,k,C = F('.01946'),F('84.73'),F('129.71'),F('4.57'),64,F('.047')
    else:
        require(T==42,"duration")
        cap = [F(7),F(131),F(486)]
        E,U,V,M,k,C = F('.04788'),F('75.47'),F('117.49'),F('8.20'),57,F('.056')
    require(all(x<=y for x,y in zip(mx,cap)) and mx[0]+centering<=M,"drive or center")
    require(jump+R+F(1,10**9)<=E and A<=U and B<=V,"certificate exceedance")
    require(k*k>=T*U and F(k,2000)+(V+2*M*k)/10**5+
            ((14+3*M)*V+3*M*M*k)/10**6 <= C,"calibration budget")
    print("  E, A, B, C caps =",upper(E,5),upper(U,2),upper(V,2),upper(C,3))
    print("  ideal p1 >=",lower(1-E**2))
    cases = [('cold',F('.1'),F('.00050'),F('.80')),
             ('thermal',F('.55'),F('.00025'),F('.60')),
             ('diffusion',F('.55'),F('.00110'),F('.50') if T==42 else F('.49'))]
    for name,nbar,ds,limit in cases:
        f = fid(E,U,V,C,nbar,ds,F('.01'),1)
        require(f>limit,"insufficient margin")
        print(" ",name,"p1 >=",lower(f),"with full calibration allowance")
    return E,U,V,C

# Each tuple changes the score, in units of 1/100000, at |Y| = i/8.
G80 = [(0,0),(3,100000),(9,88318),(10,0),(16,100000),(21,51504),
       (22,0),(26,69750),(27,100000),(28,51928)]
G60 = [(0,0),(2,47192),(3,100000),(8,0),(12,82995),(13,100000),
       (16,33365),(17,0),(20,100000),(23,76900),(24,0),(26,36687),
       (27,100000),(28,52583)]
J,D = 80,1024

def pi_check():
    def arc(n):
        vals = [F((-1)**i,(2*i+1)*n**(2*i+1)) for i in range(24)]
        return sum(vals),sum(vals[:-1])
    a,b = arc(5)
    c,d = arc(239)
    require(F(3141592653589793,10**15)<16*a-4*d and
            16*b-4*c<F(3141592653589794,10**15),"pi enclosure")
    r = F(1128379167095512,10**15)
    require(r*r*F(3141592653589794,10**15)<4 and
            (r+F(1,10**15))**2*F(3141592653589793,10**15)>4,"2/sqrt(pi)")
    return r

def integrals(t):
    # Integrate the Taylor polynomial of exp(-x^2) through x^240.
    from math import factorial
    z = -t*t
    term = F(1)
    terms = [term]
    for k in range(1,121):
        term *= z/k
        terms.append(term)
    require(abs(term*z/121)<F(1,10**60),"Taylor remainder")
    ans = []
    # Collect by powers of x for each moment.
    for j in range(J):
        val = sum(x/(2*k+2*j+1) for k,x in enumerate(terms))
        ans.append(val*t**(2*j+1)/factorial(j))
    return ans

def score(rule):
    from math import factorial
    r = pi_check()
    require(rule[0][0]==0 and rule[-1][0]==28 and
            all(0<=x<=100000 for i,x in rule),"score range")
    L = F(rule[-1][1],100000)
    m = [0]*J
    for (i,w),(k,u) in zip(rule,rule[1:]):
        require(0<=i<k<=28,"bin order")
        for j,t in enumerate(integrals(F(k,8))):
            m[j] += (w-u)*t
    # m[j] becomes a signed integer approximation to the coefficient
    # of c[n-j] in the centered score, with denominator Q.
    m = [(x*r*Q)//100000 for x in m]
    require(2*F(7,2)*F(49,4)**J/factorial(J)/(1-F(49,4*(J+1))) < F(1,Q),
            "Poisson tail")
    c = [F(comb(2*k,k),4**k) for k in range(D+1)]
    b = [int(x*Q) for x in c]
    require(max(map(abs,m))<10*Q,"moment rounding budget")
    scores = [L+F(sum(m[j]*b[n-j] for j in range(min(J,n+1))),Q**2)
              for n in range(D)]
    # c[n-j]/c[n] decreases in n. Enclose [D,infinity) without a cutoff.
    intervals = [(F(x,Q),F(x,Q)*c[D-j]/c[D]) for j,x in enumerate(m)]
    lo = L+c[D]*min(0,sum(map(min,intervals)))
    hi = L+c[D]*max(0,sum(map(max,intervals)))
    target = scores.pop(1)
    err = F(1,10**12)
    return min(lo,min(scores))-err,max(hi,max(scores))+err,target-err,target+err


# Alternative and null populations (units of 10^-8).
PAIRS = {
    80: ({1:80000000,3:19726158,9:30291,10:243551},
         {0:7551609,1:50000000,2:40573922,6:1827783,13:46686}),
    60: ({1:60000000,3:34640168,6:4784022,11:575810},
         {0:1541652,1:50000000,2:26256874,4:20741535,9:1362104,13:97835})
}

def hellinger(level):
    # Upper bound on one-shot 1 - Bhattacharyya affinity.
    from math import factorial, lcm
    L = 10**8 * 4**13 * factorial(13)
    def polynomial(probs, target):
        require(sum(probs.values())==10**8 and min(probs.values())>=0 and
                probs[1]==target*10**6 and min(probs)>=0 and max(probs)<=13,
                "invalid adversarial pair")
        return [sum(x*comb(2*(n-j),n-j)*(L//(10**8*4**(n-j)*factorial(j)))
                    for n,x in probs.items() if n>=j) for j in range(14)]
    alt, null = PAIRS[level]
    a,b = polynomial(alt,level),polynomial(null,50)
    p = [x-y for x,y in zip(a,b)]
    mult = lcm(*range(1,55,2))
    square = [0]*27
    for i,s in enumerate(p):
        for j,t in enumerate(p):
            square[i+j] += s*t
    mesh = 256
    anti = [v*(mult//(2*i+1))*mesh**(52-2*i) for i,v in enumerate(square)]
    def val(coef,k):
        s = 0
        for v in reversed(coef):
            s = s*k*k+v
        return s
    a,b = [[v*mesh**(26-2*i) for i,v in enumerate(c)] for c in (a,b)]
    total = prev = 0
    for k in range(8*mesh):
        # Q times an upper bound on exp(-(k/mesh)^2).
        m = mesh**2 * 2**24
        e = (Q*m)//(m+k*k)+1
        for j in range(24):
            e = (e*e)//Q+1
        den = (isqrt(val(a,k))+isqrt(val(b,k)))**2
        x = (k+1)*val(anti,k+1)
        require(x>=prev and den>0,"invalid integral")
        total += (e*(x-prev))//(den*L*mult*mesh**27)+1
        prev = x
    # Beyond 8, use p+q, and bound every power by its value at
    # 8 times exp(26*(y-8)/8). The net decay rate exceeds 12.
    tail = F(val(a,8*mesh)+val(b,8*mesh),L*mesh**26*12)*F(10,27)**64
    return (F(total,Q)+tail)*F(56419,100000)


def check_scores(rule,level):
    low,high,a,b = score(rule)
    if level==80:
        L,U,V = F('.492056'),F('.519282'),F('.571182')
        cut,n,bad = F('.55029'),92000,23000
    else:
        L,U,V = F('.525311'),F('.527067'),F('.548606')
        cut,n,bad = F('.5385625'),4450000,900000
    require(low>=L and high<=U and V<=a<=b<=V+F(1,10**6),"witness spectrum")
    p = F(level,100)
    null,alternative = (U+V+F(1,10**6))/2,p*V+(1-p)*L
    gap = min(cut-null,alternative-cut)
    require(gap>0 and 2*n*gap*gap>F('4.61'),"Hoeffding")
    h = hellinger(level)
    require(bad*h < F('1.6')*(1-h),"affinity")
    print("p1 >=",p,"vs p1 <= 1/2")
    print("  nuisance in ["+lower(low)+", "+upper(high)+"], target in ["+
          lower(a)+", "+upper(b)+"]")
    print("  null mean <=",upper(null,7),"alternative mean >=",lower(alternative,7))
    print("  threshold",upper(cut,7),"sufficient shots",n)
    print("  1-affinity <=",upper(h,12),"insufficient shots",bad)

def main():
    from math import factorial
    require(sum(F('4.61')**j/factorial(j) for j in range(20))>100,"exp upper tail")
    require(sum(F('1.6')**j/factorial(j) for j in range(12))+
            2*F('1.6')**12/factorial(12)<5,"exp lower tail")
    # r=800, pi<22/7. Upper bounds on the two quarter-period costs.
    require(F(22,7)*F(801,800)/F('28.28') < F('.112') and
            F(22,7)*F(801,800)*(F('1.733')+F('3.873'))/(8*F('28.28')) < F('.078'),
            "transfer cost")
    require(F('1.733')**2>3 and F('3.873')**2>15 and F('28.28')**2<800,"root bounds")
    tail_check()
    for pulse,T in [(PULSE_48,48),(PULSE_42,42)]:
        budgets(T,*run(pulse,T))
    for rule,level in [(G80,80),(G60,60)]:
        check_scores(rule,level)
    # True negative control. An uninformative score cannot separate the states.
    try:
        check_scores([(0,50000),(28,50000)],60)
    except ValueError as exc:
        require(str(exc)=="witness spectrum","unexpected failure")
        print("NEGATIVE CONTROL: constant score rejected at witness spectrum test")
    else:
        raise RuntimeError("negative control unexpectedly passed")
    print("PASS. Mathematical bounds only. No experimental observations supplied.")

if __name__ == "__main__":
    main()


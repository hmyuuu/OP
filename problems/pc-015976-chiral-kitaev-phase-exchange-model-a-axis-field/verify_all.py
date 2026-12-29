"""PC-15976: exact finite arithmetic checks for proof.md. No input, files, or network."""
from fractions import Fraction as Q
from itertools import product
from math import comb, isqrt


class Invalid(Exception):
    pass


def check(ok, reason):
    if not ok:
        raise Invalid(reason)


def upperroot(x):
    check(x >= 0, "negative radicand")
    k = 10**14
    y = Q(isqrt(int(x*k*k)) + 1, k)
    check((y-1/Q(k))**2 <= x <= y*y, "root bracket")
    return y


def decimal(x, n=9):
    """Truncate a nonnegative rational down. Only used for display."""
    check(x >= 0, "display sign")
    a, b = divmod(int(x*10**n), 10**n)
    return f"{a}.{b:0{n}d}"


def geometry(fault=False):
    # A=0, B=1. The list follows the hexagon with the two z edges at row j.
    L, M = 10, 20
    def v(j, k, s):
        check((j-k) % 2 == 0, "parity")
        return (j % (2*L), k % (2*M), s)
    stars = {}
    faces = []
    third = set()
    incident = {}
    for j in range(2*L):
        for k in range(j % 2, 2*M, 2):
            a, b = v(j, k, 0), v(j, k, 1)
            stars[b] = (v(j+1,k+1,0), v(j+1,k-1,0), a)
            stars[a] = (v(j-1,k-1,1), v(j-1,k+1,1), b)
            ring = (a,b,v(j+1,k+1,0),v(j,k+2,1),v(j,k+2,0),v(j-1,k+1,1))
            for i in range(3):
                third.add(tuple(sorted((ring[i],ring[i+3]))))
            for u in ring:
                incident.setdefault(u,set()).add(len(faces))
            faces.append(ring)
    def spin(u, c):
        return incident[u] & incident[stars[u][c]]
    def sign(u):
        return (-1)**(u[0]+u[2])
    check(len(stars) == 2*len(faces) == 4*L*M, "size")
    check(len(third)*2 == 3*len(stars), "third coordination")
    for u, nbr in stars.items():
        check(len(incident[u]) == 3, "trivalence")
        for c,w in enumerate(nbr):
            check(stars[w][c] == u and len(spin(u,c)) == 2, "bond")
            check(sign(u)*sign(w) == (1,1,-1)[c], "zigzag NN")
            outside = incident[u]-incident[w]
            for i,j in product(range(3), repeat=2):
                flips = spin(u,i) ^ spin(w,j)
                check((not flips) == (i == j == c), "NN syndrome")
                if i != c:
                    check(outside <= flips, "outer flip")
    for u,w in sorted(third):
        check(len(incident[u] & incident[w]) == 1 and sign(u)*sign(w) == -1,
              "third geometry")
        for i,j in product(range(3), repeat=2):
            flips = spin(u,i) ^ spin(w,j)
            check(0 < len(flips) <= (3 if fault else 4), "third flip count")
            check(spin(u,i)-incident[w] and spin(w,j)-incident[u], "third split")
    # Also test the matching rotation of section 5.3 using the actual local
    # commutation and flux incidences instead of a priori cosine powers.
    for gamma,alpha in ((0,2),(1,2),(2,0)):
        beta = 3-alpha-gamma
        dimer = {}
        patterns = set()
        for i in stars:
            if i[2]:
                continue
            j = stars[i][gamma]
            pattern = spin(i,beta) ^ spin(j,gamma)
            check(pattern == spin(i,alpha), "matching syndrome")
            check(tuple(sorted(pattern)) not in patterns, "distinct dimer flips")
            patterns.add(tuple(sorted(pattern)))
            dimer[i] = (i,beta)
            dimer[j] = (i,gamma)
        for i,nbr in stars.items():
            k,c = dimer[i]
            for a,j in enumerate(nbr):
                survives = (c != a and spin(i,a) == spin(k,alpha))
                check(survives == (i[2]==0 and a==alpha), "field sine term")
                l,d = dimer[j]
                active = ({k} if c!=a else set()) ^ ({l} if d!=a else set())
                check(len(active) == 1+int(a==alpha), "exchange cosine powers")
    for p, f in enumerate(faces):
        for i,u in enumerate(f):
            w = f[i-1]
            check(w in stars[u], "cyclic face")
            check(len(incident[u] & incident[w]) == 2, "two faces")
            check(stars[u].index(w) != stars[u].index(f[(i+1)%6]), "color")
    # Test the reflection including the seam on the back of the torus.
    for c in range(2*L):
        def mirror(u):
            return v(2*c-u[0],u[1],1-u[2])
        def right(u):
            return (3*u[0]+2*u[2]-3*c-1) % (6*L) < 3*L
        cuts = 0
        for f in faces:
            changes = [(u,f[i-1]) for i,u in enumerate(f) if right(u)!=right(f[i-1])]
            if changes:
                check(len(changes)==2 and all(mirror(u)==w for u,w in changes),
                      "mirror seams")
                cuts += 1
        check(cuts == 2*M, "cut face count")
    return len(faces)


def inverse_and_det(a):
    n = len(a)
    m = [list(map(Q,row))+[Q(i==j) for j in range(n)] for i,row in enumerate(a)]
    det = Q(1)
    for i in range(n):
        pivot = m[i][i]
        check(pivot != 0, "pivot")
        det *= pivot
        m[i] = [x/pivot for x in m[i]]
        for j in range(n):
            if j != i and m[j][i]:
                m[j] = [x-m[j][i]*y for x,y in zip(m[j],m[i])]
    return [r[n:] for r in m], det


def reflection_sample():
    # Two actual four-row half strips, with three sites per row.
    # Check the Schur formula and the exact squared graph overlap.
    def half(seed):
        h = [[0]*12 for _ in range(12)]
        for j in range(3):
            for k in range(3):
                for step in range(1 if j==1 else 2):
                    i, l = 3*j+k, 3*(j+1)+(k+step)%3
                    w = -1 if (j,k,step) in seed else 1
                    h[i][l],h[l][i] = w,-w
        return h
    left = half(set())
    right = half({(0,0,1),(2,2,0)})
    edge = [0,1,2,9,10,11]
    def transpose(a):
        return [list(r) for r in zip(*a)]
    def plus_diag(a,t):
        return [[x+(t if i==j else 0) for j,x in enumerate(r)]
                for i,r in enumerate(a)]
    def mul(a,b):
        return [[sum(x*y for x,y in zip(r,c)) for c in zip(*b)] for r in a]
    def det(a):
        return inverse_and_det(a)[1]
    def boundary(a,t):
        g,d = inverse_and_det(plus_diag(a,t))
        return [[g[i][j] for j in edge] for i in edge], d
    def joined(a,b,t):
        c = [[int(i==j and i in edge) for j in range(12)] for i in range(12)]
        return det(plus_diag([u+v for u,v in zip(a,c)] +
                             [[-x for x in u]+v for u,v in zip(c,b)], t))
    for t in (Q(1,2), Q(1), Q(5,2)):
        x,dl = boundary(left,t)
        y,dr = boundary(right,t)
        d = joined(left,right,t)
        check(d == dl*dr*det(plus_diag(mul(y,x),1)), "Schur formula")
        ll = joined(left,transpose(left),t)
        rr = joined(transpose(right),right,t)
        check(d*d < ll*rr, "strict reflection sample")
        delta = sum((x[i][j]-y[j][i])**2 for i in range(6) for j in range(6))
        # prod(1-lambda) <= 1/(1+sum lambda)
        check(d*d*(1+delta/(1+1/t**2)**2) <= ll*rr, "graph distance sample")


def folded(t, lower, m=9):
    v = t*t
    a = 1/(v+v/(v+4)) if lower else 1/(v+1)
    r = 1+(2 if lower else 1)*a
    for _ in range(m-2):
        r = 1+2*a-a*a/r
    return 1/(1+(1 if lower else 3)*a-a*a/r)


def path_test():
    for t,low in product((Q(1,2),Q(7,5),Q(5)),(True,False)):
        v = t*t
        a = (v+4)/(v*(v+5)) if low else 1/(v+1)
        path = [[0]*18 for _ in range(18)]
        for i in range(18):
            path[i][i] = 1+(2 if low or 0<i<17 else 1)*a
            if i:
                path[i-1][i] = path[i][i-1] = a
        g,_ = inverse_and_det(path)
        check(folded(t,low) == (g[8][8]+g[9][9])/2 + (-1 if low else 1)*g[8][9],
              "path folding")


def penalty(goal=Q(1,640)):
    # Lower Darboux sum, with separate monotone endpoints and downward rounding.
    def weight(t):
        return (t/(1+t*t))**2
    acc = 0
    for i in range(50,600):
        x,y = Q(i,100),Q(i+1,100)
        diff = max(0, folded(x,True)-folded(y,False))
        acc += int(10**12*diff**2*min(weight(x),weight(y)))
    bound = Q(7*acc,88*100*10**12)
    check(bound > goal,"integrated flux penalty")
    return acc,bound


def matter(fault=False, cap=Q(197,1000)):
    s = [Q(i,1000) for i in (2991,2917,2772,2558,2281,1948,1567,1148,700,235)]
    # Hermite divided differences and conversion to power coefficients.
    x = [a*a for a in s for _ in range(2)]
    v = [a for a in s for _ in range(2)]
    coef = []
    for k in range(len(x)):
        coef.append(v[0])
        v = [(v[i+1]-v[i])/(x[i+k+1]-x[i]) if x[i+k+1]!=x[i]
             else 1/(2*v[i]) for i in range(len(v)-1)]
    p = []
    for z,c in zip(reversed(x),reversed(coef)):
        p = [u-z*w for u,w in zip([c]+p,p+[0])]
    if fault:
        p[0] -= Q(1,10000)
    for a in s:
        check(sum(c*a**(2*i) for i,c in enumerate(p)) == a, "Hermite value")
        check(sum(i*c*a**(2*i-2) for i,c in enumerate(p) if i) == 1/(2*a),
              "Hermite slope")
    # Count returning two-step walks twice, by recurrence and coefficient formula.
    walks = {(0,0):1}
    disps = ((0,0),(1,1),(1,-1))
    val = Q(0)
    for k,c in enumerate(p):
        moment = sum(comb(k,l)**2*comb(2*l,l) for l in range(k+1))
        check(walks[0,0] == moment, "return moment")
        val += c*moment/8
        step = {}
        for (i,j),w in walks.items():
            for (a,b),(r,t) in product(disps,repeat=2):
                key = (i+a-r,j+b-t)
                step[key] = step.get(key,0)+w
        walks = step
    check(val < cap, "matter energy cap")
    return val


# K, Gamma, Gamma', J, J3 and an upper bound on the largest singular value, meV.
MODELS = {
    "Star": tuple(map(Q,("-7.567","4.276","2.362","-4.75","3.4","13.195"))),
    "Fit25": tuple(map(Q,("-25","7.5","-0.5","-2.5","0","27.516"))),
    "Fit5": tuple(map(Q,("-5","2.5","0","-0.5","0.5","5.5"))),
}


def witness(model, change_sign=False):
    K,G,R,J,T,s = model
    check(s >= abs(J-G) and 2*s >= abs(2*J+K+G) and
          (2*s-abs(2*J+K+G))**2 >= (K-G)**2+8*R*R, "bond spectral bound")
    n = (5,5,-1)
    def mat(c,i,j):
        if i==j:
            return J+K*(i==c)
        return R if c in (i,j) else G
    def contraction(c):
        return sum(n[i]*mat(c,i,j)*n[j] for i,j in product(range(3),repeat=2))/51
    x,y,z = map(contraction,range(3))
    check(x==y and z==J+(K+50*G-20*R)/51 and x==J+(25*K-10*G+40*R)/51,
          "oriented bond contractions")
    t = Q(-1 if change_sign else 1,2)
    u = (z-t*(3*J+K-z)-(1-t*t)*(x+y-3*T))/8
    # Independent contraction with all four types of two-point tensor.
    def corr(c,i,j):
        proj = Q(n[i]*n[j],51)
        if c==2:
            return t*(i==j)-(1+t)*proj
        return (1-t*t)*proj*(1 if c<2 else -1)
    total = sum(mat(c,i,j)*corr(c,i,j) for c,i,j in product(range(3),repeat=3))
    total += 3*T*sum(corr(3,i,i) for i in range(3))
    check(total == -8*u, "dimer energy")
    return u


def strong(model, rho=Q(1,2000), margin=Q(25,1000), h=Q(2), layer=Q(2),
           change_sign=False):
    K,G,R,J,T,s = model
    u = witness(model,change_sign)
    d = Q(197,1000)*s
    f2 = (K+J)**2+2*J*J+2*G*G+4*R*R
    x2 = 64*d*d/3
    check(0 < x2 < f2 and Q(3,64)*(f2-x2) >= Q(27,16)*rho*x2,
          "location of maximum")
    bound = (d + upperroot(Q(27,16)*rho*(f2-x2)) +
             upperroot(rho)*(Q(9,4)*abs(T)+Q(3,4)*layer) +
             h*upperroot(Q(3,2)*rho))
    check(u-bound >= margin, "dimer separation")
    check(u <= Q(61,10), "trial ceiling")
    return u,d,bound,u-bound


def weak(eps=Q(2,10**6)):
    # All energies here in units of the weak endpoint |K|.
    fmin = 2*1000**2
    parity = Q(22,7)*(Q(1,4000)+Q(1,2000))/(2*fmin)
    budget = Q(1,80_000_000)
    check(parity+Q(1,10**8) < budget, "physical parity allowance")
    cost = Q(1,1280)
    b = Q(1,8000)
    rhs = eps*upperroot(3*b/2)
    gap = cost*b-rhs-budget
    hopping = eps*upperroot(Q(3,2)*(b+Q(2,fmin)))
    check(gap > 2*hopping, "weak tail contraction")
    check(2*cost*b > rhs, "weak monotonicity")
    root = Q(6,1000)
    check(cost*root**2-eps*upperroot(Q(3,2))*root > budget,
          "weak mean ceiling")
    check((root+Q(16,1000))**2 < Q(1,2000), "flow length")
    return gap,hopping


def quadratic(gain=Q(1,140)):
    # Compare to the physical ground energy in each layer, m >= 2 if nonzero.
    parity = Q(22,7)*(Q(1,4000)+Q(1,2000))
    check(Q(1,640)-parity/2 > Q(1,2700), "physical defect cost")
    check(3/upperroot(Q(5))-8*parity/(4*1000**2) > Q(4,3),
          "total Pauli correlation")
    # Upper bound on sqrt(6) weakens both terms in the lower estimate.
    root = upperroot(Q(6))
    check(1-Q(1,25*6) >= Q(99,100), "sine bound")
    diff = Q(99,100)/(30*root)-root/400
    check(diff > gain, "quadratic energy gain")
    check(gain**2*Q(2,3) >= Q(1,29400), "quadratic lower coefficient")
    check(Q(3,2)*(2*2700)**2 == 43_740_000 and
          Q(3,2)*(2*640)**2 == 2_457_600, "quadratic upper coefficients")
    for gamma in range(3):
        alpha = 2 if gamma != 2 else 0
        beta = 3-alpha-gamma
        powers = [int(c!=beta)+int(c!=gamma) for c in range(3)]
        check(powers[alpha]==2 and powers[beta]==powers[gamma]==1,
              "dimer rotation powers")
    return diff


def filters(speed=Q(1,16)):
    # cosh(x) <= 1/(1-x^2/2), 0<=x<1.
    check(0 < speed < 1 and
          (Q(61,10)-Q(1,100))/(Q(61,10)-Q(25,1000)) > 1/(1-speed**2/2),
          "Chebyshev rate")
    # Integer arithmetic in the two tail cutoffs and bandwidth claim.
    # Their common period for shifts of F is 48000.
    for p in range(48000,96000):
        r = p//4000
        weak_r = p//6000
        check(weak_r+4*(p//48000) <= r, "bilocal budget")
        check(weak_r+1-2*(p//48000-1) >= Q(p,8000), "tail slabs")
        check((p//2000-r)//4 >= p//16000, "Chebyshev support")


def negative(label, fn, expected):
    try:
        fn()
    except Invalid as exc:
        check(str(exc)==expected, "unintended failure in "+label)
        print("REJECT",label,"|",expected)
    else:
        raise Invalid("surviving mutation "+label)


def main():
    print("PC-15976 | Partial Result | deterministic rational checks")
    print("PASS geometry",geometry(),"hexagons | both seams | NN and J3 syndromes")
    print("PASS matching rotations | nonvanishing field component and exchange powers")
    reflection_sample()
    path_test()
    print("PASS Schur and graph-distance samples | folded path inverses")
    z,bound = penalty()
    print("PASS Darboux numerator",z,"| cost per defect >",decimal(bound,12),"> 1/640")
    print("PASS 20 moments and 10 double nodes | majorant below",decimal(matter()+Q(1,10**9)))
    print("meV per spin | trial magnitude (down) | d | compression (up) | margin (down)")
    for name,model in MODELS.items():
        u,d,b,g = strong(model)
        print("PASS",name,decimal(u),decimal(d),decimal(b+Q(1,10**9)),decimal(g))
    strong(MODELS["Star"],Q(1,1250))
    strong(MODELS["Fit5"],Q(1,625))
    print("PASS common rho 1/2000 | Star 1/1250 | Fit5 1/625 | margin >= 0.025")
    gap,hopping = weak()
    print("PASS weak | gap >",decimal(gap,13),"| hopping <",decimal(hopping+Q(1,10**13),13))
    print("PASS a-axis quadratic gain >",decimal(quadratic(),10),"| density >= epsilon^2/29400")
    filters()
    print("PASS spectral filters | bilocal order floor(F/48000) | RMS flow > 0.016")
    fit = MODELS["Fit25"]
    negative("truncate J3 flips to three",lambda: geometry(True),"third flip count")
    negative("raise penalty to 1/600",lambda: penalty(Q(1,600)),"integrated flux penalty")
    negative("decrease interpolant constant",lambda: matter(True),"Hermite value")
    negative("lower cap to 0.1969",lambda: matter(cap=Q(1969,10000)),"matter energy cap")
    negative("ignore off-axis mixing",lambda: witness(fit[:-1]+(Q("27.5"),)),"bond spectral bound")
    negative("reverse dimer coherence",lambda: strong(fit,change_sign=True),"dimer separation")
    negative("double common density",lambda: strong(fit,Q(1,1000)),"dimer separation")
    negative("double weak field",lambda: weak(Q(4,10**6)),"weak tail contraction")
    negative("raise quadratic gain to 1/130",lambda: quadratic(Q(1,130)),"quadratic energy gain")
    negative("double filter rate",lambda: filters(Q(1,8)),"Chebyshev rate")
    print("PASS 10/10 negative controls | analytic arguments and scope in proof.md")


if __name__ == "__main__":
    main()

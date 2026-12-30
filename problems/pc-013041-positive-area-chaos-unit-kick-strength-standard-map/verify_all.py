"""PC-13041. Exact certificate for the standard map at K = 1.

Only integers and fractions. No data files, random sampling, threads or network.
See proof.md for the normalization, inequalities and correspondence of variables.
"""
from math import isqrt, factorial
from fractions import Fraction as F

B = 1 << 20
H = 1 << 30
N = 480

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

def ceildiv(n, d):
    return -(-n // d)

def root_up(n):
    return isqrt(n-1)+1 if n else 0

def arctan(d):
    a = sum(F((-1)**i, (2*i+1)*d**(2*i+1)) for i in range(25))
    return a-F(1,51*d**51), a

def make_rows(n, offset=0):
    a,b = arctan(5)
    c,d = arctan(239)
    tau = F(6283185307179586476925,10**21)
    require(tau < 32*a-8*d < 32*b-8*c < tau+F(1,10**21), "circle enclosure")
    rows = []
    for i in range(n//2+1):
        x = i*tau/n
        # Taylor polynomials through degree 39
        term = F(1)
        sn, cs = 0, 0
        for j in range(20):
            cs += term
            term = term*x/(2*j+1)
            sn += term
            term = -term*x/(2*j+2)
        err = F(4**40, factorial(40)) + F(1,10**21)
        require(err < F(1,10**20), "Taylor remainder")
        u = round(H*(2*i-n*sn/tau)) + offset
        q = round(H*(2-cs))
        require(abs(F(u,H) - (2*i-n*sn/tau))+n*err < F(1,H), "reflection sample")
        require(abs(F(q,H) - (2-cs))+err < F(1,H), "slope sample")
        rows.append((u,q))
    require(rows[0][0] == 0 and rows[-1][0] == n*H, "seam")
    require(all(x[0] < y[0] for x,y in zip(rows, rows[1:])), "monotonicity")
    return rows

def prolong(G):
    m = len(G)
    L = []
    for i,V in enumerate(G):
        W = G[(i+1)%m]
        for j in range(2):
            v = [tuple((a+b)//2 for a,b in zip(r,s)) for r,s in zip(V,W)] if j else V
            u = []
            for k,a in enumerate(v):
                u.extend((a,tuple((x+y)//2 for x,y in zip(a,v[(k+1)%m]))))
            L.append(u)
    return L

def relax(G, rows):
    # Arbitrary integer proposal algorithm. Only the finished field is used.
    n = len(G)
    h = n//2
    U = []
    for i in range(h+1):
        y,q = rows[i]
        k,t = divmod(y,H)
        V = G[i]
        L = []
        for j in range(n):
            l = (k-j)%n
            a,b,c = V[l]
            d,e,f = V[(l+1)%n]
            a += (d-a)*t//H
            b += (e-b)*t//H
            c += (f-c)*t//H
            a += (q*(q*c-2*H*b))//(H*H)
            b = q*c//H-b
            r = isqrt(a*c-b*b)
            L.append((a*B//r,b*B//r,c*B//r))
        U.append(L)
    for i in range(h+1):
        for j in range(i+1):
            for l in ((j,-j) if 0<j<h and i<h else (j,)):
                a,b,c = U[i][l]
                f,e,d = U[j][i if l>=0 else -i]
                a += d
                b += e
                c += f
                r = isqrt(a*c-b*b)
                a,b,c = a*B//r,b*B//r,c*B//r
                G[i][l] = G[-i][-l] = (a,b,c)
                G[l][i] = G[-l][-i] = (c,b,a)

def propose(rows):
    m = N//4
    G = [[(B,0,B)]*m for i in range(m)]
    for step,count in [(4,120),(2,80),(1,65)]:
        if step<4:
            G = prolong(G)
        R = [(y//step,q) for y,q in rows[::step]]
        for _ in range(count):
            relax(G,R)
    return [[(a+2,b,c+2) for a,b,c in V] for V in G]

def audit(G):
    n = len(G)
    require(n==N and all(len(row)==n for row in G),"shape")
    for i,V in enumerate(G):
        for j,(a,b,c) in enumerate(V):
            require(a>0 and a*c-b*b>=B*B, "determinant")
            require(G[j][i]==(c,b,a), "swap")
            require(G[-i][-j]==(a,b,c), "inversion")
            require(a+c < 360*B, "trace bound")


# Closed Newton-Cotes, used ONLY for exact polynomial moments.
WX=(1364651,9903168,-7587864,35725120,-51491295,87516288,-87797136,87516288,-51491295,35725120,-7587864,9903168,1364651)
WY=(7,32,12,32,7)

def quadtest(wx=WX, wy=WY):
    for ww,d in [(wx,13),(wy,5)]:
        require(sum(ww)>0,"weights")
        for j in range(d+1):
            require(sum(t*i**j for i,t in enumerate(ww))*(j+1)==sum(ww)*(len(ww)-1)**j,"moment")

def asinh_up(x):
    # Units B. Integrate 1 - (1+t^2)^(-1/2) >= t^2 / (2*(1+x^2)).
    return x - x**3//(6*(B*B+x*x))


def patches(rows,i, reverse_bug=False):
    """Split one strip in x. Width is a/M, x fraction h/D, slope p/Q."""
    u,q = rows[i]
    v,r = rows[i+1]
    diff = v-u
    D = 12*diff
    M = 12*H
    S = 4*B*D*M
    Q = D*H
    for k in range(u//H,ceildiv(v,H)):
        low = max(u,k*H)
        high = min(v,(k+1)*H)
        for sign in (1,-1):
            b = k+(sign<0)
            weights = []
            for j,w in enumerate(WX):
                t = (12-j)*low+j*high
                h = t-12*u
                a = sign*(t-M*b)
                p = q*D+h*(r-q)
                # The sign selects the adjacent vertex, the weight is unsigned.
                delta = sign*a if reverse_bug else a
                require(0 <= delta <= M and 0 <= h <= D, "patch coordinates")
                require(t == M*b+sign*delta, "patch reflection")
                weights.append((w*a,(D-h)*4*M,h*4*M,(D-h)*delta,h*delta,p))
            weight = sum(w[0] for w in weights)
            require(weight>0 and high>low, "positive patch")
            yield b,sign,weights,weight,(high-low)*weight,diff*M*sum(WX),S,Q

THRESHOLDS = (5,10,15,20,25,30,35,40,45,50,60,70)
LEVELS = (6,11,16,21,31)


def summarize(m, m2, v, v2, mv, r, den, d, e):
    # Integrals divided by patch area. To recover L, L^2, V, V^2, LV, R
    # divide the first six arguments by den times d,d^2,e,e^2,de,4e^2.
    # The output uses units of B and rounds upward. Lower bounds are negated.
    Z=B*B
    mean=m*Z//(den*d)
    upper=ceildiv(m*Z,den*d)
    second=ceildiv(m2*Z*Z,den*d*d)
    square_v=ceildiv(v2*Z*Z,den*e*e)
    extra=ceildiv(r*Z,den*e*e*4)
    require(second>=0 and square_v>=Z*Z and extra>=0,"moments")
    require(m*m<=den*m2 and v*v<=den*v2 and mv*mv<=m2*v2, "moment inequality")
    require(upper+extra>=0,"nonnegative integral")
    a=second+root_up(second*square_v)
    lower=B*max(0,mean)**2//root_up(second*a) if a else 0
    half_rho2=B*max(0,mean)**2//(2*a) if a else 0
    cost=asinh_up(root_up(upper+extra))
    out=[cost,-lower,-half_rho2,ceildiv(upper+extra,B)]
    for k in THRESHOLDS:
        # t is the integer part of B*k/100
        t=k*B//100
        cutoff=t*t+t**4//(3*Z)
        slope=2*t+4*t**3//(3*Z)
        h=upper-cutoff+root_up(second+cutoff*(cutoff-2*mean))
        hinge=ceildiv(h+2*extra,2*slope)
        if 2*t<cost:
            hinge=min(hinge,ceildiv(upper+extra+cost*cost,2*cost)-t)
        out.append(min(cost,hinge))
    for k in LEVELS:
        a1=(10000-k*k)*m*e-k*k*v*d
        a2=((10000-k*k)**2*m2*e*e+k**4*v2*d*d-2*(10000-k*k)*k*k*mv*d*e)
        out.append(-(B*a1*a1//(den*a2)) if a1>0 else 0)
    return out

def reference_patch(G,rows,i,base,sign,j):
    """Direct Fraction recomputation at selected patches.

    Uses ordinary bilinear weights, a trace pairing instead of a difference
    determinant, and the actual fractional grid coordinates. No scaled moments.
    """
    def matrix(x,y):
        a,b=x//1,y//1
        f,g=x-a,y-b
        values=[0,0,0]
        for di,wi in enumerate((1-f,f)):
            for dj,wj in enumerate((1-g,g)):
                for k,z in enumerate(G[(a+di)%N][(b+dj)%N]):
                    values[k]+=wi*wj*F(z,B)
        return values

    low,q0=rows[i]
    high,q1=rows[i+1]
    k=base-(sign<0)
    u0=max(F(low,H),F(k))
    u1=min(F(high,H),F(k+1))
    res=[0]*6
    area=0
    for h,w in enumerate(WX):
        u=u0+(u1-u0)*F(h,12)
        x=(u*H-low)/(high-low)
        slope=(q0+(q1-q0)*x)/H
        for t,v in enumerate(WY):
            y=j+(u-base)*F(t,4)
            a,b,c=matrix(i+x,y)
            A,D,C=matrix(i+x,u-y)
            da=a*c-b*b
            dc=A*C-D*D
            pair=a*C+c*(A-2*slope*D+slope*slope*C)-2*b*(slope*C-D)
            L=(pair-da-dc)/4
            V=(da+dc)/2
            R=(da-dc)**2/16
            weight=w*v*abs(u-base)
            area+=weight
            for index,z in enumerate((L,L*L,V,V*V,L*V,R)):
                res[index]+=z*weight
    mass=(u1-u0)*F(H,high-low)*area/(sum(WX)*sum(WY))
    require(isinstance(mass,F) and all(isinstance(a,F) for a in res),"rational replay")
    return mass,tuple(z/area for z in res)


def integrate(G,rows):
    replays=0
    total=[0]*(4+len(LEVELS)+len(THRESHOLDS))
    area=0
    for i in range(N//2):
        T=[0]*len(total)
        W=0
        V,U=G[i],G[i+1]
        for k,sign,weights,weight,num,den,S,Q in patches(rows,i):
            # Unnormalized P at each quadrature node has entries x,-y,z
            # divided by S. The reflected point uses X,-Y,Z divided by S.
            # The two phases advance in opposite directions along a column.
            s2=S*S
            q2=Q*Q
            scale=weight*sum(WY)
            for j in range(N):
                l=(k-j)%N
                if j>l:
                    continue
                count=1 if j==l else 2
                a,b,c=V[j]
                d,e,f=U[j]
                A,C,E=V[l]
                D,F1,G1=U[l]
                a1,b1,c1=V[(j+sign)%N]
                d1,e1,f1=U[(j+sign)%N]
                A1,C1,E1=V[(l+sign)%N]
                D1,F2,G2=U[(l+sign)%N]
                a1-=a; b1-=b; c1-=c
                d1-=d; e1-=e; f1-=f
                A1-=A; C1-=C; E1-=E
                D1-=D; F2-=F1; G2-=G1
                m=m2=v=v2=mv=r=0
                for w,lo,hi,L,R,p in weights:
                    x=lo*a+hi*d
                    y=lo*b+hi*e
                    z=lo*c+hi*f
                    X=lo*A+hi*D
                    Y=lo*C+hi*F1
                    Z=lo*E+hi*G1
                    dx=L*a1+R*d1
                    dy=L*b1+R*e1
                    dz=L*c1+R*f1
                    dX=L*A1+R*D1
                    dY=L*C1+R*F2
                    dZ=L*E1+R*G2
                    X+=4*dX; Y+=4*dY; Z+=4*dZ
                    sm=sm2=sv=sv2=smv=sr=0
                    for h in WY:
                        dp=x*z-y*y
                        dq=X*Z-Y*Y
                        v0=dp+dq
                        # nd is -det(P - J^t P_ref J) times S^2 Q^2.
                        nd=((y+Y)*Q-p*Z)**2-((x-X)*q2+p*(2*Q*Y-p*Z))*(z-Z)
                        sm+=h*nd
                        sm2+=h*nd*nd
                        sv+=h*v0
                        sv2+=h*v0*v0
                        smv+=h*nd*v0
                        sr+=h*(dp-dq)**2
                        x+=dx; y+=dy; z+=dz
                        X-=dX; Y-=dY; Z-=dZ
                    m+=w*sm
                    m2+=w*sm2
                    v+=w*sv
                    v2+=w*sv2
                    mv+=w*smv
                    r+=w*sr
                unit_l,unit_v=4*s2*q2,2*s2
                # Both branches and all cuts in a selection of strips.
                if i in (0,1,57,120,198,239) and j==0:
                    mass,direct=reference_patch(G,rows,i,k,sign,j)
                    computed=(F(m,scale*unit_l),F(m2,scale*unit_l**2),
                              F(v,scale*unit_v),F(v2,scale*unit_v**2),
                              F(mv,scale*unit_l*unit_v),F(r,4*scale*unit_v**2))
                    require(mass==F(num,den) and direct==computed,"direct replay")
                    replays+=1
                out=summarize(m,m2,v,v2,mv,r,scale,unit_l,unit_v)
                for j1,a in enumerate(out):
                    T[j1]+=count*num*a
                W+=count*num
        require(W==den*N,"coverage")
        for j1,a in enumerate(T):
            total[j1]+=ceildiv(a,den)
        area+=W//den
    require(area*2==N*N and replays>=12,"total area and replays")
    print("PASS",replays,"patches independently recomputed with fractions")
    return [F(z,area*B) for z in total]

def errors(G):
    total=0
    squares=0
    for i in range(N):
        for j in range(N):
            # Only across the two opposite sides
            cross=max(a*f+c*d-2*b*e for a,b,c in (G[i][j],G[i-1][j]) for d,e,f in (G[i][j-1],G[i-1][j-1]))
            total+=root_up(cross-2*B*B)
            squares+=cross**2-4*B**4
    C=sum(c for V in G for a,b,c in V)
    dg=F(44,7*8*N)+F(1,H)
    dq=F(44**2,7**2*8*N**2)+F(1,H)
    C2=sum(c*c for V in G for a,b,c in V)
    rms=dg*root_up(squares)/(4*B**2*N)+dq*root_up(C2)/(2*B*N)
    mean=(dg*total+dq*C)/(2*B*N*N)
    slope=(F(N,6)*total+C)/(2*B*N*N)
    return mean,rms,slope


def reject(name,reason,fn):
    try:
        fn()
    except ValueError as problem:
        require(str(problem)==reason, "wrong failure for "+name)
        print("REJECT",name,"->",reason)
        return
    raise RuntimeError("mutation survived: "+name)


def controls(G,rows):
    def changed(i,j,entry):
        saved=G[i][j]
        try:
            G[i][j]=entry
            audit(G)
        finally:
            G[i][j]=saved

    reject("shift knot by two units","reflection sample",lambda: make_rows(N,2))
    reject("change x weight","moment",lambda: quadtest((WX[0]+1,)+WX[1:]))
    reject("drop y endpoint","moment",lambda: quadtest(WX,WY[1:]))
    reject("signed interpolation fraction","patch coordinates",
           lambda: list(patches(rows,0,reverse_bug=True)))
    reject("singular form","determinant",lambda: changed(0,0,(B,B,B)))
    reject("asymmetric diagonal","swap",lambda: changed(0,0,(B,0,2*B)))
    a,b,c=G[1][1]
    reject("break central symmetry","inversion",lambda: changed(1,1,(a+1,b,c+1)))
    reject("impossible moments","moment inequality",
           lambda: summarize(2,1,1,1,0,0,1,1,1))
    reject("excess trace","trace bound",lambda: changed(0,0,(181*B,0,181*B)))


def decimal_bound(x,up=True):
    n=10**9
    k=ceildiv(x.numerator*n,x.denominator) if up else x.numerator*n//x.denominator
    require(k>=0,"negative display")
    return f"{k//n}.{k%n:09d}"


def report(results,err):
    delta,rms,slope=err
    upper,neg_lower,neg_bias,m2=results[:4]
    hinges=results[4:4+len(THRESHOLDS)]
    volumes=results[4+len(THRESHOLDS):]
    cap=upper+delta
    floor=-neg_lower-delta
    bias=-neg_bias-delta/2
    print("Mean error <=",decimal_bound(delta),"  RMS error <=",decimal_bound(rms))
    print("K variation coefficient <=",decimal_bound(slope))
    print("Surrogate mean stretch log <=",decimal_bound(upper))
    print("Surrogate mean squared stretch log <=",decimal_bound(m2))
    print("Mean stretch log >=",decimal_bound(floor,False),"and <=",decimal_bound(cap))
    print("Entropy <=",decimal_bound(cap),"nats/iterate")
    print("Half mean tanh^2 >=",decimal_bound(bias,False))
    print("Angular obstruction >=",decimal_bound(16*bias/27,False))
    require(delta<F(324,10**6) and rms<F(463,10**6),"interpolation bounds")
    require(cap<=F(81663501,10**9) and floor>F(77,1000),"stretch bounds")
    require(16*bias/27>=F(3687441,10**9),"angular obstruction")
    require(bias>F(62,10000) and slope<F(15593,1000),"bias and parameter bounds")
    for k,z,goal in zip(LEVELS,volumes,(36,20,11,6,1)):
        value=-z-10000*rms*rms
        print("Area d >",F(k-1,100),">=",decimal_bound(value,False))
        require(value>F(goal,100),"one-step area")
    eps=F(1,200)
    bounds=[]
    for k,v in zip(THRESHOLDS,hinges):
        t=F(k,100)+eps
        upper_loss=v+rms*rms/(4*eps)
        print("Excess at",t,"<=",decimal_bound(upper_loss))
        bounds.append((t,upper_loss))
    for k,goal in zip(range(2,9),(305000,123000,44000,13000,4300,1700,750)):
        a=F(k,10)
        bound=min(z/(a-t) for t,z in bounds if t<a)
        print("Area chi >=",a,"<=",decimal_bound(bound))
        require(bound<F(goal,10**6),"limiting tail")
        if k in (5,8):
            require(bound<=F({5:12943078,8:711344}[k],10**9),"reported tail")


def main():
    print("PC-13041 | Partial Result | K=1 | integer and rational certificate",flush=True)
    quadtest()
    rows=make_rows(N)
    G=propose(rows)
    audit(G)
    print("PASS",N*N,"vertices, determinant, symmetries, trace, polynomial moments")
    controls(G,rows)
    audit(G)
    err=errors(G)
    print("Integrating both reflection branches by exact patch moments",flush=True)
    report(integrate(G,rows),err)
    print("PASS | 9 mutations rejected | entropy positivity remains open")


if __name__=="__main__":
    main()

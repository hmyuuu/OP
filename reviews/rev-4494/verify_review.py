#!/usr/bin/env python3
"""Independent audit of PC-12809, submission 4d1949a (standard library only).
No options: anonymized derived numerical summaries and adversarial controls.
--pinned-dir PATH: read a locally extracted snapshot, including the raw LCR data.
Uses only data from that folder, never executes or imports submission code.
For the full check use Python >=3.12 for math.sumprod. No network access.
A zero exit status means the audit findings, including the errors, reproduced.
"""
import argparse
from collections import Counter
from hashlib import sha256
import json
import math
from math import comb, cos, exp, fsum, log, pi, sin, sqrt
from pathlib import Path
import re
from statistics import NormalDist

def check(cond, message):
    if not cond:
        raise AssertionError(message)

def close(a, b, label, tol=1e-8):
    check(math.isclose(a, b, rel_tol=tol, abs_tol=tol), f"{label}: {a} vs {b}")

def rejected(label, action):
    try:
        action()
    except AssertionError as err:
        print("EXPECTED FAIL", label, "-", err)
    else:
        raise AssertionError("undetected mutation " + label)

def bisect_increasing(f, target, a=0., b=1.):
    for _ in range(58):
        m = (a+b)/2
        if f(m) < target:
            a = m
        else:
            b = m
    return (a+b)/2

def bh(ps):
    n = len(ps)
    check(n and all(0 <= p <= 1 for p in ps), "invalid p")
    ordered = sorted(ps)
    adj = {p:min(1., min(n*u/j for j,u in enumerate(ordered,1) if u>=p)) for p in ps}
    return [adj[p] for p in ps]

def stats(ps):
    q = bh(ps)
    n, x = len(ps), sum(p<.05 for p in ps)
    # Fisher reference via Erlang survival. Independence is a reference assumption.
    t = -fsum(log(p) for p in ps)
    fisher = exp(-t)*fsum(t**j/math.factorial(j) for j in range(n))
    return x, sum(a<=.05 for a in q), min(q), fisher

def bin_tail(n, k, p):
    return fsum(comb(n,i)*(p**i*(1-p)**(n-i)) for i in range(k,n+1))

def interval(x, n):
    # Sum masses evaluated in log space.
    def tail(p, k):
        return fsum(exp(log(comb(n,i))+i*log(p)+(n-i)*math.log1p(-p))
                    for i in range(k,n+1))
    return (bisect_increasing(lambda p:tail(p,x),.025) if x else 0.,
            bisect_increasing(lambda p:tail(p,x+1),.975) if x<n else 1.)

def ks_uniform(ps):
    """Two-sided one-sample KS against an iid uniform reference (Durbin matrix)."""
    n=len(ps)
    d=max(max(i/n-p,p-(i-1)/n) for i,p in enumerate(sorted(ps),1))
    k=math.ceil(n*d)
    m,h=2*k-1,k-n*d
    a=[[float(j<=i+1) for j in range(m)] for i in range(m)]
    scale=exp(math.lgamma(n+1)/n)/n
    for i in range(m):
        a[i][0]-=h**(i+1)
        a[-1][i]-=h**(m-i)
    a[-1][0]+=max(0,2*h-1)**m
    for i in range(m):
        for j in range(min(m,i+2)):
            a[i][j]*=scale/math.factorial(i-j+1)
    row=[float(i==k-1) for i in range(m)]
    while n:
        cols=list(zip(*a))
        if n%2:
            row=[math.sumprod(row,c) for c in cols]
        n//=2
        if n:
            a=[[math.sumprod(r,c) for c in cols] for r in a]
    return 1-row[k-1]

class Mix:
    """Integrate a finite product of linear factors by positive beta components."""
    def __init__(self, ratios):
        check(all(math.isfinite(r) and r>0 for r in ratios), "invalid ratio")
        self.r = ratios
        self.n = len(ratios)
        coef = [1.]
        for r in ratios:
            coef = [a+r*b for a,b in zip(coef+[0.], [0.]+coef)]
        w = [c/comb(self.n,k) for k,c in enumerate(coef)]
        self.mass = [v/fsum(w) for v in w]
        self.mle = bisect_increasing(self.negscore,0.)
        self.lr = bisect_increasing(lambda x:2*(self.ll(self.mle)-self.ll(x)),2.706,self.mle)
        self.bayes = bisect_increasing(self.cdf,.95)

    def negscore(self,x):
        return fsum((1-r)/((1-x)+x*r) for r in self.r)

    def ll(self,x):
        return fsum(log((1-x)+x*r) for r in self.r)

    def cdf(self,x):
        # I_x(k+1,n-k+1) is the binomial survival above k in n+1 trials.
        tail = 0.
        vals = []
        for i in range(self.n+1,0,-1):
            tail += comb(self.n+1,i)*x**i*(1-x)**(self.n+1-i)
            vals.append(tail*self.mass[i-1])
        return fsum(vals)

    def audit_grid(self):
        v = [self.ll(j/2000) for j in range(2001)]
        best = max(v)
        post = [exp(x-best) for x in v]
        denom = fsum(post)-(post[0]+post[-1])/2
        acc = 0.
        for j,p in enumerate(post):
            acc += p
            if acc >= .95*denom:
                break
        return (v.index(best)/2000, max(i for i,x in enumerate(v) if 2*(best-x)<=2.706)/2000,
                j/2000, fsum(i*p for i,p in enumerate(post[:-1]))/2000/denom + .5*post[-1]/denom)

    def report(self,name,grid=None):
        m,l,b,mean = self.audit_grid()
        if grid is not None:
            for k,x in zip(("pi_hat","ub95_lr","ub95_bayes","post_mean"),(m,l,b,mean)):
                close(grid[k],x,name+" "+k)
            for x,y in zip(grid["grid"],grid["ll"]):
                close(y,self.ll(x)-self.ll(m),name+" ll")
        print(f"{name}  mle={self.mle:.8f}  LR={self.lr:.8f}  U95={self.bayes:.8f}"
              f"  grid LR/U={l:.4f}/{b:.4f}  true CDF(grid U)={self.cdf(b):.8f}")
        return l,b

# Derived statistics only. Each series is independently sorted and rounded.
# T1 tail ranks in 1e-8 units, T2 window exceedance ranks out of 12001,
# density ratios f1/f0 at full or half amplitude in 1e-8 units.

CP = [int(v)/100000000 for v in """
2843676 3772084 8010715 9964337 12519944 13321738 14003607 17109817 18999348 22053328 28007018
33230814 33758858 34520225 36637640 36657624 37575413 38617965 41578934 42447772 45809657
48617356 50653867 51370748 54631521 55282284 56963670 57414676 59604810 65286610 66155216
67940800 68601199 71077982 71890442 74996051 84575330 94668222
""".split()]
CW = [int(v)/12001 for v in """
212 868 1306 1964 2055 2183 2484 2591 3355 3448 4299 4603 5161 5931 6221 6440 6443 7655 7672
7713 8123 8459 8485 9070 9433 9480 9739 10050 10079 10321 10331 10762 11038 11192 11286 11326
11424 11694
""".split()]
CR = [int(v)/100000000 for v in """
2509846 11747616 15273882 22702487 26317617 26537294 41712189 42014077 44111026 44602377
47805132 48997017 52232925 53504866 54343403 54932989 57674266 58527588 59122082 61443946
62070279 62601051 64058687 65043072 65632829 69119567 69713066 71914207 81694541 84417138
88723602 97079050 97318034 107105185 108222075 176856687 310954720 372547774
""".split()]
CH = [int(v)/100000000 for v in """
14309230 36538488 42330579 48389942 57531084 59478644 66650099 70546370 71212095 71392400
77490806 78597862 79169911 79494768 79613396 80984036 82648059 84973649 85172984 85650281
85880029 86462972 86586672 89962038 91172620 92179333 92797691 93794204 94948657 101304654
101904354 106366832 123845597 148906876 170080092 244951579 290875002 525486118
""".split()]
BP = [int(v)/100000000 for v in """
766900 1046087 1524796 7047965 7799719 8246607 10593251 11035528 11691042 11905017 13309682
14139803 14671958 14746678 14883286 14904501 15444083 15938789 16985234 17820284 19054588
22885333 24208738 25431987 26238283 27391229 29770257 30074525 30411854 30695172 30969582
31386619 32269359 34588293 34886055 34909954 36567932 37261368 41404029 41662609 46607312
47113972 48936850 50385124 50832561 50893350 50997582 53401527 56637079 56883338 58680313
60801531 61785619 62680849 63100153 63663341 63851347 63932157 63992031 65374379 66958406
68381035 68704843 73588347 74542869 78042782 78328392 78506292 81946951 82923995 83912753
84671578 85331860 86340198 92426136 95886431 95981999 96617063 99348556 99806162
""".split()]
BW = [int(v)/12001 for v in """
32 65 109 348 382 562 569 727 879 1734 1744 1755 1849 2064 2074 2077 2109 2460 2827 2850 3137
3143 3315 3436 3443 3473 4588 4765 5059 5352 5365 5397 5721 5758 6466 6499 6536 6549 6894 7028
7209 7223 7233 7657 7697 8005 8242 8257 8491 8542 8696 8716 8774 8867 8964 8987 9224 9291 9403
9630 9722 9724 9737 10022 10186 10301 10448 10560 10649 10797 10862 10961 10969 11085 11098
11134 11257 11436 11880 11935
""".split()]
BR = [int(v)/100000000 for v in """
49125780 51196786 52058768 52708776 54545813 55303659 55974213 56019461 57029730 57220556
57460796 57532788 59713491 59807922 60551542 60564529 61214284 61580967 62326900 62957996
63306327 64152202 64178884 64812726 65036360 66804155 66872480 67114480 67717005 67980176
68024614 69256019 69662252 69816596 70719711 71482510 71740094 71845073 72408269 72686209
74101774 74872895 75924488 76331952 76531033 76834150 77641509 77925298 78314944 79485800
80112077 80392979 80717178 81394006 81973664 84612400 84682468 85450058 85473639 86327344
86794490 88217578 88352585 88405893 88754191 90351531 90362409 92318277 94796586 108250432
120476133 134000100 139519942 140674504 170132175 177777036 202218495 497656384 511056028
516517856
""".split()]
BH = [int(v)/100000000 for v in """
71550270 74319651 76432328 79008583 79306779 79516665 80327249 81088296 81342735 81377363
81711499 82454675 83123872 83395466 83556065 83823614 83987181 84074983 84740434 84806991
85051733 85143668 85182616 86279975 86346028 86519342 87086367 87426520 87653993 87699137
88113230 88758414 88953842 89699953 89905670 90827128 90910771 91285027 91472592 91607994
91923198 92091162 93268571 93322581 93397049 94034409 94038958 94120965 94230550 94808136
95578086 96279361 98296957 100020268 101964928 102295631 103316703 103941841 104528155 105465132
105547758 106184356 106524398 107495674 108402679 109535449 109638935 110244991 111141501
113091383 114049795 117650098 119827721 123352615 130776106 130884986 135084176 236068253
239034403 444387421
""".split()]

def summary(name,p,w,r,h,expected):
    for field,seq in zip(("T1","T2win"),(p,w)):
        x,y,q,f = stats(seq)
        print(f"{name} {field} n={len(seq)} local={x} BH={y} min_q={q:.8f} "
              f"Fisher={f:.8f} expected={len(seq)*.05:.1f} binom_tail={bin_tail(len(seq),x,.05):.8f}")
        check((x,y)==(expected[field],0),"unexpected rejection count "+field)
    for key,ratios in (("full",r),("half",h)):
        model=Mix(ratios)
        l,b=model.report(name+" "+key)
        check((l,b)==expected[key],"grid changed "+key)
        if key=="full":
            count=next(i for i in range(model.n+1) if fsum(model.mass[:i+1])>=.95)
            printed=.233 if name=="claims" else .267
            print(f"mass through printed {printed} = {model.cdf(printed):.8f}, "
                  f"iid latent count 95th percentile {count}/{model.n}")
            rejected(name+" advertised uniform-prior limit",
                     lambda:close(model.cdf(b),.95,"CDF at submitted endpoint",.0005))
            close(model.bayes,expected["U"],"corrected U95",.000001)

def clean(raw,half=False):
    ts,conv,ul=[dict(raw[k]) for k in ("ts","fit_convergence","flux_upper_limits")]
    check(len(ts)==len(raw["ts"])==len(raw["flux"])+len(ul),"time axis")
    check(set(ts)==set(conv)==set(ul)|{t for t,_ in raw["flux"]},"TS index")
    obs=[]
    for (t,f),(te,lo,hi) in zip(raw["flux"],raw["flux_error"],strict=True):
        check(te==t and ts[t]>=4 and t not in ul,"flux/error/TS alignment")
        if f>0 and conv[t]==0 and hi>lo:
            obs.append((51910+t/86400,log(f),(hi-lo)/(2*f),1))
    limits=[(51910+t/86400,log(f*.5),log(2),0) for t,f in ul.items()]
    return sorted(obs+limits if half else obs),obs+limits

def fractions(allbins,cut):
    sides=[[d for t,_,_,d in allbins if (t>=cut)==post] for post in (False,True)]
    return [sum(z)/max(1,len(z)) for z in sides]

def pairs(obs,cut):
    n=sum(t-15<cut for t,*_ in obs)
    check(n>2 and len(obs)-n>2,"empty segment")
    return n

def controls():
    print("== Analytical and mutation controls ==")
    m=Mix([1.,1.])
    close(m.bayes,.95,"uniform")
    close(Mix([3.]).bayes,(sqrt(8.6)-1)/2,"linear likelihood")
    close(Mix([2.,.5]).cdf(.5),.5,"symmetric likelihood")
    ps=[.03,.031,.8]
    for a,b in zip(bh(ps),[.0465,.0465,.8]): close(a,b,"BH step-up")
    rejected("stop BH at first failure",lambda:check(sum(x<=.05 for x in bh(ps))==0,"must reject two"))
    rejected("shift first p",lambda:check(stats([.00001]+CP[1:])[1]==0,"spurious BH discovery"))
    rejected("drop one claim", lambda:check(len(CP[1:])==38,"family size"))
    rejected("invert likelihood ratios",lambda:close(Mix([1/x for x in CR]).mle,0,"MLE"))
    rejected("full endpoint weights in CDF",lambda:close(m.audit_grid()[2],.95,"flat density quantile",1e-6))
    t=[(d,0,1,1) for d in (20,40,70,100,115,150,180)]
    check(pairs(t,100)==4,"exact start included")
    rejected("split on bin midpoint",lambda:check(sum(d<100 for d,*_ in t)==pairs(t,100),"straddler"))
    fake=dict(ts=[[1,6]],fit_convergence=[[1,0]],flux=[[1,4]],flux_error=[[1,3,5]],flux_upper_limits=[])
    close(clean(fake)[0][0][2],.25,"log error")
    rejected("shift error time",lambda:clean(dict(fake,flux_error=[[2,3,5]])))
    rejected("keep subthreshold detection",lambda:clean(dict(fake,ts=[[1,3]])))

def default():
    print("== Derived rank and density checks, rounded inputs ==")
    summary("claims",CP,CW,CR,CH,dict(T1=2,T2win=1,full=(.1295,.2325),half=(.539,.6165),U=.23630172))
    summary("bright",BP,BW,BR,BH,dict(T1=3,T2win=7,full=(.179,.267),half=(.859,.844),U=.26976389))
    controls()


# Independent time-domain calculation. The midpoint phase at lag l is exactly
# 2*pi*(2j+1)*l/12175. Fold frequencies by residue and cosine symmetry.
# Unlike the submission we whiten all columns using one full Cholesky.
def make_kernel():
    q=12175
    tab=[[cos(2*pi*((j*l)%q)/q) for j in range(q//2+1)] for l in range(223)]
    terms=[]
    for j in range(2*q):
        f=(2*j+1)/1000
        b=(2*j+1)%q
        x=pi*(2*j+1)/q
        terms.append((min(b,q-b), f, (sin(x)/x)**2/250))
    def kernel(theta):
        a,b,g,_=theta
        masses=[0.]*(q//2+1)
        freq=exp(b)
        for i,f,w in terms:
            masses[i]+=w/(1+(f/freq)**g)
        return [exp(a)*math.sumprod(v,masses) for v in tab]
    return kernel

def cholesky(lags, errors, cov, jitter):
    lower=[]
    for i,k in enumerate(lags):
        a=[]
        for j,v in enumerate(lower):
            a.append((4+cov[k-lags[j]]-math.sumprod(a,v[:-1]))/v[-1])
        a.append(sqrt(4+cov[0]+errors[i]**2+jitter**2-math.sumprod(a,a)))
        lower.append(a)
    return lower

def whiten(L,seq):
    z=[]
    for a,x in zip(L,seq,strict=True):
        z.append((x-math.sumprod(a[:-1],z))/a[-1])
    return z

def fit2(x,y,z):
    dot=math.sumprod
    a,b,d=dot(x,x),dot(x,y),dot(y,y)
    s,t=dot(x,z),dot(y,z)
    det=a*d-b*b
    u,v=(s*d-t*b)/det,(t*a-s*b)/det
    return u,v,s*u+t*v

def center(x):
    mu=fsum(x)/len(x)
    return [z-mu for z in x]

def compare_series(x,y,label):
    check(len(x)==len(y),label+" dimension")
    for a,b in zip(x,y):
        close(a,b,label)

def audit_fit(row,obs,cut,kernel,pop=False,strict=False):
    if strict:
        # Diagnostic only. Freeze the stored kernel, drop straddlers, rebuild
        # the template and (for population) repeat the full period search.
        obs=[x for x in obs if x[0]+15<=cut or x[0]-15>=cut]
    n=pairs(obs,cut)
    t,y,s,_=zip(*obs)
    if not strict:
        check((n,len(t)-n)==(row["n_pre"],row["n_post"]),"split")
    close((t[-1]-cut)/365.25,row["T_post_yr"],"baseline")
    yc=[v-fsum(y[:n])/n for v in y]
    k=[round((v-54698)/30) for v in t]
    check(sorted(set(k))==k and all(abs(54698+30*i-v)<.0001 for i,v in zip(k,t)),"cadence")
    theta=row["theta_map"]
    check(-12<=theta[0]<=6 and log(.02)<=theta[1]<=log(365.25/60)
          and .3<=theta[2]<=3.5 and log(.001)<=theta[3]<=log(2),"MAP prior")
    L=cholesky(k,s,kernel(theta),exp(theta[-1]))
    z=whiten(L,yc)
    post=z[n:]
    dot=math.sumprod
    def waves(p,length):
        w=[(v-54682)*(2*pi/(365.25*p)) for v in t[:length]]
        return list(map(cos,w)),list(map(sin,w))
    def pre_power(p):
        x,y=waves(p,n)
        return fit2(whiten(L[:n],x),whiten(L[:n],y),z[:n])[2]
    if pop:
        p=row["P_star"]
        sp=row["sigP"]
        close(sp,p*p*365.25/(2*(cut-54682)),"search width")
        best,period=max((pre_power(q),q) for q in (4.5**(i/299) for i in range(300)))
        if strict:
            p=period
        else:
            close(best,row["q_pre_max"],"peak")
            close(period,p,"best pre period")
    else:
        p,sp=row["P_yr"],row["sigP_yr"]
        close(row["sigP_alt"],max(sp,p*p*365.25/(2*(cut-54682))),"wider width")
    def basis(q):
        return [whiten(L,x)[n:] for x in waves(q,len(t))]
    a,b=waves(p,n)
    u,v,_=fit2(center(a),center(b),center(yc[:n]))
    X,Y=basis(p)
    h=[u*x+v*y for x,y in zip(X,Y)]
    info=dot(h,h)
    beta=dot(h,post)/info
    se=1/sqrt(info)
    if strict:
        return p,beta/se
    u2,v2,Q=fit2(X,Y,post)
    for name,est in dict(A_pre=math.hypot(u,v),phase_pre=math.atan2(v,u),
                         beta_hat=beta,se_map=se,z0_map=beta/se,
                         chi2n_post=dot(post,post)/len(post),A_post_free=math.hypot(u2,v2),
                         q_P=Q,p_T2_map=exp(-Q/2),z0=-NormalDist().inv_cdf(row["p0"])).items():
        close(row[name],est,name)
    lower=max(.3,p-sp)
    grid=[lower+(p+sp-lower)*i/14 for i in range(15)]+[p]
    close(max(grid,key=lambda w: fit2(*basis(w),post)[2]),row["P_T2win_best"],"T2 maximum")
    for pr in [row['p_T2'],row['p_T2win']]+[m['p1'] for m in row['H1_T2'].values()]:
        check(0<pr<=1,"T2 probability")
        close(pr*12001,round(pr*12001),"T2 MC rank")
    if "_arrays" in row:
        A=row["_arrays"]
        for key,seq in dict(t=t,y=yc,s=s,ia=range(n),ib=range(n,len(t)),ab=[u,v],
                            mhat=[dot(w[:n],z[:n]) for w in L[n:]],
                            sdpred=[sqrt(dot(w[n:],w[n:])) for w in L[n:]]).items():
            compare_series(seq,A[key],key)
    return t[n-1],t[n]

def ratios(rows,key="k1",h="H1"):
    return [r[h][key]["f1"]/r["f0_T2win" if h=="H1_T2" else "f0"] for r in rows]

def audit_group(name,rows,agg):
    close(len(rows),agg["n"],"count")
    for label,field in (("T1","p0"),("T2","p_T2"),("T2win","p_T2win")):
        ps=[r[field] for r in rows]
        k,b,q,f=stats(ps)
        check(k==agg[label+"_count"]["n_below"] and b==agg[label+"_BH_rejections"],"rejections")
        close(agg[label+"_count"]["binom_p_upper"],bin_tail(len(ps),k,.05),"count tail")
        if label!="T2":
            close(agg[label+"_fisher"]["p"],f,"Fisher")
        if label=="T1":
            close(agg["T1_min_BH_q"],q,"min q")
            close(agg["T1_KS_uniform_p"],ks_uniform(ps),"KS")
        print(f"{name} {label} n={len(ps)} local={k} BH={b} min_q={q:.8f} Fisher={f:.8f}")
    for label,h,key in (("T1","H1","T1_mixture"),("T2win","H1_T2","T2win_mixture_posthoc")):
        if key not in agg:
            continue
        for a in ("k1","k0.5"):
            model=Mix(ratios(rows,a,h))
            model.report(name+" "+label+" "+a,agg[key][a])
            ps=[r[h][a]["p1"] for r in rows]
            vals=agg[label+"_H1_"+a]
            k,b,q,_=stats(ps)
            close(k,vals['n_p1_below_05'],"opposite tail")
            close(b,vals['BH_rejections'],"opposite BH")
            close(vals["mean_power05"],fsum(r[h][a]["power05"] for r in rows)/len(rows),"power")
            if a=="k1":
                print(f"  lower-tail local={k} BH={b} min_q={q:.8f} mean_power={vals['mean_power05']:.6f}")


def audit(root):
    print("== Independent check on extracted snapshot ==")
    def load(file):
        return json.loads((root/file).read_bytes())
    def results(key):
        return load("results/"+key+".json")
    def raw(f,kind):
        index=kind.split('_')[0]
        file=f.replace(' ','_')+'_monthly_'+index+'.json'
        return load("data/lcr_monthly_"+kind+"/"+file)

    for file,digest in [
        ('notes/prereg.json','4a137a85b4fc41484fad38b31a7cc1c1217568ff74d203976452de0828b4cdeb'),
        ('code/prereg_claims.py','1d1ad2f2e854735cce4326900fadcecad16ecbe4f44a135fcb5a70d461861d8f'),
        ('notes/prereg_population.json','2fef12c66582a1b12a34ad3a5fa69b5cd17e8c57e63bd694c54653e27ad03c64'),
        ('data/pylcr_sourcelist/Sources.py.txt','6f2944b3bfa61aac1a4998a221a08264bff1872a9a3a1c19eb084fae577b50b2')]:
        check(sha256((root/file).read_bytes()).hexdigest()==digest,file)
        print("digest match",file,digest)
    plan=load("notes/prereg.json")
    ids=plan["primary_ids"]
    claims={c["id"]:c for c in plan["claims"]}
    lookup={c["source"]:c["fgl4"] for c in claims.values()}
    check(len(ids)==38==len(set(ids)) and len(lookup)==36 and len(claims)==43,"membership")
    check(set(claims)-set(ids)==set(plan["replaced_in_primary"]),"replacement list")
    print("primary claims per repeated source",[(k,v) for k,v in Counter(claims[i]['source'] for i in ids).items() if v>1])
    kernel=make_kernel()
    # Validate normalization against an integrated Lorentzian with analytic bin averaging.
    x=2*pi*.25*30/365.25
    lor=kernel([0.,log(.25),2.,-3.])
    c0=2*pi*.25*(x-1+exp(-x))/(x*x)
    print(f"alpha=2, A=1, fb=.25  lag0={lor[0]:.9f} analytic={c0:.9f}")
    close(lor[0],c0,"bin averaging",.0001)
    for k in (1,12,60):
        close(lor[k],pi*.25*exp(-(k-1)*x)*((1-exp(-x))/x)**2,"lag",.0001)
    a=results("results")
    table={r["id"]:r for r in a["claims"]}
    full=results("claims_primary")
    primary={r["id"]:r for r in full}
    main=[primary[i] for i in ids]
    compare_series(sorted(r["p0"] for r in main),CP,"derived T1")
    compare_series(sorted(r["p_T2win"] for r in main),CW,"derived T2")
    compare_series(sorted(ratios(main)),CR,"derived density")
    compare_series(sorted(ratios(main,"k0.5")),CH,"derived half")
    for i,q in zip(ids,bh([r["p0"] for r in main])):
        close(table[i]["BH_q_primary"],round(q,4),"table BH")
    catalog={r["Source_Name"]:r for r in load("data/lcr_sourcelist/sourcelist_4FGL.json")}
    for source,f in lookup.items():
        assoc=catalog[f]["ASSOC1"].replace("Mkn","Mrk")
        check(source==assoc or (source,assoc) in {("S5 0716+714","S5 0716+71"),("PKS 1424-418","PKS 1424-41")},"source")
    print("catalog associations checked",len(lookup),"PKS 0521-36 class",catalog[lookup['PKS 0521-36']]['CLASS1'])
    for kind in ("fixed","free","fixed_population"):
        names=lookup.values() if kind!="fixed_population" else load("notes/prereg_population.json")["download"]
        failed=0
        last=Counter()
        for f in names:
            d=raw(f,kind)
            conv=dict(d["fit_convergence"])
            failed+=sum(conv[t]!=0 for t,_ in d["flux"])
            last[round(51910+d["ts"][-1][0]/86400)]+=1
        print(kind,"files",len(names),"nonconverged fluxes",failed,"last MJD",sorted(last.items()))
    overlap=midpoint=0
    strict_z=[]
    for variant in ("primary","free","ulhalf","fullfit","supplementary"):
        rows=results("claims_"+variant)
        allids=[r["id"] for r in rows]
        if variant!="supplementary":
            check(allids==list(claims),"variant list")
        else:
            check(len(rows)==7,"supplementary count")
        for r in rows:
            i=r["id"]
            cut=r["cut_mjd"]
            if i in claims:
                c=claims[i]
                for field in ("source","P_yr","sigP_yr","cut_mjd"):
                    check(c[field]==r[field],"plan "+field)
                if not c["sigP_quoted"]:
                    close(c["sigP_yr"],c["P_yr"]**2*365.25/(2*(cut-54682)),"Fourier width",.0001)
            obs,allbins=clean(raw(lookup[r['source']],"free" if variant=="free" else "fixed"),variant=="ulhalf")
            pre,post=audit_fit(r,obs,cut,kernel)
            check(post-15>=cut,"post leakage")
            compare_series(fractions(allbins,cut),[r["det_frac_pre"],r["det_frac_post"]],"detfrac")
            if variant=="primary" and i in ids:
                overlap+=pre+15>cut
                midpoint+=pre>=cut
                strict_z.append(audit_fit(r,obs,cut,kernel,strict=True)[1])
            if variant in ("primary","supplementary"):
                t=table[i]
                for field in ("p0","p_T2win","p_T2","A_pre"):
                    close(t[field],round(r[field],4),"table "+field)
                compare_series(t["beta_CI95"],[round(r["beta_hat"]+s*1.96*r["se_map"],3) for s in (-1,1)],"CI")
            else:
                close(table[i]["p0_"+variant],round(r["p0"],4),"sensitivity p")
        print("raw/OLS/whitened T1/T2 checks passed",variant,len(rows))
        if variant=="supplementary":
            print("supplementary",[(r["id"],round(r["p0"],6),round(r["T_post_yr"]/r["P_yr"],2)) for r in rows])
        else:
            by={r["id"]:r for r in rows}
            key="aggregate_primary"+("" if variant=="primary" else "_sens_"+variant)
            audit_group(variant,[by[i] for i in ids],a[key])
    print("training contains a straddling detection",overlap,"of 38, center at/after cut",midpoint)
    map_comparison(main,strict_z,"claims")
    check((overlap,midpoint)==(33,26),"cut diagnostics")
    pg=primary["A15_PG1553"]
    print("per claim: id / period / cut / last train end / first test start / nA / nB / p0 / window p")
    for r in main:
        times=r["_arrays"]["t"]
        n=r["n_pre"]
        print(r["id"],r["P_yr"],r["cut_mjd"],round(times[n-1]+15,5),round(times[n]-15,5),
              n,r["n_post"],round(r["p0"],7),round(r["p_T2win"],7))
    print("PG T1 p, beta, se, E[beta|H1], n_post",pg["p0"],pg["beta_hat"],pg["se_map"],pg["H1"]["k1"]["E_beta"],pg["n_post"])
    print("GB6 fixed/free",main[0]["p0"],table[main[0]["id"]]["p0_free"])
    print("low quality / short",sum(r["lowquality_flag"] for r in main),sum(r["underpowered_flag"] for r in main))
    print("lower-tail T2 BH",[(r["id"],r["H1_T2"]["k1"]["p1"],q) for r,q in zip(main,bh([r["H1_T2"]["k1"]["p1"] for r in main])) if q<=.05])
    rejected("perturb PG beta",lambda:audit_fit(dict(pg,beta_hat=pg["beta_hat"]+.01),
             clean(raw(lookup[pg['source']],"fixed"))[0],pg["cut_mjd"],kernel))
    audit_group("P20",[r for r in full if r["id"].startswith("P20_")],a["aggregate_penil2020_24"])
    for k in ("k1","k0.5"):
        Mix(ratios(main,k,"H1_sigPalt")).report("wider "+k,a["aggregate_primary_sens_sigPalt"][k])
    for first in (True,False):
        keep={}
        for r in sorted(main,key=lambda r:r['cut_mjd'],reverse=first):
            keep[r["source"]]=r
        Mix(ratios(keep.values())).report("one/source, "+("earliest" if first else "latest")+" cut")
    zz=[r["z0"]/sqrt(max(1.,r["chi2n_post"])) for r in main]
    print("inflated errors T1",stats([NormalDist().cdf(-z) for z in zz]))
    check(max(zz)<NormalDist().inv_cdf(.95),"inflated threshold")
    old=results("claims_primary_run1_unseeded_emcee")
    dif=sorted(abs(r["z0"]-primary[r["id"]]["z0"]) for r in old)
    print("unseeded comparison max/median dz",dif[-1],dif[len(dif)//2])
    print("MAP slope >3.49",sum(r["theta_map"][2]>3.49 for r in full),"of 43")
    print("slope median range",min(r["theta_q"][1][2] for r in full),max(r["theta_q"][1][2] for r in full))
    for rs in (main,full):
        chi=[r["chi2n_post"] for r in rs]
        print("chi2/n",len(rs),fsum(chi)/len(rs),min(chi),max(chi))
    nc=[]
    for r in full:
        check(len(r["nc_p0"])==len(r["nc_periods"])==20,"control count")
        for p,u in zip(r["nc_periods"],r["nc_p0"]):
            check(.75<=p<=4.5 and abs(p/r["P_yr"]-1)>.2 and 0<=u<=1,"random period")
            nc.append((p,u))
    for lo,hi in ((.75,4.5),(.75,1.),(1.,1.3),(1.3,2),(2,3),(3,4.5)):
        group=[u for p,u in nc if lo<=p<hi]
        k,n=sum(u<.05 for u in group),len(group)
        ci=interval(k,n)
        print(f"NC {lo}-{hi} {k}/{n} nominal CI {ci[0]:.7f}..{ci[1]:.7f}")
        if n==860:
            print("nominal KS",ks_uniform(group),"submitted",a["negative_control_random_periods"]["KS_p"])
            close(ks_uniform(group),a["negative_control_random_periods"]["KS_p"],"NC KS",.0001)
            check((k,sum(u<.01 for u in group))==(37,8),"random control")
            compare_series(ci,a["negative_control_random_periods"]["frac_below_05_CI95"],"NC CI")
        else:
            band=a["negative_control_by_period_band"][f"{lo}-{hi}yr"]
            close(band["frac_below_05"],k/n,"band")
            compare_series(ci,band["CI95"],"band CI")
    sims=results("validation_sims")
    check(len(sims)==550,"simulation count")
    for mode,target in (("null_gauss",10),("null_qmap",10),("h1",35)):
        for cid in sorted(set(x["id"] for x in sims))+["ALL"]:
            group=[r for r in sims if r["mode"]==mode and (r["id"]==cid or cid=="ALL")]
            n=len(group)
            k,w,p1=[sum(r[x]<.05 for r in group) for x in ("p0","p_T2win","p1")]
            v=a["validation_sims"][mode+"|"+cid]
            check(n==v["n"]==(30 if mode=="h1" else 40)*(5 if cid=="ALL" else 1),"sims")
            close(ks_uniform([r["p0"] for r in group]),v["KS_p0"],"simulation KS",.0001)
            compare_series([k/n,w/n,p1/n],[v[key] for key in ("frac_p0_below_05","frac_pT2win_below_05","frac_p1_below_05")],"simulation fractions")
            compare_series(interval(k,n),v["CI95"],"simulation CI")
            if cid=="ALL":
                check(k==target,"sim threshold")
                print(mode,"n",n,"T1 / T2win / p1",k,w,p1,"T1 CI",interval(k,n))
    population(root,load,raw,results,catalog,lookup,a,kernel)


def map_comparison(rows,strict_z,label):
    original=[r["z0_map"] for r in rows]
    for k,z in (("as coded",original),("drop straddlers",strict_z)):
        s=stats([NormalDist().cdf(-v) for v in z])
        print(label,"frozen MAP only",k,"local, BH, min q",s[:3])
    print("max abs change in MAP z",max(abs(x-y) for x,y in zip(original,strict_z)))

def population(root,load,raw,results,catalog,lookup,a,kernel):
    plan=load("notes/prereg_population.json")
    cut=plan["plan"]["cut_mjd"]
    check(cut==58057,"population cutoff")
    names=re.findall(r"'(4FGL J[\d.+-]+)'",(root/"data/pylcr_sourcelist/Sources.py.txt").read_text())
    check(len(set(names))==len(names)==1518 and len(catalog)==5788,"catalog size")
    sel=[f for f in names if catalog[f]["CLASS1"].strip().lower() in {"bcu","fsrq","bll"}
         and float(catalog[f]["Signif_Avg"] or 0)>=40]
    pop=results("population")
    check(sel==plan["download"]==[r["fgl"] for r in pop] and len(sel)==274,"population IDs")
    bright=[]
    align=[]
    straddle=0
    strict_z=[]
    moves=[]
    for r in pop:
        f=r["fgl"]
        obs,allbins=clean(raw(f,"fixed_population"))
        bytime=fractions(allbins,cut)
        bystart=fractions(allbins,cut+15)
        compare_series(bytime,[r["det_pre"],r["det_post"]],"pop fractions")
        check(r["status"]==("ok" if min(bytime)>=.9 else "excluded_detfrac"),"selection")
        if (min(bytime)>=.9)!=(min(bystart)>=.9):
            print("selection changes",f,bytime,bystart)
        if min(bystart)>=.9:
            align.append(r)
        if r["status"]=="ok":
            bright.append(r)
            pre,post=audit_fit(r,obs,cut,kernel,True)
            straddle+=pre+15>cut
            period,z=audit_fit(r,obs,cut,kernel,True,strict=True)
            moves.append(abs(period/r["P_star"]-1))
            strict_z.append(z)
    check((len(bright),len(align))==(80,78),"selection sizes")
    print("verified all 300-point searches",len(bright),"train with straddler",straddle,
          "overlap with claims",len({r["fgl"] for r in bright}&set(lookup.values())))
    map_comparison(bright,strict_z,"bright")
    print("drop straddlers frozen MAP changes grid index",sum(x>1e-6 for x in moves),
          "period changes >20%",sum(x>.2 for x in moves))
    print("grid lower edge",sum(r["P_star"]==1 for r in bright),
          "rounded to 1.0",sum(round(r["P_star"],1)==1 for r in bright),
          "MAP slope >3.49",sum(r["theta_map"][2]>3.49 for r in bright))
    compare_series(sorted(r["p0"] for r in bright),BP,"bright p")
    compare_series(sorted(r["p_T2win"] for r in bright),BW,"bright T2")
    compare_series(sorted(ratios(bright)),BR,"bright ratios")
    compare_series(sorted(ratios(bright,"k0.5")),BH,"bright half")
    audit_group("bright",bright,a["population"])
    print("eligibility by start T1",stats([r["p0"] for r in align]))
    Mix(ratios(align)).report("eligibility by start k1")
    rejected("claim identical populations",lambda:check(len(align)==80,"found 78 using fit cut"))
    rejected("tamper with bright period",lambda:audit_fit(dict(bright[0],P_star=2.45,sigP=2.45**2*365.25/(2*(cut-54682))),
             clean(raw(bright[0]["fgl"],"fixed_population"))[0],cut,kernel,True))

if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--pinned-dir",type=Path,help="extracted commit root (read-only)")
    args=cli.parse_args()
    default()
    if args.pinned_dir:
        audit(args.pinned_dir)
    print("PASS: numerical audit reproduced discrepancies and rejected all tested mutations.")


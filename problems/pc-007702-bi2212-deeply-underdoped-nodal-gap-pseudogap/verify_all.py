#!/usr/bin/env python3
"""PC-007702. Verify numerical claims without files, network or third-party modules."""
from fractions import Fraction as F
from itertools import product
from math import isqrt
from hashlib import sha256

# PDF page 38 in arXiv:1209.6514v1, object 635. Every coordinate is in
# hundredths of a content-stream unit (before the initial 0.1 page transform).
# S8: trace order. S7: negative-energy half from the centre out, no legend.
DATA = """
B42
292653,280340 285516,271759 277418,264276 268563,253021 259300,245609 249896,233948 240288,233399
230548,222968 220182,222968 209959,222968 203920,222968 214352,222968 224641,222968 234797,222968
245025,236347 254908,240119 264994,251857 274261,264073 282980,275125 291215,285962
A41
287097,278073 279202,273955 270555,264276 262117,261602 252300,253641 242555,247190 232123,241151
222719,237857 212288,238543 201856,235524 211810,236210 221895,235046 232123,239779 242627,243281
252641,249936 262117,258786 271378,273406
B53
416336,281230 408721,273543 400964,273132 391773,256387 382231,229281 372898,226190 363356,222968
353616,222968 343460,222968 333231,222968 330348,222968 340714,222968 351003,222968 361303,222968
371388,222968 381133,241014 390675,251648 400074,263936 408446,273132 416479,290629
A53
412839,289256 404532,275602 397395,271281 388205,261125 378800,249936 369329,247328 359584,240739
349499,237242 338376,232707 328564,227766 334807,233877 345172,236002 355264,235249 365552,244308
374682,242249 385734,260575 395068,269838
S25
321210,614260 321020,614630 320770,613820 320580,614445 320330,613880 320145,614195 319960,614510
319710,615195 319520,615320 319270,615380 319080,615570 318830,616070 318645,616195 318395,617010
318210,617445 317960,617260 317770,618320 317580,618570 317330,619070 317145,618880 316895,619070
316710,619260 316460,620010 316270,620445 316020,621195 315830,621880 315580,622570 315395,621945
315210,621880 314960,621880 314770,622260 314520,622130 314330,622380 314080,622630 313895,623510
313645,624070 313460,624630 313210,624320 313020,625445 312830,625130 312580,626010 312395,626260
312145,626195 311960,626630 311710,627195 311520,628010 311270,628445 311080,629010 310830,628880
310645,629260 310460,628630 310210,629195 310020,629820 309770,631010 309580,632320 309330,633010
309145,632570 308895,632945 308710,633070 308520,633880 308270,634510 308080,634445 307830,634630
307645,635760 307395,636130 307210,636570 306960,637130 306770,637320 306520,637010 306330,637630
306145,638820 305895,639130 305710,640070 305460,639695 305270,640695 305020,640070 304830,640070
304580,640760 304395,642320 304145,642195 303959,642760 303770,641445 303520,642260 303330,642880
303080,642880 302895,643570 302645,644320 302459,645010 302209,646195 302020,647260 301770,647760
301580,647320 301395,646510 301145,646445 300959,647695 300709,648130 300520,648445 300270,649260
300080,650130 299830,650570 299645,651195 299395,651130 299209,651570 299020,651130 298770,651760
298580,651445 298330,651760 298145,652259 297895,652070 297709,652945 297459,653880 297270,655195
297020,654195 296830,653509 296645,653195 296395,654009 296209,655570 295959,655945 295770,656259
295520,656259 295330,655130 295080,655759 294895,656130 294645,656195 294459,656945 294270,657445
294020,658130 293830,657630 293580,658130 293395,657820 293145,658380 292959,657759 292709,657759
292520,658570 292270,659630 292080,659759 291895,660445 291645,661695 291459,662130 291209,662195
291020,661945 290770,661259 290580,661820 290330,663130 290145,662945 289895,663880 289709,663759
289520,664259 289270,663759 289080,663509 288830,663259 288645,663380 288395,663070 288209,664009
287959,664945 287770,665509 287520,665130 287330,665380 287145,665570 286895,667320 286709,667945
286459,667380 286270,667195 286020,666570 285830,665820 285580,666009 285395,666820 285209,666759
284959,667070 284770,667380 284520,667630 284330,669009 284080,669320 283895,670070 283645,668759
283459,669009 283209,668445 283020,668259 282830,668070 282580,669130 282395,669380 282145,670570
281959,670630 281709,670945 281520,670695 281270,671380 281080,671945 280830,672630 280645,672260
280459,672260 280209,672380 280020,672630 279770,672945 279580,673380 279330,673130 279145,672695
278895,673070 278709,673260 278459,673010 278270,674070 278080,674070 277830,674630 277645,675130
277395,675195 277209,674010 276959,674320 276770,674195 276520,674630 276330,673630 276080,674760
275895,674445 275709,675260 275459,676630 275270,677130 275020,677820 274830,677760 274580,677070
274395,677070 274145,678130 273959,677630 273709,677260 273520,677630 273330,676320 273080,676260
272895,677510 272645,678570 272459,678695 272209,678945 272020,678510 271770,678510 271580,679195
271330,680445 271145,679510 270959,679820 270709,679195 270520,679380 270270,679570 270080,679630
269830,678570 269645,679195 269395,680445 269209,681070 268959,681510 268770,681130 268580,682510
268330,682510
S30
321210,643445 321020,643510 320770,643510 320580,643010 320330,643380 320145,643760 319960,644010
319710,644320 319520,644510 319270,644195 319080,644695 318830,645380 318645,645570 318395,645510
318210,645820 318020,646510 317770,647380 317580,647630 317330,647630 317145,648195 316895,648570
316710,648380 316460,648070 316270,648010 316020,648510 315830,649630 315645,649880 315395,650510
315210,651130 314960,651880 314770,652130 314520,651880 314330,652259 314080,652570 313895,652945
313645,653130 313460,653320 313270,653570 313020,654320 312830,654695 312580,654759 312395,654570
312145,654320 311960,654759 311710,655820 311520,656509 311330,656509 311080,656945 310895,657759
310645,658630 310460,659195 310210,659130 310020,659070 309770,659195 309580,660070 309330,660380
309145,661009 308960,661880 308710,661880 308520,662445 308270,663009 308080,663259 307830,663259
307645,663630 307395,663945 307210,664445 306960,664630 306770,664509 306580,664630 306330,665009
306145,665570 305895,666320 305710,667195 305460,668070 305270,668695 305020,668195 304830,668070
304645,668259 304395,668320 304209,668380 303959,668759 303770,668880 303520,669760 303330,670820
303080,671260 302895,672070 302645,671570 302459,671260 302270,671630 302020,672320 301830,672760
301580,672945 301395,673010 301145,673695 300959,674760 300709,674820 300520,675130 300270,675130
300080,674695 299895,674260 299645,674695 299459,674880 299209,675320 299020,675510 298770,677010
298580,677380 298330,677260 298145,677260 297959,677445 297709,677945 297520,678380 297270,678070
297080,677945 296830,677945 296645,677760 296395,678070 296209,678510 295959,679070 295770,679695
295580,679760 295330,679945 295145,680195 294895,680445 294709,680695 294459,681130 294270,681445
294020,681820 293830,681820 293580,681820 293395,681695 293209,681880 292959,682630 292770,682760
292520,682130 292330,681820 292080,682260 291895,682945 291645,682945 291459,682510 291270,682445
291020,683130 290830,683760 290580,684445 290395,684130 290145,684130 289959,684010 289709,684010
289520,684380 289270,685260 289080,685260 288895,685760 288645,686320 288459,686445 288209,686695
288020,686880 287770,686695 287580,686570 287330,686260 287145,686070 286959,686260 286709,686880
286520,686380 286270,686630 286080,687695 285830,688195 285645,688945 285395,688695 285209,689010
284959,689570 284770,689445 284580,689380 284330,689195 284145,688820 283895,689010 283709,689510
283459,689820 283270,690130 283020,690380 282830,690945 282580,690695 282395,690760 282209,691130
281959,690630 281770,690260 281520,690510 281330,690510 281080,690820 280895,691195 280645,691820
280459,691760 280270,692320 280020,692760 279830,692320 279580,692445 279395,692880 279145,693510
278959,693570 278709,693380 278520,693195 278270,693880 278080,693880 277895,693630 277645,693130
277459,692695 277209,693070 277020,693630 276770,693510 276580,693880 276330,694195 276145,694070
275895,694010 275709,693695 275520,693630 275270,694320 275080,695070 274830,695320 274645,695130
274395,695760 274209,695880 273959,696130 273770,696195 273580,696320 273330,696130 273145,696570
272895,696195 272709,696070 272459,696010 272270,696195 272020,696010 271830,696195 271580,697130
271395,697070 271209,696630 270959,696630 270770,696760 270520,696695 270330,696945 270080,697260
269895,697320 269645,697945 269459,698070 269209,698695 269020,698880 268830,699070 268580,698630
268395,698570 268145,698880 267959,699010 267709,699320 267520,699570
S40
321210,657445 321020,658130 320770,658195 320580,658380 320330,658509 320145,658445 319960,658630
319710,659445 319520,660130 319270,660509 319080,660820 318830,660195 318645,660509 318395,661630
318210,662820 317960,663130 317770,662945 317520,663195 317330,663380 317145,664070 316895,664320
316710,664945 316460,665259 316270,665259 316020,665820 315830,666820 315580,667759 315395,668695
315145,668880 314960,669320 314770,670260 314520,671010 314330,672070 314080,673695 313895,674630
313645,675070 313460,676130 313210,677380 313020,679010 312770,680445 312580,680760 312330,681820
312145,682070 311960,683070 311710,684445 311520,684130 311270,684510 311080,684880 310830,685445
310645,687010 310395,687820 310210,687760 309960,687510 309770,688445 309580,689630 309330,690445
309145,691320 308895,692130 308710,693010 308460,692820 308270,692880 308020,693070 307830,692945
307580,692945 307395,693070 307145,694130 306960,695195 306770,695945 306520,696070 306330,695945
306080,696445 305895,696070 305645,695445 305460,694760 305210,695010 305020,695820 304770,696010
304580,696570 304395,697070 304145,697260 303959,696880 303709,696760 303520,696570 303270,697130
303080,697130 302830,697630 302645,698070 302395,697070 302209,696820 301959,697320 301770,698570
301580,700260 301330,700380 301145,700070 300895,698945 300709,698760 300459,698510 300270,698010
300020,697445 299830,697570 299580,698320 299395,698945 299209,699760 298959,699820 298770,699570
298520,699010 298330,699320 298080,700010 297895,700570 297645,700880 297459,700380 297209,699760
297020,700630 296830,701260 296580,702010 296395,702130 296145,702260 295959,701380 295709,701320
295520,702820 295270,704070 295080,704195 294830,703130 294645,703195 294395,703695 294209,703130
294020,703260 293770,704760 293580,704820 293330,704260 293145,703760 292895,704510 292709,705570
292459,705070 292270,704945 292020,704820 291830,704695 291645,704760 291395,705380 291209,705820
290959,706445 290770,706260 290520,706195 290330,706445 290080,706445 289895,706880 289645,707445
289459,707380 289209,707130 289020,707760 288830,707880 288580,707630 288395,707880 288145,707320
287959,707070 287709,708010 287520,708380 287270,709260 287080,709820 286830,710070 286645,709945
286459,709510 286209,709880 286020,710070 285770,709570 285580,708880 285330,709760 285145,711130
284895,711760 284709,711380 284459,711070 284270,710820 284020,711445 283830,711945 283645,712195
283395,711820 283209,711195 282959,710510 282770,710630 282520,710445 282330,711570 282080,712820
281895,712380 281645,711945 281459,711380 281270,711195 281020,711195 280830,712260 280580,712070
280395,712195 280145,712380 279959,713195 279709,713195 279520,713695 279270,714195 279080,714570
278830,714760 278645,714380 278459,713195 278209,713070 278020,713320 277770,713195 277580,713570
277330,713260 277145,712880 276895,712945 276709,713510 276459,713320 276270,714070 276080,715260
275830,714820 275645,714820 275395,714630 275209,714880 274959,714010 274770,714130 274520,714510
274330,714760 274080,715630 273895,715945 273645,715130 273459,715195 273270,715320 273020,715445
272830,715630 272580,715945 272395,716070 272145,716695 271959,716445 271709,716130 271520,717260
271270,717260 271080,717195 270895,716445 270645,715880 270459,715510 270209,715880 270020,716010
269770,716320 269580,716760 269330,716820 269145,716260 268895,716630 268709,716820 268459,716070
268270,714945 268080,715195 267830,715880 267645,716760
"""

HASH = "2f0c8d75503a154e03e47a74dab473fa85959a4134e3185f1a8941263962584e"
ZERO = F(0)
ONE = F(1)
TMIN = F(64, 100)
T0 = F(81, 100)
W = F(3)
D_MAX = F(5, 2)


class Bad(Exception):
    pass


def require(ok, why):
    if not ok:
        raise Bad(why)


def decimal(x, digits=6):
    """Nearest decimal, ties away from zero. All decisions use fractions."""
    x = F(x)
    n = 10**digits
    i = int(abs(x)*n + F(1, 2))
    return ("-" if x < 0 else "") + str(i//n) + "." + str(i % n).zfill(digits)


def root(x):
    """Integer square root gives a closed rational enclosure."""
    x = F(x)
    require(x >= 0, "negative radicand")
    n = 10**16
    r = isqrt(int(x*n*n))
    lo, hi = F(r,n), F(r+1,n)
    require(lo**2 <= x < hi**2, "root bracket")
    return lo, hi


def parse(data):
    require(sha256(data.encode("ascii")).hexdigest() == HASH, "coordinate digest")
    tables = {}
    for line in data.splitlines():
        if not line:
            continue
        if "," not in line:
            key = line
            tables[key] = []
        else:
            tables[key].extend(tuple(map(int, xy.split(","))) for xy in line.split())
    require({k:len(v) for k,v in tables.items()} ==
            dict(A41=17, B42=20, A53=17, B53=20, S25=246, S30=250, S40=249),
            "trace counts")
    return tables


def panel(raw, a="A53", b="B53"):
    x0 = 326572 if a == "A53" else 201582
    rows = {}
    for name in (a,b):
        for i,(x,y) in enumerate(raw[name],1):
            rows[name[0]+str(i)] = (F(3*(x-x0),5*98823), F(30*(y-222968),67732))
    return rows


def order(rows):
    return sorted(rows, key=lambda k:rows[k][0])


def box(y, w=W):
    return max(0,y-w)**2, (y+w)**2


def anchors(rows):
    (n,yn),(m,ym),(r,yr) = (rows[k] for k in ("A10","A6","B15"))
    require(0 < n < m < r and yr == 0, "anchor order")
    return n*n, m*m, yn, ym


def bound(rows, d, target=T0, w=W, censor=0):
    u,v,yn,ym = anchors(rows)
    U = (yn+w)**2
    L = max(0,ym-w)**2 - (w+censor+d)**2
    b = (L-U)/(v-u)
    E = U + b*(target-u)
    return U,L,b,E,E/((target-u)*(target-v))


# G = squared ordinary B gap. Linear interpolation at knots sorted by x^2.
G = (ZERO,)*15 + tuple(map(F, (6,9,9,11,17,30,30,30,150,170,190,215,
                                290,330,360,390,430,460,470,680,760,800)))


def certificate(rows, gvals=G, shift=0, bend=0, omit_correction=False):
    """All four parameter vertices suffice by affinity in (s,lambda)."""
    u,v,yn,ym = anchors(rows)
    keys = order(rows)
    ts = [rows[k][0]**2 for k in keys]
    require(len(ts)==len(gvals)==37 and ts[-1] < F(3,10), "knot coverage")
    require(all(a < b for a,b in zip(ts,ts[1:])), "distinct knots")
    require(gvals[0]==0 and all(a <= b for a,b in zip(gvals,gvals[1:])),
            "B monotonicity")
    for k,g in zip(keys,gvals):
        if k.startswith("B"):
            lo,hi = box(rows[k][1])
            require(lo <= g <= hi, "B box")
    require(gvals[keys.index("A6")]==9 and gvals[keys.index("A10")]==0,
            "ordinary anchor values")
    for d in (ZERO,D_MAX):
        U,L,b,E,c = bound(rows,d,TMIN)
        require(b>0 and E>0 and c>0, "convex slope")
        s = (W+d)**2 - W**2
        for lam in (ZERO,c):
            def D(t):
                return U + b*(t-u) - (lam+bend)*(t-u)*(t-v) + shift
            require(D(u)==U and D(v)==L, "secant contact")
            require(D(TMIN)==E-lam*(TMIN-u)*(TMIN-v), "bend endpoint")
            require(D(0)>0 and D(TMIN)>=0, "positive quadratic on measured range")
            require(b-lam*(2*TMIN-u-v) < 0 or lam==0, "outer crossing")
            for k,t,g in zip(keys,ts,gvals):
                q2 = g + (0 if omit_correction else s*min(1,g/9))
                if k.startswith("A"):
                    lo,hi = box(rows[k][1])
                    require(lo <= q2+D(t) <= hi, "A box")
            # At every t, dQ^2/dt >= dG/dt, including on both sides of G=9.
            last_t = last_g = ZERO
            for t,g in zip(ts+[ONE],list(gvals)+[F(2500)]):
                require(g-last_g+(t-last_t)*(b-lam*(2*t-u-v))>=0,
                        "A monotonicity")
                last_t,last_g = t,g
    # D=U exactly at the constant-channel threshold. Only s is needed.
    U,L,_,_,_ = bound(rows,0)
    s = L-U
    for k,g in zip(keys,gvals):
        if k.startswith("A"):
            lo,hi = box(rows[k][1])
            require(lo <= g+s*min(1,g/9)+U <= hi, "constant threshold witness")
    # Same observed continuum, two extensions. Check derivative at worst end.
    last = ts[-1]
    for d in (ZERO,D_MAX):
        U,L,b,E,_ = bound(rows,d,T0)
        c = E/(T0-last)**2
        require(b-2*c*(T0-last)<0, "late return crossing")
        require((2500-gvals[-1])/(1-last)+b-2*c*(T0-last)>=0, "late return slope")
        require(U+b*(T0-u)-c*(T0-last)**2==0, "late return identity")


def constant_fit(rows, mass2):
    # Exact isotonic feasibility, by the smallest running lower bound.
    g = ZERO
    for x in sorted({x for x,y in rows.values()}):
        top = []
        for key,(t,y) in rows.items():
            if x==t:
                lo, hi = box(y)
                shift = mass2 if key.startswith("A") else 0
                g = max(g, lo-shift)
                top.append(hi-shift)
        require(g<=min(top), "constant fit")


def ordinary_witness(rows, bad=False):
    # Sharp ordinary-only drift and curvature, per 0.01 hole.
    _,_,_,m = anchors(rows)
    a = m-W
    h0,h1 = (100*(p_interval(40)[i]-p_interval(34)[1-i]) for i in (0,1))
    al,ah = root(a)
    bl,bh = root(W)
    kl,kh = al-bh,ah-bl
    require(kl>0 and 0<h0<h1, "ordinary spacing")
    rl,rh = h0*bl/kh,h1*bh/kl
    low,high = 2*(kl/h1)**2,2*(kh/h0)**2
    require(0<rl<rh<1 and F("11.65052")<low<high<F("11.65054"), "curvature")
    anchors_B = [0]+[1]*10+[2]*4+[3]*5+[5]*3+[14]*4+[19]*2+[21]*5+[27]*3
    if bad:
        anchors_B[16] = 2
    require(len(anchors_B)==len(rows), "ordinary count")
    for key,g in zip(order(rows),anchors_B):
        if key.startswith("B") or g>=14:
            lo = hi = F(g)
        elif g>=3:
            lo = hi = a+g-3
        else:
            gl,gh = root(g)
            lo,hi = (gl+kl)**2,(gh+kh)**2
        y = rows[key][1]
        require(y-W<=lo<=hi<=y+W, "ordinary-only box")
    require(5+a-3<14, "ordinary joining order")
    print("ordinary-only sharp drift",decimal(a-W,9))
    print("ordinary-only optimal r",decimal(rl,12),decimal(rh,12))
    print("ordinary-only sharp K",decimal(low,12),decimal(high,12))


def scale_test(rows, w=W, dx=F(6,1000)):
    u,v,yn,ym = anchors(rows)
    xn,xm,xr,xb,xa = [rows[k][0] for k in ("A10","A6","B15","B3","A2")]
    require(all(b-a>2*dx for a,b in zip((xn,xm,xr,xb),(xm,xr,xb,xa))),
            "scale order")
    low = (max(0,ym-w)**2-(yn+w)**2)/w**2
    high = ((rows["A2"][1]+w)/(rows["B3"][1]-w))**2
    require(low>high, "scale exclusion")
    return low,high


def normal_report(raw):
    rows = panel(raw)
    certificate(rows)
    u,v,yn,ym = anchors(rows)
    print("S8 higher panel | 17 A + 20 B | x, gap(meV)")
    for k in ("A10","A6","B15","B3","A2"):
        print(k,*(decimal(a,8) for a in rows[k]))
    print("t near, rim, last",*(decimal(t,9) for t in (u,v,max(x*x for x,y in rows.values()))))
    print("d | U L b E(.81) lambda_zero(.81)   [squared meV]")
    for d in (ZERO,ONE,F(2),D_MAX):
        print(decimal(d,1),*(decimal(a) for a in bound(rows,d)))
    U,L,b,E,c = bound(rows,2)
    require(139<E<140 and 232<c<233 and L-U>9, "principal result")
    print("E(.64), E(.81), E(1) for d=2",
          *(decimal(bound(rows,2,T)[3]) for T in (TMIN,T0,ONE)))
    print("subtraction per lambda",decimal((T0-u)*(T0-v),9))
    print("d=2, lambda=100 at .81",decimal(E-100*(T0-u)*(T0-v)))
    critical2 = (ym-W)**2-U
    dl,dh = root(critical2)
    require(F("2.86604")<dl-W<dh-W<F("2.86606"), "d threshold")
    print("constant-channel d bracket",decimal(dl-W,16),decimal(dh-W,16))
    ordinary_witness(rows)
    print("scale lower, upper at w=3",*(decimal(z) for z in scale_test(rows)))
    print("scale lower, upper at w=3.25",*(decimal(z) for z in scale_test(rows,F("3.25"))))
    # Min w allowing a folded monotone B curve, no A assumptions.
    B = [rows[k][1] for k in order(rows) if k.startswith("B")]
    wmin = max(y-z for i,y in enumerate(B) for z in B[i:])/2
    print("minimum folded B radius",decimal(wmin,8))
    print("w | d=2 rim minus near lower bound | raw secant at .81")
    for w in map(F,("2.6","2.75","3","3.25","3.5","4")):
        a,l,_,e,_ = bound(rows,2,w=w)
        print(decimal(w,2),decimal(l-a),decimal(e))
    for k in ("A10","A6","B15"):
        reduced = dict(rows)
        del reduced[k]
        # Relative to d=0 and a constant squared mass.
        best = max([ZERO]+[box(y)[0]-box(z)[1] for i,(x,y) in reduced.items()
                            for j,(t,z) in reduced.items() if i[0]=="A" and j[0]=="B" and x<=t])
        cap = min(box(y)[1] for i,(x,y) in reduced.items() if i[0]=="A")
        print("delete",k,"constant mass^2 necessary interval endpoints (d=0)",
              decimal(best),decimal(cap))
        if k=="A10":
            constant_fit(reduced,F(52))
        else:
            require(best>cap, "deletion exclusion")
    # Uniform x perturbation. L>U, worst zero-bend extrapolation at smallest
    # u and largest v. Also bound the product factor independently.
    dx = F(6,1000)
    n,m,r = (rows[k][0] for k in ("A10","A6","B15"))
    require(m+dx<r-dx, "registration")
    safe = L+(L-U)*(T0-(m+dx)**2)/((m+dx)**2-(n-dx)**2)
    print("d=2, |dx|<=.006: E lower, lambda cost upper",
          decimal(safe),decimal((T0-(n-dx)**2)*(T0-(m-dx)**2)))
    print("d=2, extra 1 meV at B zeros: raw E",decimal(bound(rows,2,censor=1)[3]))
    constant_fit(panel(raw,"A41","B42"),F(36))
    print("PASS S8 continuum sharpness, identical-data continuations,")
    print("     constant threshold and 41/42 K control (mass^2=36)")
    print("late-return lambda at d=2",decimal(E/(T0-max(x*x for x,y in rows.values()))**2))
    gaplo,gaphi = root(2500+E)
    print("illustration Q=50, d=2, lambda=0: gap increment >=",decimal(gaplo-50,10))
    # Lorentzian weight: eta=20, Gamma1=30, Gamma0=5, Q=50.
    rel = E/((20+30)*(20+5)+2500+E)
    print("illustrative relative suppression floor",decimal(rel,9))


def p_interval(tc):
    lo,hi = root((1-F(tc,96))/F("82.6"))
    return F(".16")-hi,F(".16")-lo


def doping_report():
    ps = {}
    for tc in (25,30,34,40):
        ps[tc] = p_interval(tc)
        print("UD"+str(tc),"p",*(decimal(v,16) for v in ps[tc]))
    h = (ps[40][1]-ps[34][0])*100
    require(F(".438")<h<F(".439"), "doping spacing")
    h_low = (ps[40][0]-ps[34][1])*100
    require(h_low>F(".438") and h_low*(2+h_low)>ONE, "ordinary interpolation")
    # Nonnegative continuation over one percentage point with f'' <= 2.
    print("ordinary K=2, H=1, h=.439: drift cap",decimal(F(".439")*(3+F("1.439"))))
    a,b,c = ps[25],ps[30],ps[40]
    h1,h2,h3 = [(100*(j[0]-i[1]),100*(j[1]-i[0]))
                for i,j in ((a,b),(b,c),(a,c))]
    require(h1[0]>0 and h2[0]>0, "spacing")
    rho = (h2[0]/h1[1], h2[1]/h1[0])
    print("rho",*(decimal(z,13) for z in rho))
    # Allow independent +/-1 K around the three Tc labels, keeping the law.
    p = lambda t,i: p_interval(t)[i]
    small = (p(39,0)-p(31,1))/(p(31,1)-p(24,0))
    large = (p(41,1)-p(29,0))/(p(29,0)-p(26,1))
    require(0 < small < rho[0] < rho[1] < large, "doping stress")
    return rho,h2[1]*h3[1]/2,(small,large)


def moment(trace, center, width):
    lo,hi = max(0,center-width),center+width
    a = trace[lo:hi]
    require(len(a)==hi-lo and hi<=len(trace), "window support")
    # E^2 in squared plot units, vertical ordinate in plot units.
    return (F(sum((321330-x)**2 for x,y in a),10000*len(a)),
            F(sum(y for x,y in a),100*len(a)))


def contrasts(stats):
    (e0,y0),(es,ys),(eh,yh),(er,yr) = stats
    require(e0<es<eh<er, "reference order")
    u,v = (es-e0)/(er-e0),(eh-e0)/(er-e0)
    return ys-y0-u*(yr-y0), yh-y0-v*(yr-y0), u, v


def ratio_range(stats,err):
    a,b,u,v = contrasts(stats)
    require(a>2*err and b>2*err, "normalization sign")
    if err==0:
        return a/b,a/b
    # Numerator and denominator share the central and outer means.
    corners = []
    for i,j in product((-err,err),repeat=2):
        p = a-(1-u)*i-u*j
        q = b-(1-v)*i-v*j
        corners.extend(((p-err)/(q+err),(p+err)/(q-err)))
    return min(corners),max(corners)


def residual(rr,rho):
    (a,b),(c,d),(e,f) = rr
    return (min(e-d-r*(d-a) for r in rho),max(f-c-r*(c-b) for r in rho))


def invariant(stats,quadratic=True):
    rate = F(7,5)
    transformed = []
    for e,y in stats:
        term = e if quadratic else e*e
        transformed.append((e,rate*y-700+F(1,2000)*term))
    a,b,_,_ = contrasts(stats)
    x,y,_,_ = contrasts(transformed)
    require(x==a*rate and y==b*rate, "background projection")


def trace_report(raw,rho,factor,wide):
    traces = [raw[k] for k in ("S25","S30","S40")]
    for trace in traces:
        require(all(abs(F(321330-x,216)-F(2*i+1,2))<F(1,2)
                    for i,(x,_) in enumerate(trace)), "energy grid")
    def means(a,s,h,r,w):
        return [moment(a,x,w) for x in (0,s,h,r)]
    main = [means(a,60,120,210,10) for a in traces]
    print("S7 | 10 K | UD25, UD30, UD40 | projected numerator denominator ratio")
    for m in main:
        invariant(m)
        a,b,_,_ = contrasts(m)
        print(*map(decimal,(a,b,a/b)))
    result = residual([ratio_range(m,0) for m in main],rho)
    require(F(".2555")<result[0]<=result[1]<F(".2556"), "primary trend")
    print("primary residual",decimal(result[0],10))
    print("minimum ordinary max absolute curvature per (.01 hole)^2",
          decimal(result[0]/factor,9))
    print("primary residual at +/-2",*(decimal(q) for q in
                                      residual([ratio_range(m,2) for m in main],rho)))
    print("Tc +/-1 K rho",*(decimal(r) for r in wide))
    for err in (0,2):
        shifted = residual([ratio_range(m,err) for m in main],wide)
        print("Tc +/-1 K main residual, mean error",err,*(decimal(r) for r in shifted))
    grid = list(product((50,55,60,65,70),(110,120,130),(190,210,230),(8,10,12)))
    all_stats = [[means(a,*cfg) for a in traces] for cfg in grid]
    print("mean error | grid min lower, max upper, positive lower count /135")
    for err in (0,1,2,3,4):
        rr = [residual([ratio_range(m,err) for m in stats],rho) for stats in all_stats]
        floor = min(a for a,b in rr)
        count = sum(a>0 for a,b in rr)
        print(err,decimal(floor),decimal(max(b for a,b in rr)),count)
        if err==2:
            require(floor>F(".04") and count==135, "grid robustness")
            print("limiting windows",*grid[min(range(len(grid)),key=lambda i:rr[i][0])])
            print("grid curvature floor at +/-2",decimal(floor/factor))
    return main[0]


def poly(g, widths):
    val = ONE
    for eta in widths:
        val *= g+eta
    return val


def integrate(nu,fn):
    return sum(w*fn(g) for g,w in nu)


def transform(nu, es, a, rate):
    return tuple(a*(e+rate) + integrate(nu, lambda g:poly(g,es)/(g+e)) for e in es)


def recover(y,es):
    levels = [list(y)]
    for k in range(1,5):
        last = levels[-1]
        levels.append([(last[i+1]-last[i])/(es[i+k]-es[i]) for i in range(5-k)])
    m0 = levels[4][0]
    m1 = -levels[3][0]-es[4]*m0
    m2 = levels[2][0]-(es[3]+es[4])*m1-es[3]*es[4]*m0
    require(m0>0 and m2*m0>=m1*m1, "damping variance")
    return m0,m1/m0,m2/m0-(m1/m0)**2,levels[1][0]


def damping_bounds(y,es,left=F(5),right=F(35)):
    m,mean,var,slope = recover(y,es)
    require(left<mean<right and 0<var<=(mean-left)*(right-mean), "damping support")
    max_strength = sum(e*f for i,e in enumerate(es) for f in es[:i])
    endpoints = []
    for x in (left,right):
        z = mean-var/(x-mean)
        p = (mean-z)/(x-z)
        nu = ((x,m*p),(z,m*(1-p)))
        require(left<=z<=right and 0<=p<=1, "two-atom weights")
        require(integrate(nu,lambda g:g)==mean*m and
                integrate(nu,lambda g:(g-mean)**2)==var*m, "two-atom moments")
        a = slope+integrate(nu,lambda g:poly(g,es[2:]))
        require(a>0, "positive scale")
        rate = (y[0]-integrate(nu,lambda g:poly(g,es[1:])))/a-es[0]
        require(rate>=0 and transform(nu,es,a,rate)==y, "spectral reconstruction")
        strength = integrate(nu,lambda g:poly(g,es))/a
        require(0<strength<max_strength, "Hermite sign")
        endpoints.append((strength,a,rate))
    return endpoints


def spectral_report():
    print("Synthetic five-width example | S, inverse intensity scale, linewidth")
    base = tuple(map(F,(10,20,30,40,50)))
    shape = ((F(5),F(1,3)),(F(20),F(2,3)))
    norm = 2500/integrate(shape,lambda g:poly(g,base))
    mu = tuple((g,p*norm*poly(g,base)) for g,p in shape)
    for step in (10,20):
        es = tuple(F(step*i) for i in range(1,6))
        nu = tuple((g,p/poly(g,es)) for g,p in mu)
        y = transform(nu,es,ONE,F(30))
        pair = damping_bounds(y,es)
        require(pair[0]==(2500,1,30), "lower spectral witness")
        if step==10:
            require(recover(y,es)[:3]==(norm,15,50), "moment extraction")
        require([q[0] for q in damping_bounds(tuple(7*v for v in y),es)] ==
                [q[0] for q in pair], "scale invariance")
        require((pair[1][0]-2500>140 if step==10 else 0<pair[1][0]-2500<139),
                "spectral ambiguity scale")
        print("step",step,"Y",*(decimal(v) for v in y))
        for q in pair:
            print(*(decimal(v,9) for v in q))
    return y,es



def negative_controls(raw,stats,y,es):
    rows = panel(raw)
    corrupted = list(G)
    corrupted[17] = F(10)
    def swapped():
        alt = dict(rows)
        alt["A6"],alt["B15"] = alt["B15"],alt["A6"]
        anchors(alt)
    tests = [
        ("ordinary-only drift too small",lambda:ordinary_witness(rows,True),"ordinary-only box"),
        ("incompatible rate support",lambda:damping_bounds(y,es,right=F(19)),"damping support"),
        ("changed coordinate",lambda: parse(DATA.replace(",","0,",1)),"coordinate digest"),
        ("exchanged rim markers",swapped,"anchor order"),
        ("exceeded B zero limit",lambda: certificate(rows,corrupted),"B box"),
        ("shifted contact",lambda: certificate(rows,shift=1),"secant contact"),
        ("wrong return curvature",lambda: certificate(rows,bend=1),"bend endpoint"),
        ("removed ordinary change",lambda: certificate(rows,omit_correction=True),"A box"),
        ("constant high-panel addition",lambda:constant_fit(rows,F(36)),"constant fit"),
        ("excess registration uncertainty",lambda:scale_test(rows,dx=F(".007")),"scale order"),
        ("quartic contamination",lambda:invariant(stats,False),"background projection"),
        ("swapped outer windows",lambda:contrasts([stats[i] for i in (0,1,3,2)]),"reference order"),
        ("unbounded ratio stress",lambda:ratio_range(stats,110),"normalization sign")]
    for name,fn,reason in tests:
        try:
            fn()
        except Bad as exc:
            require(str(exc)==reason, "unexpected failure in "+name+" ("+str(exc)+")")
            print("REJECT",name,"|",reason)
        else:
            raise Bad("mutation survived: "+name)
    print("PASS",len(tests),"negative controls")


if __name__=="__main__":
    print("PC-007702 | Partial Result | deterministic rational verification")
    raw = parse(DATA)
    print("Numerical transcription SHA256",HASH)
    rho,factor,wide = doping_report()
    normal_report(raw)
    stats = trace_report(raw,rho,factor,wide)
    y,es = spectral_report()
    negative_controls(raw,stats,y,es)
    print("PASS conditional bounds and witnesses. No experimental verdict.")


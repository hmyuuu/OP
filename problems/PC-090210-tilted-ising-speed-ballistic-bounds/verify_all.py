#!/usr/bin/env python3
"""Arithmetic checks for energy transport in the tilted-field Ising chain."""
import os
for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"

from fractions import Fraction as F
from itertools import product

UNIT = 2000
A, B = 2800, 1809
CHI = UNIT**2 + A**2 + B**2


def check(ok, message):
    if not ok:
        raise ValueError(message)


def words(r):
    for n in range(1, r + 1):
        for letters in product("IXYZ", repeat=n):
            if letters[0] != "I" and letters[-1] != "I":
                yield "".join(letters)


def actions(w):
    """Return (new left endpoint, word, coefficient) for 2000 i[H,w]."""
    for i, c in enumerate(w):
        head, tail = w[:i], w[i+1:]
        if c in "YZ":
            yield 0, head + ("Z" if c == "Y" else "Y") + tail, (-2 if c == "Y" else 2)*A
        if c in "XY":
            t, f = ("Y", -2) if c == "X" else ("X", 2)
            yield 0, head + t + tail, f*B
            for j in (i-1, i+1):
                if 0 <= j < len(w) and w[j] in "XY":
                    continue
                x = list("I" + w + "I")
                x[i+1] = t
                x[j+1] = "Z" if x[j+1] == "I" else "I"
                s = "".join(x)
                u = s.lstrip("I")
                yield len(s)-len(u)-1, u.rstrip("I"), f*UNIT


def matrix(r):
    """Antisymmetric pairs of reversed words, one coordinate per pair."""
    rows = {"YZ": 0}
    cols, names = [], []
    for w in words(r):
        if w >= w[::-1] or w.count("Y") % 2:
            continue
        d = {}
        for _, v, c in actions(w):
            if v == v[::-1]:
                continue
            if v > v[::-1]:
                v, c = v[::-1], -c
            k = rows.setdefault(v, len(rows))
            d[k] = d.get(k, 0) + c
        cols.append(tuple((k, v) for k, v in d.items() if v))
        names.append(w)
    return names, cols, len(rows)


def trial(cols, n, steps):
    """Fixed-point conjugate gradients. Only the returned vector is used."""
    scale = 10**14
    r = [0]*n
    r[0] = A*scale
    x = [0]*len(cols)
    p = x.copy()
    previous = 1
    for _ in range(steps):
        g = [sum(v*r[i] for i,v in c) for c in cols]
        s = sum(t*t for t in g)
        if not s:
            break
        p = [u+(s*v+previous//2)//previous for u,v in zip(g,p)]
        y = [0]*n
        for c,z in zip(cols,p):
            for i,v in c:
                y[i] += v*z
        d = sum(t*t for t in y)
        if not d:
            break
        x = [u+(s*v+d//2)//d for u,v in zip(x,p)]
        r = [u-(s*v+d//2)//d for u,v in zip(r,y)]
        previous = s
    return x,scale


def current_certificate():
    names, cols, n = matrix(10)
    check((len(cols),n)==(195841,376000), "trial dimensions")
    x,scale = trial(cols,n,145)
    del cols
    # Rebuild the complete residual including both orientations and length 11.
    residual = {"YZ": A*scale, "ZY": -A*scale}
    for w,t in zip(names,x,strict=True):
        for u,z in ((w,t),(w[::-1],-t)):
            for _,v,c in actions(u):
                residual[v] = residual.get(v,0)-c*z
    eps2 = F(sum(z*z for z in residual.values()), CHI*scale**2)
    norm2 = F(2*UNIT**2*sum(z*z for z in x), CHI*scale**2)
    print("range 10, squared normalized residual =",eps2)
    print("range 10, squared normalized trial norm =",norm2)
    check(eps2 == F(5211588990650903451149650119441871,18890601250000000000000000000000000),
          "residual changed")
    check(norm2 == F(6596292418304825623582078239,9445300625000000000000000000),
          "trial norm changed")
    check(eps2<F(69,250) and norm2<F(7,10), "current certificate")
    print("PASS  ballistic second moment < 69/250")


def prefix_forms():
    """Symmetric quadratic forms on the real Gram matrix of stripped tails."""
    prefixes = [f+''.join(w) for n in range(3) for f in "XYZ"
                for w in product("IXYZ", repeat=n)]
    idx = {w: i for i,w in enumerate(prefixes)}
    def entry(form, w, v, t):
        i,j=idx[w],idx[v]
        form[i,j] = form.get((i,j),0) + t
        form[j,i] = form.get((j,i),0) + t

    def drift(form, w, v):
        # dot of (compressed derivative of w) with v, scaled by UNIT
        if w[0] == 'X':
            entry(form, "ZY"+w[1:], v, UNIT)
        if w[0] == 'Y':
            entry(form, "ZX"+w[1:], v, -UNIT)
        if w[:2] == "ZX":
            entry(form, "Y", v, UNIT)
        if w[:2] == "ZY":
            entry(form, "X", v, -UNIT)
        if w == "Z":
            entry(form, "Y", v+"X", UNIT)
            entry(form, "X", v+"Y", -UNIT)

        for k,c in enumerate(w):
            for axis,h in (("X",A), ("Z",B)):
                if c == 'I' or c == axis:
                    continue
                s = "XYZ".replace(c,"").replace(axis,"")
                # input s, output c
                f = h if axis+c in ("XY","YZ","ZX") else -h
                entry(form, w[:k]+s+w[k+1:],v,f)

        def bond(x):
            if sum(t in "XY" for t in x) != 1:
                return None
            return x.translate(str.maketrans("IZXY","ZIYX")), UNIT if 'X' in x else -UNIT
        if len(w)==2 and (p:=bond(w)) and p[0][0] != "I":
            entry(form, p[0],v,p[1])
        for c in "IXYZ":
            if (p:=bond(w[-1]+c)) and (len(w)>1 or p[0][0] != "I"):
                entry(form, w[:-1]+p[0], v+c, p[1])

    n = len(prefixes)
    # V=4 Re<d,c> with q absorbed in the prefixes
    obj = {}
    entry(obj, "ZX", "Y", 2)
    entry(obj, "ZY", "X", -2)
    eqs = []
    for i,w in enumerate(prefixes[:15]):
        for v in prefixes[:i+1]:
            m = {}
            entry(m, w,v,1)
            for c in "IXYZ":
                entry(m, w+c,v+c,-1)
            eqs.append(m)
            if len(w)==2:
                m = {}
                drift(m,w,v)
                drift(m,v,w)
                eqs.append(m)
    return n, obj, eqs


# Scale all derivative forms by 1/UNIT. Entries give speed and
# multipliers for the decimal fixed precision certificate.
SCALE = 10**30
WITNESS = [
    1792658508805769202411834536109, -468955876641077003597125726031,
    -124060114898557820382703232394, -674345659885276779552530482169,
    38424868746228901029012623021, 390170556635334807584488486838,
    -288717020654594367671988103648, -19744459862596217452885481290,
    88005942681597314183032117463, -98414169103067841931778688102,
    9390478515444186844990698633, 44636137918239272657758471293,
    22070838303451561257067531685, 70923711341371815556572428288,
    -166539336745159426231583193027, -24323406265477657057896046200,
    5366908424929759058617789153, -79069185449745141481009357925,
    61960470736267836235727190622, 55359897616792923165378053105,
    50209815256325593579104585048, 14084883119765085948077145961,
    7104919589814407198354778300, 207107389992905609401135719836,
    -214424877350842713227553924063, 57365619786272348997905179097,
    -101313021106731611453919634772, 35285941502291959860215826522,
    57468643675007797408149458560, -2243818558903173776731072651,
    2651278414233768111926526369, 147469974060740988000707298835,
    15116334868823294488764294702, -56544179910915948206112875028,
    17820977385488958601633959073, 121209688780514732101330555310,
    -205241827345996492816550423560, 99985601711566105593837586650,
    -39279676897922953654431709475, -45257249432743720891946892452,
    -7403177652359343359233014304, 54969561532254586671111022042,
    12764539825373475117119712788, 242975476280111039100149635019,
    62376461431977080719920443483, -104685988402964516902711921565,
    -26827341757201258249505812152, -80323264403888035533445465213,
    -28834682983123899787300990891, 27871831190348361583000464482,
    -226379711391008855193640620280, -152546165267643636391637689436,
    -36817446778471625120565981296, 93303002736432724846794668320,
    -69934056065082276662799713318, -12735371437431621733822983418,
    41169641130640231299851611945, 196951162375869272589213523326,
    -31286173027089725137816095340, -18711251187328514554515633788,
    -44357451436821004125487633303, 23397423939257235149942459322,
    8375723996530183653099375904, -219217812553160585812248882315,
    -28789849731288497558814947933, 123281120223246089067063534711,
    -167859222079585180404856234637, -161620656424264870556277691765,
    -9958165924356872581590512496, 231722670537851834836806368440,
    -168056581385933350836436269550, -161983328820424448727619672854,
    99194160139345708172474488004, 57478078008022081515019810709,
    20243814676618109288109232628, 86346093588842153723637827465,
    172249333853175510757932944110, -56486365261465545082437620806,
    -57530421783066314833647425782, 61257070100373498311640159824,
    33673109046764288490043349415, -79140465330622758711215850837,
    39472537454269812253252427114, 52495200510336733381681674371,
    -419621585065339316212956236414, -88464653321338880787379659797,
    39441524849546799793605558595, 20463704354180108007300212597,
    -13087340599464825321100308744, 79008090616888116186904748201,
    120418888800588265712601265066, -87283122667979492297109066187,
    5540749504216181635710946268, -64948564647698289203723798082,
    -15191160498670754969274015068, 143231159032765647334439240011,
    132861624519517395603368270358, -98064568933050482337518625576,
    -31399431814600836439395229024, -114364998370219096074688350224,
    -116976414770702818107852800913, -71209271533564624487876368548,
    -14395356466684280100342086524, 11342137557639379029426115890,
    -442512689794130383922816725484, -235693061941058376841741492097,
    -64187195047400792475218600116, 53830248376076457503702339933,
    -17187473378079006705116768037, -81010443819013567882696036302,
    2766230938280400412530156857, -234125979172004657819416435890,
    20647057817960807072240875641, 108174866168078848609154507284,
    1854962096754652974293975503, 127473936544939358905219300389,
    38940701771761642659507367363, 402032254708795448808053263498,
    65203892763297600217602890115, 95980853426161650156123899893,
    -171725695285822261200811196391, -69480538153223491512414921617,
    -11347290260043815191879474287, 155137790094532840824860215129,
    59487115920332567249399154587, -25221682673352041357669096005,
    -209613485851738285970232002020, -262855153664393480251495206711,
    -89005319653188187916885393221, 170253283948581300220236761328,
    80922814685876148726387878060, -181227930573947069936154368780,
    -78980876103761442042223375851, 156081001119523798165868724345,
    483467066038489828774634916333, 122823063297059392438846359240,
    6639517162079838052089187332, 242237688233197513874177787235,
    68610833021698887940711042159, -75400367708904792191752268001,
    45553674205979796621583932600, -226344759063393072571028527281,
    37551283895303151544145099408, -107409735260321305514603993395,
    -36148091144257085302752277614, -31758489204782474928314255156,
    126903066093023585033189189386, -180111636182322870841302843648,
    138123358931184754702728471051, -312437762245553083160736681578,
    101475350220737813762479475384, 277015607062321469284810997601,
    -39649199215097419905871222643, 1869308051132831008895683922084,
    428670091996285938189833338190, -717796955648313217486525932076,
    -384362123040448145040425127787, -649849396432350494378355939,
    -526911619856305456242151085, 77355243567134027574518617937,
    280268078660752355577872480455, 57916745744642856181233240919,
    47905039156624101504075505196, -34199217225254688522702246498,
    -63919353274161085087340586497, -8328611467070509836285145109,
    23406371691970265460368525916, 283428967327495866798816447075,
    508948444883042632659964332077, 74373410586993533620068334975,
    -54769434805559407476522132334, -35290822081875402119365564356,
    67399532099417810938631755216, -211866546784277951077044952784,
    -78888641339447357032980153210, -655120022109744646109577904679,
    -176394508756746318550619967161, -1859940591155730176315181642461,
    -246176041587263151696846318215, -89034077845269464696575689507,
    -167297838568233466311898220067, 486528147520296843226875105118,
    54603944317400743663855987752, -106836362298294722209088436990,
    -40077415079658331419442925394, 104205669546110848161393586643,
    1199490996706557782660614231, 179122796154339183492108499557,
    303959294469037301924634270874, 315564296337682179318927761512,
    71084912791502867443112154755, -42581361944697100747736784259,
    119897198080456971560971463687, -81431429627013276149001274234,
    22313558903022105435224489652, 317342629201617882157562847169,
    397191969190264886711200441389, -650195214093315037131354473088,
    -248221501537021599989798943460, -514632993894022375430966890042,
    -367957253106586033189545057449, 184784376344922237839861273035,
    90310886858863529945657106461, -756463388934952732855652115617,
    -4990992784695978905817625129, 503702552596728285757232445259,
    152352343925132610831503020692, 207000129252262684669283630143,
    40443249811572732266393420456, -155121563661627165381336410713,
    66781033973657276518421468507, 91869134172903152999449487566,
    97038692061518981738654547107, -51129272188600650036286783040,
    26977042644034193875920732073, 25236956841811962004702885320,
    59211275091169103028271305397, -126499398239086438237908733221,
    453077057270231564660672091616, -133929061867167596289465927357,
    136341239046544911376834145563, -286250662591171994325118395927,
    -116680554539636591411276976764, -462461276807441723508766184893,
    -183651957176043569424456749534, 339436461790580786698130026467,
    167341453543058547055626328047, -225060789447456448373752699972,
    -120196961927870887048296833015, 25154468968359538077857289783,
    -7004658646488071860233773799, 589630181715528008971365968867,
    37073595224842587868536667669, -580972017867494760218263157897,
]


def derivative(k):
    return k >= 7 and k % 2 == 1


def check_pd(matrix):
    """Integer Schur complements with conservative downward rounding."""
    m = [row.copy() for row in matrix]
    n = len(m)
    check(all(m[i][j]==m[j][i] for i in range(n) for j in range(n)), "symmetry")
    for k in range(n):
        p = m[k][k]
        check(p>0, f"pivot {k+1} is not positive")
        for i in range(k+1,n):
            s = m[i][k]
            if s:
                for j in range(k+1,i+1):
                    m[i][j] += (-s*m[j][k])//p
            m[i][i] -= n-k-1


def inverse_trial(matrix):
    """Round a trial inverse to integers. All its tests are exact."""
    from decimal import Decimal as D, localcontext
    with localcontext(prec=60):
        n = len(matrix)
        a = [[D(v) for v in row]+[D(int(i==j)) for j in range(n)]
             for i,row in enumerate(matrix)]
        for k in range(n):
            p = a[k][k]
            z = [b/p for b in a[k]]
            a[k] = z
            for i in range(n):
                if i != k:
                    s = a[i][k]
                    a[i] = [t-s*b for t,b in zip(a[i],z)]
        return [[round((a[i][n+j]+a[j][n+i])*10**60)
                 for j in range(n)] for i in range(n)]


def prefix_certificate():
    n, obj, eqs = prefix_forms()
    speed,*coeff = WITNESS
    check(n==63 and len(eqs)==len(coeff)+1==234, "constraint count")
    check(sum(map(abs,coeff[7::2])) < 12*SCALE, "correction norm")
    check(speed*10**8 < 179265851*SCALE, "speed")
    columns = [{ij:v*(1 if derivative(k) else UNIT) for ij,v in form.items()}
               for k,form in enumerate(eqs[:-1])]
    m = [[speed*UNIT*int(i==j) for i in range(n)] for j in range(n)]
    for form,w in zip([obj]+columns,[-3*UNIT*SCALE]+[3*z for z in coeff],strict=True):
        for (i,j),c in form.items():
            m[i][j] += w*c
    check_pd(m)
    print("PASS  63 x 63 speed certificate, v < 1.79265851 and correction norm < 12")

    # Rigorous lower bound for this finite relaxation only.
    b = [[sum(t*d.get(u,0) for u,t in c.items()) for d in columns] for c in columns]
    check_pd([[10**12*t-10**12*int(i==j) for j,t in enumerate(row)] for i,row in enumerate(b)])
    x = inverse_trial(m)
    tr = sum(x[i][i] for i in range(n))
    check(tr>0, "trace")
    check_pd([[3*10**12*v-tr*int(i==j) for j,v in enumerate(row)]
              for i,row in enumerate(x)])
    def pair(form):
        return sum(x[i][j]*t for (i,j),t in form.items())
    check(9*10**30*sum(pair(c)**2 for c in columns) < tr**2, "projection error")
    check(3*10**9*pair(obj)>1792658480*tr, "dual value")
    print("PASS  optimum of the specified relaxation > 1.79265847")
    bad = [row.copy() for row in m]
    for i in range(n):
        bad[i][i] -= (speed-179*SCALE//100)*UNIT
    try:
        check_pd(bad)
    except ValueError as exc:
        print("PASS  negative control, speed changed to 1.79 rejected:", exc)
    else:
        raise ValueError("accepted invalid speed")


def local_checks():
    """Independent Pauli multiplication and the real-space continuity equation."""
    def action_table(w):
        # Each local product is i^k times another Pauli.
        u = "I"+w+"I"
        for i in range(len(u)-1):
            for axis,c in [("X",A),("Z",B),("ZZ",UNIT)]:
                t = list(u)
                power = 0
                for j,a in enumerate(axis,i):
                    b = u[j]
                    if b=="I":
                        t[j] = a
                    elif b==a:
                        t[j] = "I"
                    else:
                        power += 1 if a+b in ("XY","YZ","ZX") else -1
                        t[j] = "XYZ".replace(a,"").replace(b,"")
                if power%2:
                    s = "".join(t)
                    yield (len(s)-len(s.lstrip("I"))-1,s.strip("I"),
                           -2*c if power%4==1 else 2*c)

    for w in words(5):
        check(sorted(action_table(w))==sorted(actions(w)), "Pauli product on "+w)
    d = {}
    for site,w,t in [(0,"X",A),(0,"Z",B),(-1,"ZZ",UNIT//2),(0,"ZZ",UNIT//2)]:
        for shift,v,z in actions(w):
            key = (site+shift,v)
            d[key] = d.get(key,0)+t*z
    c = A*UNIT
    check({k:v for k,v in d.items() if v} ==
          {(-1,"YZ"):c,(-1,"ZY"):-c,(0,"YZ"):-c,(0,"ZY"):c}, "energy continuity")
    check(F(CHI,UNIT**2)==F(15112481,4000000), "susceptibility")
    print("PASS  Pauli multiplication through length 5, continuity, chi = 15112481/4000000")


def test_prefix_forms():
    """Cross-check every Gram entry against full-word dynamics at four phases."""
    n,obj,eqs = prefix_forms()
    pfx = [f+''.join(w) for n0 in range(3) for f in "XYZ"
           for w in product("IXYZ", repeat=n0)]

    def rotate(t,k):
        x,y=t
        return ((x,y),(-y,x),(-x,-y),(y,-x))[k%4]

    def add(a,key,t,c):
        x,y=a.get(key,(0,0))
        a[key] = (x+c*t[0],y+c*t[1])

    def dot(a,b):
        return sum(x*r+y*s for k,(x,y) in a.items() for r,s in [b.get(k,(0,0))])

    def tails(a,k):
        u = [{} for _ in pfx]
        index = {w:i for i,w in enumerate(pfx)}
        for w,t in a.items():
            for j in (1,2,3):
                v = (w+"II")[:j]
                u[index[v]][w[j:]] = rotate(t,k*j)
        return u

    for k in range(4):
        psi = {w:((i*37+7)%53-26, (i*i*5+2*i)%47-23) for i,w in enumerate(words(5))}
        aps,vel = {},{}
        for w,t in psi.items():
            for shift,v,c in actions(w):
                z=rotate(t,k*shift)
                add(aps,v,z,c)
                add(vel,v,z,-shift*c)
        x=tails(psi,k)
        y=tails(aps,k)
        g=[[dot(u,v) for v in x] for u in x]

        def pair(m):
            return sum(g[i][j]*t for (i,j),t in m.items())

        check(pair(obj)*UNIT==dot(psi,vel),"velocity form")
        check(sum(g[i][i] for i in range(n))==3*dot(psi,psi),"trace")
        forms=iter(eqs)
        for i in range(15):
            for j in range(i+1):
                check(pair(next(forms))==0, "prefix overlap")
                if i>=3:
                    check(pair(next(forms))==dot(y[i],x[j])+dot(x[i],y[j]), "prefix derivative")
    print("PASS  234 prefix relations and velocity vs direct word evolution at 4 phases")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Please run without -O")
    local_checks()
    test_prefix_forms()
    prefix_certificate()
    current_certificate()
    print("PASS  finite certificates only, no assertion of Gaussian diffusion")

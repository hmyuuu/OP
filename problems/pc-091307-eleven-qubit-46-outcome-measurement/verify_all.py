#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy"]
# ///
"""Verifier for proof.md:  the minimum number of outcomes of an optimal measurement of N = 11
identical pure qubits is exactly 48.  In particular 46 outcomes are impossible.

Run:   python3 verify_all.py          (needs numpy; or: uv run verify_all.py)
Single-threaded, a few seconds.  Exit code 0 and last line "ALL CHECKS PASSED" iff every check holds.

Exact parts use Python integers / Fractions.  numpy is used in one place only: the box cover that proves
H3 >= 0 (section 1d), with explicit truncation and rounding allowances, and for float sanity tests.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import copy, itertools, json, math, sys
from fractions import Fraction as F
from math import comb
import numpy as np

COUNT = [0, 0]


def check(name, ok, note=""):
    COUNT[0] += 1
    COUNT[1] += bool(ok)
    print(("PASS  " if ok else "FAIL  ") + name + (f"  [{note}]" if note else ""), flush=True)


# =====================================================================================================
# 0. small exact polynomial toolbox  (dict: exponent tuple -> coefficient)
# =====================================================================================================
def padd(p, q, c=1):
    for k, v in q.items():
        w = p.get(k, 0) + c * v
        if w:
            p[k] = w
        else:
            p.pop(k, None)
    return p


def pmul(p, q):
    r = {}
    for k, v in p.items():
        for l, w in q.items():
            m = tuple(a + b for a, b in zip(k, l))
            r[m] = r.get(m, 0) + v * w
    return {k: v for k, v in r.items() if v}


def legendre(n):
    L = [{0: F(1)}, {1: F(1)}]
    for k in range(1, n):
        p = {}
        for e, v in L[k].items():
            p[e + 1] = p.get(e + 1, 0) + v * F(2 * k + 1, k + 1)
        for e, v in L[k - 1].items():
            p[e] = p.get(e, 0) - v * F(k, k + 1)
        L.append({e: v for e, v in p.items() if v})
    return L


LEG = legendre(32)


def mul1(p, q):
    r = {}
    for a, x in p.items():
        for b, y in q.items():
            r[a + b] = r.get(a + b, 0) + x * y
    return {k: v for k, v in r.items() if v}


def leg3(l, pos):
    return {tuple(e if i == pos else 0 for i in range(3)): v for e, v in LEG[l].items()}


def df(k):
    return 1 if k <= 0 else k * df(k - 2)


def moment(a, b, c):
    """average of x^a y^b z^c over the unit sphere"""
    if a % 2 or b % 2 or c % 2:
        return F(0)
    return F(df(a - 1) * df(b - 1) * df(c - 1), df(a + b + c + 1))


# =====================================================================================================
# 1. antipodal case: exact three-point certificate for L > 23
# =====================================================================================================
CERT = json.loads(r'''
{"shift":44,"E":26,"D":22,"q":11,"eq":[[1,1,1,-722084998524474112],[1,1,3,-484815479898903680],[1,1,5,
556286285298278208],[1,1,7,63272840277813568],[1,1,9,-408082440947468160],[1,1,11,-214770793567133376],[1,1,13,
170623291276395456],[1,1,15,-172127884752992320],[1,1,17,-257695893642703072],[1,1,19,-98495495965231200],[1,1,21,
-15004042047725328],[1,1,23,-791813844100086],[1,1,25,-9133916901278],[2,0,0,157116864552512704],[2,0,2,
449498099120221952],[2,0,4,-159738191369913216],[2,0,6,-287673290689310848],[2,0,8,177389187224950816],[2,0,10,
304800165185681024],[2,0,12,-132910000690708064],[2,0,14,-15073667374816704],[2,0,16,265781854964029600],[2,0,18,
170470552526494144],[2,0,20,39858635994392896],[2,0,22,3553404145779400],[2,0,24,82809366471948],[2,2,0,
384774604520505088],[2,2,2,781483548558061952],[2,2,4,-43899884770315648],[2,2,6,-483043888835588544],[2,2,8,
308786509482366208],[2,2,10,393597767125279488],[2,2,12,-572366276536516224],[2,2,14,-164559969120477504],[2,2,16,
380547413352038656],[2,2,18,250264079886125376],[2,2,20,55941600561509824],[2,2,22,4508312950159216],[2,2,24,
80004863087778],[3,1,1,-491825987906489984],[3,1,3,-134230544526749824],[3,1,5,814677017303794688],[3,1,7,
155881995302729280],[3,1,9,-549602765012232832],[3,1,11,201328280550913920],[3,1,13,585021354607385216],[3,1,15,
-383379864090740224],[3,1,17,-545053734869417280],[3,1,19,-188582050691956864],[3,1,21,-24706049678804240],[3,1,23,
-914938515683596],[3,3,1,-140577658553358864],[3,3,3,-540338994244453888],[3,3,5,-161053438830204544],[3,3,7,
-59056429433323488],[3,3,9,-226626638569716480],[3,3,11,591017675890801920],[3,3,13,569539071829729280],[3,3,15,
-120912034444656752],[3,3,17,-251159576724775328],[3,3,19,-83131718141588096],[3,3,21,-9677472584210576],[3,3,23,
-267518770874050],[4,0,0,-25142343042361916],[4,0,2,-224488427768055936],[4,0,4,-336514535660504832],[4,0,6,
-287305009974872288],[4,0,8,83342317343632736],[4,0,10,126106781584460816],[4,0,12,-36987478172790656],[4,0,14,
90384141929675648],[4,0,16,201299267610966080],[4,0,18,98108905933201088],[4,0,20,18191357027499432],[4,0,22,
1076874037059312],[4,2,0,-192682474080030976],[4,2,2,-30095819948035952],[4,2,4,-20573417386031464],[4,2,6,
-231483528346049344],[4,2,8,322854943308167232],[4,2,10,8392046871866304],[4,2,12,-813080288215490816],[4,2,14,
-79050130191754496],[4,2,16,491820670963095744],[4,2,18,262393987460208192],[4,2,20,47921774570741568],[4,2,22,
2638145640190972],[4,4,0,-296844574962765696],[4,4,2,-15779769945555608],[4,4,4,451646282722149056],[4,4,6,
181912782797882432],[4,4,8,131581953915766752],[4,4,10,-226644983855352960],[4,4,12,-389961140400188288],[4,4,14,
-84768176010583680],[4,4,16,104160249332923904],[4,4,18,55096972987744832],[4,4,20,8936836171621152],[4,4,22,
373464626551443],[5,1,1,518329441288231936],[5,1,3,802893979315698432],[5,1,5,426351001992741440],[5,1,7,
-144765612010948064],[5,1,9,-393496610007161792],[5,1,11,-338090484415829760],[5,1,13,-220205146992787840],[5,1,15,
-361288377059872000],[5,1,17,-223324565988263616],[5,1,19,-52826842696552496],[5,1,21,-4258427511133808],[5,3,1,
829388394133744384],[5,3,3,-142260320598747488],[5,3,5,-167480545518852992],[5,3,7,-217735420176110048],[5,3,9,
-204173901340394176],[5,3,11,324061884726456576],[5,3,13,218198083576124800],[5,3,15,-166901326010521632],[5,3,17,
-156356290076625056],[5,3,19,-38422222568271424],[5,3,21,-2972377901169452],[5,5,1,431869152363856768],[5,5,3,
-192241563037649472],[5,5,5,-100583594004106624],[5,5,7,-66088469420150872],[5,5,9,14911684518141088],[5,5,11,
77547653027153856],[5,5,13,43416570094052736],[5,5,15,-12567090625743188],[5,5,17,-13580810572073648],[5,5,19,
-2997549108553824],[5,5,21,-180774498692866],[6,0,0,-8939055445758202],[6,0,2,-323150577677868224],[6,0,4,
-258032060339309184],[6,0,6,28503285971036992],[6,0,8,217723181748243200],[6,0,10,197641745980741600],[6,0,12,
238813293050471104],[6,0,14,159349988337584608],[6,0,16,81772964016374016],[6,0,18,20829463966200272],[6,0,20,
1997465078136720],[6,2,0,-320511682749730688],[6,2,2,-472720949614190336],[6,2,4,-231377637649188672],[6,2,6,
235333638254601184],[6,2,8,454563377589046144],[6,2,10,523245341825196544],[6,2,12,291312108171109312],[6,2,14,
248622499152391584],[6,2,16,162618073349909504],[6,2,18,44691093653572800],[6,2,20,4376435507398288],[6,4,0,
-264542064782453056],[6,4,2,-240526536963170656],[6,4,4,169971146222739168],[6,4,6,154349844484307264],[6,4,8,
127503874355704864],[6,4,10,-11588846131386976],[6,4,12,-54815884793190640],[6,4,14,14253758725172804],[6,4,16,
34472982252640944],[6,4,18,11076180875033912],[6,4,20,1149845529904820],[7,1,1,59012762146323632],[7,1,3,
172077091954399168],[7,1,5,-116787477341091824],[7,1,7,-561394980889400128],[7,1,9,-365736366050168384],[7,1,11,
-485093833947152256],[7,1,13,-294216991891603136],[7,1,15,-136860071732078000],[7,1,17,-35216118523113920],[7,1,19,
-3372833655207856],[7,3,1,141292159161172960],[7,3,3,-70840856891219424],[7,3,5,-247036633213692160],[7,3,7,
-253068081052964928],[7,3,9,-212941865284487232],[7,3,11,-126045994480659552],[7,3,13,-76455640513939008],[7,3,15,
-45717601518028024],[7,3,17,-13288758672096924],[7,3,19,-1388582137961285],[8,0,0,61877628101346576],[8,0,2,
169422366191972288],[8,0,4,140125732856928448],[8,0,6,245233647660707776],[8,0,8,174867676173187968],[8,0,10,
114791906701087008],[8,0,12,96661211195546304],[8,0,14,44253974947915760],[8,0,16,11806479808288838],[8,0,18,
1139563785863706],[8,2,0,132480283680615104],[8,2,2,310659213717744768],[8,2,4,310890322433578816],[8,2,6,
442492866084908160],[8,2,8,258102725060948288],[8,2,10,203843903805759744],[8,2,12,126602055088900256],[8,2,14,
58371104437523568],[8,2,16,15224487376780702],[8,2,18,1288152243809784],[9,1,1,-422910615151310976],[9,1,3,
-555677361556797696],[9,1,5,-387788168615293760],[9,1,7,-388006059146231104],[9,1,9,-107965870853895840],[9,1,11,
-74809653677778944],[9,1,13,-37030359476667776],[9,1,15,-10969658701129770],[9,1,17,-1141571529689260],[10,0,0,
23473521843782416],[10,0,2,230128314025147776],[10,0,4,116185166912682144],[10,0,6,158447181727113056],[10,0,8,
48086876466191616],[10,0,10,10751523340407654],[10,0,12,5956342085988650],[10,0,14,2108018563122653],[10,0,16,
305403022988891]],"e2":{"0":-741337957542,"2":84817510060396464,"4":-32691460627884796,"6":-45761122738566232,
"8":-2454905226123297,"10":25846019120951792},"eB":{"0":29773187403434632,"2":-42526167020233816,
"4":22224069475171848,"6":-7048879868476342,"8":-34559345823435160,"10":32145684445830048},"lin":{"12":1232,"14":6478,
"16":18294,"18":86502,"20":8191,"22":2873},"blocks":[{"kind":"P","m":0,"deg":[12,14,16,18,20,22],"Z":[[23214498439],
[583593983817,63618885764482],[-188755225923,-12556208234415,2929562716447],[-204007919534,-12560445738557,
2883181217646,2931176564030],[-178667464209,-12295882782804,2467874219428,2695393054835,2976893627394],[-162420262736,
-10577803093840,2438470850065,2434476860701,2159167765200,2043400741518],[-64137545176,-5579553919939,841227361885,
1084781341962,1612610475610,803070778953,1160713509339],[-23463631936,-2924436890291,343603956389,503714148554,
893921713331,353329519512,718228095345,460562416369]]},{"kind":"P","m":1,"deg":[12,14,16,18,20,22],
"Z":[[126516880398119],[91102921745727,67752171055379],[56664719131339,44595295126516,32068867137263],[30225375520559,
24454180583334,18263564352157,10669885253837],[9890663418158,11706996596892,12536654794535,7982815081206,
10702144827432],[1838205229266,3351701229065,4406681310217,2938229550412,4517908633399,1955783521499]]},{"kind":"P",
"m":2,"deg":[12,14,16,18,20,22],"Z":[[778333835742246],[530731180676736,389661101591744],[297415186388317,
244514894367576,176314640335102],[124288131453812,123480896450445,105679904809721,73874694558454],[49825340297552,
67477776602584,69371002217420,54687374308598,43687216932046],[5331168228105,14642020952921,18572854856396,
16204120760138,13643824993318,4406173737377]]},{"kind":"P","m":3,"deg":[12,14,16,18,20,22],"Z":[[1156612032782821],
[618570148565660,407806051259009],[223298761544960,233014989785837,210826623996043],[86995573893823,144628836407878,
161961469449987,133083672397043],[45147563021696,86942225447904,101879128352780,85274003147307,55239323458947],
[12688506566347,21791410934618,24772971013218,20745325594497,13547979504989,3357050352560]]},{"kind":"P","m":4,
"deg":[12,14,16,18,20,22],"Z":[[9354303196104178],[5876981391109270,3897825786227932],[2757101396796834,
2036214239047512,1262363302985703],[1070627090601985,906034624144026,660813789061752,387586845171747],
[458735588238966,392353032063109,289266999801633,170773469301561,75270414850982],[186614690324006,139783029532046,
88345017019663,46954997805367,20573156960422,6194799439704]]},{"kind":"P","m":5,"deg":[12,14,16,18,20,22],
"Z":[[33022420615021924],[26452064236475976,22394619745356940],[17331783739511724,15569937296547164,
11464549953295050],[8920954965635891,8380249100079935,6428955234057208,3721077400902862],[3302978753472071,
3111226671046005,2405090940471094,1416942830681577,558870914057611],[762206009010414,685257391244861,514841090987136,
306660851392094,129681546216542,34621564653588]]},{"kind":"P","m":6,"deg":[12,14,16,18,20,22],
"Z":[[94977821781364752],[77748453393248896,66007557847910952],[49573557115128792,44108428141634376,
31159563135828560],[22888027635781392,21460452617388480,16054665079599198,8749387684746708],[6679257425421394,
6585794714228980,5194270521277638,2986530732039056,1082975549405958],[1116686123097226,1129144772769527,
918331714380575,550181713596040,213462674207532,47564013486944]]},{"kind":"P","m":7,"deg":[12,14,16,18,20,22],
"Z":[[95130471822173360],[78312214011038480,67368953194217728],[47005027004112784,43616028316468072,
31588211605667476],[18783875566714340,19631662876862884,16391849405251096,9797893315394178],[4047242415999403,
5185416650481765,5182039344167507,3556804478678818,1445699639785280],[606729369956947,878653466197081,952388607330843,
687935530219461,290126647093542,58878063132419]]},{"kind":"P","m":8,"deg":[12,14,16,18,20,22],
"Z":[[54702051065675912],[45014896208997408,41889724484650968],[25210840990119316,29273032260971460,
26638811384388252],[8235656424958154,14198729229776514,16893948493360124,12706796842114696],[605916984995551,
3831804640454448,6184860700451632,5303761900442429,2417815157938228],[83197496928896,730284195192605,1217473215503567,
1064421598521051,498040898419575,105335297917429]]},{"kind":"P","m":9,"deg":[12,14,16,18,20,22],
"Z":[[24743416793356076],[21739986473759556,24185486144601648],[11222575639726404,19436243286245464,
23147668815472736],[2889840591251344,11197888031661308,17626102445701068,15086180377342898],[165623389223630,
4037475469847500,7379146779193414,6638889569897665,3010829110087096],[-25719957866276,628136401083497,
1205138540700494,1102331392914307,508240223824362,86783292918279]]},{"kind":"P","m":10,"deg":[12,14,16,18,20,22],
"Z":[[5278697779187047],[5603886307100672,6814803896844137],[2421310788037726,4378811174542642,4891209610412643],
[-542624450700247,1144588931977742,3352584114660790,3511451086743316],[-749573060417179,-82496378704611,
1153497689091896,1564533173988012,857658110826929],[-238510467931002,-198023260648592,9605119557063,175836818008577,
179610778575768,76003479900670]]},{"kind":"P","m":11,"deg":[12,14,16,18,20,22],"Z":[[16363867289932894],
[29663731355922316,54139963001642920],[28291536817869340,52195741763531136,51277419899716656],[16767068864654308,
31490147910178980,31973541495975068,21122473372713284],[5564303270512335,10741504399789330,11581050720943146,
8501830031827597,4125667274092612],[650256379128984,1355495940295674,1728511513712893,1610486146305600,
1061343383895061,369597718759840]]},{"kind":"P","m":12,"deg":[12,14,16,18,20,22],"Z":[[107944874238380],
[414209990545079,1626763574381383],[332763210637651,1449093610086459,1844199554108120],[-25870615914732,
211434046000140,1441779748144152,2915656457508228],[-240590863573375,-637130896299418,700398663020356,
2886907917390256,3349521545888786],[-131743028516680,-395287166000681,165132097454109,1178645110430298,
1456401763627317,649123638268025]]},{"kind":"P","m":13,"deg":[14,16,18,20,22],"Z":[[81199322983652880],
[125698678917777664,195075943583452704],[89793755226967296,140118686301109600,101956972987461984],[33955466556548108,
53582613869472344,40140024113392784,16924755352229372],[5373528713009237,8670073259486151,6915940271435405,
3363524996566296,851910286794282]]},{"kind":"P","m":14,"deg":[14,16,18,20,22],"Z":[[676800277815526],
[2767363047590470,11392399660286120],[2930516093356825,12241757444273936,13562045636680818],[1473870387322038,
6320117929341747,7370792457419211,4330013428462380],[213455707751128,998982415564074,1349280232080850,946324408751362,
274241470454380]]},{"kind":"P","m":15,"deg":[16,18,20,22],"Z":[[6356277660287587],[9711915615268016,
14843600645786766],[6443589971876987,9844500716845556,6532252218299130],[1677126847562714,2554012140870576,
1701712879471718,458541363196740]]},{"kind":"P","m":16,"deg":[16,18,20,22],"Z":[[65036423148717],[190017671007834,
555746162495154],[97354738613157,285600226325473,148087233458221],[23113119909715,67983391775613,35520902817198,
8575392953212]]},{"kind":"P","m":17,"deg":[18,20,22],"Z":[[1929577854],[2145134209,2406294699],[703909318,795323441,
266497051]]},{"kind":"P","m":18,"deg":[18,20,22],"Z":[[654003712897],[2000363054722,6118401070269],[891160507463,
2725746547971,1214322615004]]},{"kind":"P","m":19,"deg":[20,22],"Z":[[29185444737998],[8446791414126,2444662741345]]},
{"kind":"P","m":20,"deg":[20,22],"Z":[[1644058],[3744473,8698744]]},{"kind":"P","m":21,"deg":[22],"Z":[[698094]]},
{"kind":"P","m":22,"deg":[22],"Z":[[16747]]},{"kind":"Q0","m":0,"deg":[6,8,10],"Z":[[23068640],[-5600043,1365726],
[-4322504,1046671,819547],[-2390812,573509,451312,277953]]},{"kind":"Q0","m":1,"deg":[6,8,10],"Z":[[1678805],[1284015,
1007297],[598654,477838,272791]]},{"kind":"Q0","m":2,"deg":[6,8,10],"Z":[[3499813],[3055402,2691116],[1454114,1292760,
675871]]},{"kind":"Q0","m":3,"deg":[6,8,10],"Z":[[3742504],[3987312,4294032],[2002351,2162274,1137667]]},{"kind":"Q0",
"m":4,"deg":[6,8,10],"Z":[[2020680],[2415996,3036313],[1305840,1712541,1024384]]},{"kind":"Q0","m":5,"deg":[6,8,10],
"Z":[[1833780],[2464339,3387048],[1238024,1773531,1064132]]},{"kind":"Q0","m":6,"deg":[6,8,10],"Z":[[192412],[664033,
2320246],[401500,1418480,901206]]},{"kind":"Q0","m":7,"deg":[8,10],"Z":[[1532377],[1375275,1274459]]},{"kind":"Q0",
"m":8,"deg":[8,10],"Z":[[40122],[89431,214501]]},{"kind":"Q0","m":9,"deg":[10],"Z":[[103751]]},{"kind":"Q0","m":10,
"deg":[10],"Z":[[4248]]},{"kind":"Q1","m":0,"deg":[7,9,11],"Z":[[7074471518665],[-1723594746916,419929474373],
[-115567110053,28156131400,1888729960],[-2902816577654,707230493290,47417815317,1191096960113]]},{"kind":"Q1","m":1,
"deg":[7,9,11],"Z":[[16134103],[11879789,9053426],[6111117,5035058,3467320]]},{"kind":"Q1","m":2,"deg":[7,9,11],
"Z":[[51569258],[41168560,33754578],[19615588,16938375,9415961]]},{"kind":"Q1","m":3,"deg":[7,9,11],"Z":[[177029577],
[149628993,126668488],[64147242,54540019,23872432]]},{"kind":"Q1","m":4,"deg":[7,9,11],"Z":[[73906117856],
[72767535938,71647214288],[32885079425,32378803102,14632941476]]},{"kind":"Q1","m":5,"deg":[7,9,11],"Z":[[620037505],
[666952380,718235796],[328834459,354637022,175484485]]},{"kind":"Q1","m":6,"deg":[7,9,11],"Z":[[1292561225125],
[1865227956334,2691615047333],[1003074650124,1447487400257,778426809181]]},{"kind":"Q1","m":7,"deg":[7,9,11],
"Z":[[23441566],[77867287,258750873],[44064165,146514492,83105896]]},{"kind":"Q1","m":8,"deg":[9,11],"Z":[[34712886],
[32863775,31307918]]},{"kind":"Q1","m":9,"deg":[9,11],"Z":[[20056887],[45797009,104624252]]},{"kind":"Q1","m":10,
"deg":[11],"Z":[[1433108]]},{"kind":"Q1","m":11,"deg":[11],"Z":[[94323]]}]}
''')


def azimuth(n):
    """C_m(u,v,t) = ((1-u^2)(1-v^2))^(m/2) cos(m phi)  where  t = uv + sqrt((1-u^2)(1-v^2)) cos(phi)"""
    q = {(0, 0, 1): 1, (1, 1, 0): -1}
    r = pmul({(0, 0, 0): 1, (2, 0, 0): -1}, {(0, 0, 0): 1, (0, 2, 0): -1})
    C = [{(0, 0, 0): 1}, q]
    for k in range(1, n):
        C.append(padd({a: 2 * b for a, b in pmul(q, C[k]).items()}, pmul(r, C[k - 1]), -1))
    return C


AZ = azimuth(22)
KER = [{}, {}]                                  # K_even = P0+5P2+9P4,  K_odd = 3P1+7P3+11P5
for _p in (0, 1):
    for _l in range(_p, 6, 2):
        for _e, _v in LEG[_l].items():
            KER[_p][_e] = KER[_p].get(_e, 0) + (2 * _l + 1) * _v


def shape_ok(c):
    """every multiplier belongs to a relation that is valid for exactness degree 10 on lines"""
    ok = all((a + b) % 2 == 0 and (a + d) % 2 == 0 and 0 < a + b <= 10 and a >= b >= 0 for a, b, d, _ in c["eq"])
    ok &= all(int(l) % 2 == 0 and int(l) <= 10 for l in list(c["e2"]) + list(c["eB"]))
    ok &= all(int(l) % 2 == 0 for l in c["lin"])
    for B in c["blocks"]:
        par = 0 if B["kind"] == "P" else int(B["kind"][1])
        ex = (2 if B["kind"] == "P" else 1) if B["m"] == 0 else 0
        ok &= len(B["Z"]) == ex + len(B["deg"]) and all(l >= B["m"] and l % 2 == par for l in B["deg"])
    return ok


def build(c):
    """exact H3(u,v,t) (S3-symmetrised), HB(t), hs, hA, val of proof.md, section 3"""
    S = 2 ** c["shift"]
    Y = lambda x: F(x, S)
    h, hb, hs, hA = {}, {}, F(0), F(0)

    def badd(p, co):
        for e, v in p.items():
            hb[e] = hb.get(e, 0) + co * v

    for a, b, d, y in c["eq"]:
        y = Y(y)
        padd(h, pmul(pmul(leg3(a, 0), leg3(b, 1)), leg3(d, 2)), -y)
        badd(mul1(LEG[a], LEG[d]), -y)
        badd(mul1(LEG[b], LEG[d]), -y)
        if a == b:
            padd(h, pmul(leg3(a, 2), leg3(d, 2)), y / (2 * a + 1))
            badd(mul1(LEG[a], LEG[d]), 2 * y / (2 * a + 1))
    for l, y in c["e2"].items():
        l, y = int(l), Y(y)
        padd(h, leg3(l, 2), -y); badd(LEG[l], -2 * y); hs -= y
    for l, y in c["eB"].items():
        l, y = int(l), Y(y)
        badd(LEG[l], -y); hA -= y
        if l == 0:
            hs += y
    for l, y in c["lin"].items():
        l, y = int(l), Y(y)
        padd(h, leg3(l, 2), -y); badd(LEG[l], -2 * y); hs -= y
    val = -Y(c["e2"]["0"])
    for B in c["blocks"]:
        m, k = B["m"], len(B["Z"])
        Z = [[Y(B["Z"][max(i, j)][min(i, j)]) for j in range(k)] for i in range(k)]
        ex, f = k - len(B["deg"]), [l - m for l in B["deg"]]
        N = range(len(f))
        G, Gd = {}, {}
        for i in N:
            for j in N:
                z = Z[ex + i][ex + j]
                padd(G, {(x, y, 0): p * q for x, p in LEG[f[i]].items() for y, q in LEG[f[j]].items()}, z)
                padd(Gd, mul1(LEG[f[i]], LEG[f[j]]), z)
        GC = pmul(G, AZ[m])
        Gw = mul1(Gd, {2 * j: F((-1) ** j * comb(m, j)) for j in range(m + 1)})
        tot = sum(Z[ex + i][ex + j] for i in N for j in N)
        if B["kind"] == "P":
            padd(h, GC, -1); badd(Gw, -1)
            if m == 0:
                val += Z[0][0]; hs -= 2 * Z[0][1]; hA -= Z[1][1] + tot
                for i in N:
                    z0, z1, row = Z[0][2 + i], Z[1][2 + i], sum(Z[2 + i][2 + j] for j in N)
                    padd(h, leg3(f[i], 2), -2 * z0); badd(LEG[f[i]], -4 * z0 - 2 * z1 - 2 * row)
                    hs -= 2 * z0; hA -= 2 * z1
        else:
            K = KER[int(B["kind"][1])]
            k1 = sum(K.values())
            padd(h, {(0, 0, e): v for e, v in Gw.items()}, -1)
            padd(h, pmul(GC, {(0, 0, e): v for e, v in K.items()}))
            badd(Gw, k1 - 2)
            if m == 0:
                hs -= Z[0][0] + tot; hA += k1 * (Z[0][0] + tot)
                for i in N:
                    z0, row = Z[0][1 + i], sum(Z[1 + i][1 + j] for j in N)
                    badd(mul1(LEG[f[i]], K), 2 * row + 2 * z0); hs -= 2 * z0; hA += 2 * k1 * z0
    H = {}
    for e, v in h.items():
        for p in itertools.permutations(e):
            H[p] = H.get(p, 0) + v / 6
    return {k: v for k, v in H.items() if v}, {k: v for k, v in hb.items() if v}, hs, hA, val


def positive_definite(Z):
    """exact symmetric elimination over the rationals"""
    A = [[F(Z[max(i, j)][min(i, j)]) for j in range(len(Z))] for i in range(len(Z))]
    for k in range(len(A)):
        if A[k][k] <= 0:
            return False
        for i in range(k + 1, len(A)):
            r = A[i][k] / A[k][k]
            A[i] = [x - r * y for x, y in zip(A[i], A[k])]
    return True


def positive_on_01(p):
    """exact: polynomial (list of Fractions, power basis) > 0 on [0,1], by Bernstein subdivision"""
    n = len(p) - 1
    b = [sum(p[k] * F(comb(i, k), comb(n, k)) for k in range(i + 1)) for i in range(n + 1)]
    st, cnt = [(b, 0)], 0
    while st:
        b, d = st.pop(); cnt += 1
        if min(b) > 0:
            continue
        if b[0] <= 0 or b[-1] <= 0 or d > 40:
            return False, cnt
        L, R, c = [b[0]], [b[-1]], b
        while len(c) > 1:
            c = [(x + y) / 2 for x, y in zip(c, c[1:])]
            L.append(c[0]); R.append(c[-1])
        st += [(L, d + 1), (R[::-1], d + 1)]
    return True, cnt


def fourier(H):
    """exact table h[k,i,j] with  H(cos a, cos b, cos a cos b + sin a sin b cos f)
       = sum h[k,i,j] cos(kf) * (cos(ia)cos(jb) for even k,  sin(ia)sin(jb) for odd k)"""
    den = 1
    for v in H.values():
        den = den * v.denominator // math.gcd(den, v.denominator)
    A = {}
    for (a, b, c), v in H.items():
        n = v.numerator * (den // v.denominator)
        for r in range(c + 1):
            d = A.setdefault(r, {}); k = (a + c - r, b + c - r)
            d[k] = d.get(k, 0) + n * comb(c, r)

    def series(p, r):                           # 2^(p+r) cos^p sin^r as a cosine (r even) or sine (r odd) series
        d = {0: 1}
        for s in [1] * p + [-1] * r:
            e = {}
            for f, v in d.items():
                e[f + 1] = e.get(f + 1, 0) + v; e[f - 1] = e.get(f - 1, 0) + s * v
            d = e
        s, o = (-1) ** (r // 2), {}
        for f, v in d.items():
            if r % 2 == 0 or f:
                o[abs(f)] = o.get(abs(f), 0) + s * v * (-1 if (r % 2 and f < 0) else 1)
        return {f: v for f, v in o.items() if v}

    out = {}
    for r, d in A.items():
        Sr = {p: series(p, r) for p in {x for k in d for x in k}}
        mid = {}
        for (p, q), v in d.items():
            m = mid.setdefault(q, {})
            for f, w in Sr[p].items():
                m[f] = m.get(f, 0) + ((v * w) << (120 - p - r))
        fin = {}
        for q, m in mid.items():
            for g, w in Sr[q].items():
                for f, v in m.items():
                    fin[f, g] = fin.get((f, g), 0) + ((v * w) << (120 - q - r))
        for (f, g), v in fin.items():
            for k, w in series(r, 0).items():
                out[k, f, g] = out.get((k, f, g), 0) + ((v * w) << (60 - r))
    return {k: F(v, den << 300) for k, v in out.items() if v}


def cover(ff, maxdepth=8):
    """Rigorous box cover: H >= 0 for 0 <= alpha <= beta <= pi/2, 0 <= phi <= pi, |t| <= cos(beta).
    Returns (success, boxes, least certified lower bound, allowance)."""
    K, HW, D = 14, 0.0491, 4                    # Taylor order, half width (> pi/64), Bernstein degree
    nk, ni = max(k[0] for k in ff) + 1, max(max(k[1:]) for k in ff) + 1
    h = np.zeros((nk, ni, ni))
    for (k, i, j), v in ff.items():
        h[k, i, j] = float(v)
    S = float(sum(abs(v) for v in ff.values())) * (1 + 1e-12)
    rem = lambda f: (f * HW) ** K / math.factorial(K)
    trunc = 0.0
    for (k, i, j), v in ff.items():             # product of three Taylor expansions, each function is bounded by 1
        a, b, c = rem(k), rem(i), rem(j)
        trunc += abs(float(v)) * (a * (1 + b) * (1 + c) + b * (1 + c) + c)
    allow = trunc * (1 + 1e-9) + 1e-8 * S       # 1e-8*S dominates all float rounding, see proof.md section 3.4
    fact = np.array([math.factorial(n) for n in range(K)], float)

    def taylor(c, n, sine):
        f, k = np.arange(n)[:, None], np.arange(K)[None, :]
        a = f * c + k * np.pi / 2
        return (np.sin(a) if sine else np.cos(a)) * (f * HW) ** k / fact

    M = np.array([[comb(i, k) / comb(D, k) if k <= i else 0. for k in range(D + 1)] for i in range(D + 1)])
    Sh = np.array([[comb(k, i) * (-1.) ** (k - i) * 2. ** i if i <= k else 0. for k in range(D + 1)] for i in range(D + 1)])
    B = M @ Sh                                  # power basis on [-1,1] -> Bernstein basis
    half = [np.array([[comb(k, i) * (s * .5) ** (k - i) * .5 ** i if i <= k else 0. for k in range(K)] for i in range(K)])
            for s in (-1, 1)]
    ix = np.arange(K)
    high = (ix[:, None, None] > D) | (ix[None, :, None] > D) | (ix[None, None, :] > D)

    def low(P):
        b = np.einsum("ai,bj,ck,nijk->nabc", B, B, B, P[:, :D + 1, :D + 1, :D + 1], optimize=True)
        return b.min((1, 2, 3)) - np.where(high, np.abs(P), 0).sum((1, 2, 3))

    def irrelevant(ca, cb, cp, w):              # box misses alpha <= beta, or misses |t| <= cos(beta)
        a0, a1 = np.maximum(ca - w, 0), np.minimum(ca + w, np.pi / 2)
        b0, b1 = np.maximum(cb - w, 0), np.minimum(cb + w, np.pi / 2)
        c0, c1 = np.cos(np.maximum(cp - w, 0)), np.cos(np.minimum(cp + w, np.pi))
        s0, s1 = np.sin(a0) * np.sin(b0), np.sin(a1) * np.sin(b1)
        tlo = np.cos(a1) * np.cos(b1) + np.minimum(c1 * s0, c1 * s1)
        thi = np.cos(a0) * np.cos(b0) + np.maximum(c0 * s0, c0 * s1)
        v = np.cos(b0) + 1e-9
        return (tlo > v) | (-thi > v) | (b1 < a0 - 1e-9)

    cs = np.array([(2 * i + 1) * np.pi / 64 for i in range(32)])
    TP = np.array([taylor(c, nk, False) for c in cs])
    TC = np.array([taylor(c, ni, False) for c in cs[:16]])
    TS = np.array([taylor(c, ni, True) for c in cs[:16]])
    ev = np.arange(nk) % 2 == 0
    boxes, worst = 0, np.inf
    for ia in range(16):
        jb = np.arange(ia, 16)
        g = np.empty((len(jb), nk, K, K))
        g[:, ev] = np.einsum("kxj,bjy->bkxy", np.einsum("kij,ix->kxj", h[ev], TC[ia]), TC[jb])
        g[:, ~ev] = np.einsum("kxj,bjy->bkxy", np.einsum("kij,ix->kxj", h[~ev], TS[ia]), TS[jb])
        P = np.einsum("bkxy,pkz->bpxyz", g, TP, optimize=True).reshape(-1, K, K, K)
        ca, cb, cp, w, depth = np.full(len(P), cs[ia]), np.repeat(cs[jb], 32), np.tile(cs, len(jb)), HW, 0
        while True:
            s = ~irrelevant(ca, cb, cp, w)
            P, ca, cb, cp = P[s], ca[s], cb[s], cp[s]
            if not len(P):
                break
            lb = np.concatenate([low(P[q:q + 500]) for q in range(0, len(P), 500)]) - allow
            boxes += len(P)
            ok = lb > 0
            if ok.any():
                worst = min(worst, lb[ok].min())
            P, ca, cb, cp = P[~ok], ca[~ok], cb[~ok], cp[~ok]
            if not len(P):
                break
            depth += 1
            if depth > maxdepth or len(P) > 1000:
                return False, boxes, lb.min(), allow
            P = np.concatenate([np.einsum("ai,bj,ck,nijk->nabc", half[x], half[y], half[z], P, optimize=True)
                                for x in (0, 1) for y in (0, 1) for z in (0, 1)])
            w /= 2
            ca, cb, cp = [np.concatenate([c + (2 * ((o >> q) & 1) - 1) * w for o in range(8)])
                          for c, q in ((ca, 2), (cb, 1), (cp, 0))]
    return True, boxes, worst, allow


def certificate_ok(c, lines, full=True):
    """all conditions of Proposition 3; they imply  sum m_i^2 <= val < 1/lines, hence L > lines"""
    if not shape_ok(c):
        return False, "shape"
    if any(v < 0 for v in c["lin"].values()) or not all(positive_definite(B["Z"]) for B in c["blocks"]):
        return False, "multiplier sign"
    H, hb, hs, hA, val = build(c)
    if not (val < F(1, lines) and hs >= 1 and hA >= 0):
        return False, "scalars"
    if any(len({x % 2 for x in e}) > 1 for e in H) or any(e % 2 for e in hb):
        return False, "parity"
    if not positive_on_01([hb.get(2 * k, F(0)) for k in range(max(hb) // 2 + 1)])[0]:
        return False, "HB"
    return (cover(fourier(H))[0], "H3") if full else (True, "")


# ---- float cross-check of the identity on a true design (Lebedev 50 points = 25 lines, rational weights)
def lebedev25():
    X, m = [], []
    def orb(v, w):
        for p in sorted(set(itertools.permutations(v))):
            for s in itertools.product((1, -1), repeat=3):
                q = tuple(a * b for a, b in zip(p, s))
                if tuple(-x for x in q) not in X and q not in X:
                    X.append(q); m.append(2 * w)
    orb((1, 0, 0), F(4, 315)); orb((1, 1, 0), F(64, 2835)); orb((1, 1, 1), F(27, 1280)); orb((1, 1, 3), F(14641, 725760))
    return X, m


def exact_design(X, m, deg):
    return all(sum(w * x[0] ** a * x[1] ** b * x[2] ** (deg - a - b) / F(sum(t * t for t in x)) ** (deg // 2) for x, w in zip(X, m))
               == moment(a, b, deg - a - b) for a in range(deg + 1) for b in range(deg + 1 - a))


def identity_gap(c, X, m):
    """| left side - val | of identity (3.3) for lines X with weights m (floats)"""
    X = np.array(X, float); X /= np.linalg.norm(X, axis=1)[:, None]; m = np.array(m, float)
    H, hb, hs, hA, val = build(c)
    n, g = len(X), np.clip(X @ X.T, -1, 1)
    P = [np.ones_like(g), g]
    for k in range(1, 30):
        P.append(((2 * k + 1) * g * P[k] - k * P[k - 1]) / (k + 1))
    tot = float(hs) * (m ** 2).sum() + float(hA) * (m ** 3).sum()
    tot += sum(m[i] ** 2 * m[j] * float(sum(v * F(g[i, j]) ** e for e, v in hb.items())) for i in range(n) for j in range(n) if i != j)
    ii, jj, kk = np.array([q for q in itertools.permutations(range(n), 3)]).T
    al, be = np.arccos(g[ii, jj]), np.arccos(g[ii, kk])          # stable evaluation through the Fourier table
    ph = np.arccos(np.clip((g[jj, kk] - g[ii, jj] * g[ii, kk]) / (np.sin(al) * np.sin(be)), -1, 1))
    ff = fourier(H); r = range(1 + max(max(e) for e in ff))
    ca, sa, cb, sb, cp = ([fn(f * x) for f in r] for fn, x in ((np.cos, al), (np.sin, al), (np.cos, be), (np.sin, be), (np.cos, ph)))
    h3 = sum(float(v) * cp[k] * (ca[i] * cb[j] if k % 2 == 0 else sa[i] * sb[j]) for (k, i, j), v in ff.items())
    tot += (m[ii] * m[jj] * m[kk] * h3).sum()
    S = 2.0 ** c["shift"]
    tot += sum(v / S * (m @ P[int(l)] @ m) for l, v in c["lin"].items())
    Kn = [P[0] + 5 * P[2] + 9 * P[4], 3 * P[1] + 7 * P[3] + 11 * P[5]]
    least = np.inf
    for B in c["blocks"]:
        k = len(B["Z"]); Z = np.array([[B["Z"][max(i, j)][min(i, j)] / S for j in range(k)] for i in range(k)])
        mm, XX = B["m"], np.zeros((k, k))
        for i in range(n):
            a = np.cross(X[i], [0.3, 0.5, 0.81]); a /= np.linalg.norm(a); b = np.cross(X[i], a)
            az = ((X @ a) + 1j * (X @ b)) ** mm          # sin^m(theta) e^{i m phi}
            f = np.array([P[l - mm][i] * az for l in B["deg"]])
            if B["kind"] == "P":
                v = f @ m
                if mm == 0:
                    v = np.concatenate([[1, m[i]], v])
                XX += m[i] * np.outer(v, v.conj()).real
            else:
                V = f * np.sqrt(m)
                if mm == 0:
                    V = np.vstack([np.sqrt(m) * (np.arange(n) == i), V])
                Q = np.eye(n) - np.sqrt(np.outer(m, m)) * Kn[int(B["kind"][1])]
                XX += m[i] * (V @ Q @ V.conj().T).real
        least = min(least, np.linalg.eigvalsh(XX)[0]); tot += (Z * XX).sum()
    return abs(tot - float(val)), least


# =====================================================================================================
# 2. non-antipodal case: finite list of Hilbert functions, and the lemmas that remove each entry
# =====================================================================================================
def tails(nmax):
    """all (a_6 >= a_7 >= ... >= a_12 >= 1 ...) with a_6 <= nmax-42 that pass the count (2.4): n >= L + |Y| <= nmax"""
    out = []

    def rec(s):
        if len(s) >= 7:
            L = 21 + sum(s)
            flats = [(i, s[i]) for i in range(6) if s[i] == s[i + 1]]            # degrees 6..11
            Y = {e: (6 - e) * (7 - e) // 2 + sum(max(x - e, 0) for x in s) for _, e in flats}
            assert flats                                                         # pigeonhole
            if L + max(Y.values()) <= nmax:
                out.append((tuple(s), L, Y))
        for x in range(1, (s[-1] if s else nmax - 42) + 1):
            if 21 + sum(s) + x <= nmax:
                rec(s + [x])
    rec([])
    return out


def sl2_neighbours(O):
    return {x + d for x in O for d in (-1, 1) if 0 <= x + d <= 12} | {x for x in O if x != 6}


def lemma_U_combinatorics(smax):
    """for 2 <= |O| <= smax:  |N(O)| >= |O|+1 with equality only for the two end intervals"""
    for s in range(2, smax + 1):
        for O in itertools.combinations(range(13), s):
            n = len(sl2_neighbours(set(O)))
            if n < s + 1 or (n == s + 1 and O not in (tuple(range(s)), tuple(range(13 - s, 13)))):
                return False
    return True


PR = 2 ** 31 - 1                                # rank mod a prime is a lower bound for the rank over Q


def rank_mod(rows):
    rows, r = [dict(x) for x in rows], 0
    piv = {}
    for x in rows:
        while x:
            k = max(x)
            if k not in piv:
                inv = pow(x[k], -1, PR); piv[k] = {a: b * inv % PR for a, b in x.items()}; r += 1
                break
            c = x[k]
            for a, b in piv[k].items():
                v = (x.get(a, 0) - c * b) % PR
                if v:
                    x[a] = v
                else:
                    x.pop(a, None)
    return r


def no_common_zero(gens, deg):
    """True if the ideal of the ternary forms contains all monomials of degree deg (so: no common zero over C)"""
    rows = []
    for g in gens:
        e = deg - sum(next(iter(g)))
        for a in range(e + 1):
            for b in range(e + 1 - a):
                rows.append({(k[0] + a, k[1] + b, k[2] + e - a - b): v for k, v in g.items()})
    return rank_mod(rows) == (deg + 1) * (deg + 2) // 2


def compressed_multiplication(par, deg):
    """matrix of (g,f) -> average of (a x^2+b y^2+c z^2) g f on  x^par0 y^par1 z^par2 * (forms of degree deg in x^2,y^2,z^2),
    entries are linear forms in (a,b,c), reduced mod PR"""
    E = [(i, j, deg - i - j) for i in range(deg + 1) for j in range(deg + 1 - i)]
    red = lambda q: q.numerator * pow(q.denominator, -1, PR) % PR

    def ent(p, q):
        s = [2 * (p[t] + q[t] + par[t]) for t in range(3)]
        return {tuple(int(t == k) for t in range(3)): red(moment(*[s[t] + 2 * (t == k) for t in range(3)])) for k in range(3)}
    return [[ent(p, q) for q in E] for p in E]


def minor(M, R, C, memo):
    if not R:
        return {(0, 0, 0): 1}
    if (R, C) not in memo:
        d = {}
        for t, c in enumerate(C):
            for k, v in pmul(M[R[0]][c], minor(M, R[1:], C[:t] + C[t + 1:], memo)).items():
                d[k] = (d.get(k, 0) + (-1) ** t * v) % PR
        memo[R, C] = {k: v for k, v in d.items() if v}
    return memo[R, C]


def minors(M, k):
    memo, S = {}, list(itertools.combinations(range(len(M)), k))
    return [q for q in (minor(M, r, c, memo) for r in S for c in S) if q]


class Q15:
    """exact numbers a + b sqrt(15)"""
    def __init__(s, a, b=0): s.a, s.b = F(a), F(b)
    @staticmethod
    def c(x): return x if isinstance(x, Q15) else Q15(x)
    def __add__(s, o): o = Q15.c(o); return Q15(s.a + o.a, s.b + o.b)
    __radd__ = __add__
    def __neg__(s): return Q15(-s.a, -s.b)
    def __sub__(s, o): return s + (-Q15.c(o))
    def __rsub__(s, o): return Q15.c(o) - s
    def __mul__(s, o): o = Q15.c(o); return Q15(s.a * o.a + 15 * s.b * o.b, s.a * o.b + s.b * o.a)
    __rmul__ = __mul__
    def inv(s): n = s.a ** 2 - 15 * s.b ** 2; return Q15(s.a / n, -s.b / n)
    def sign(s):
        if s.a >= 0 and s.b >= 0: return int(s.a > 0 or s.b > 0)
        if s.a <= 0 and s.b <= 0: return -1
        d = s.a ** 2 - 15 * s.b ** 2
        return (1 if d > 0 else -1) * (1 if s.a > 0 else -1)
    def __gt__(s, o): return (s - o).sign() > 0
    def __float__(s): return float(s.a) + float(s.b) * 15 ** .5


def ring_numbers():
    w = [Q15(F(15, 33), F(-2, 33)), Q15(F(15, 33), F(2, 33))]                    # squares of the nonzero roots of P6'
    I = lambda *co: sum((c * F(1, 2 * k + 1) for k, c in enumerate(co)), Q15(0))  # average of sum c_k z^{2k}
    # I_k = average of z^2 (1-z^2)(z^2 - w_other)
    J = [I(0, -w[1 - k], 1 + w[1 - k], -1) for k in (0, 1)]
    s, p = w[0] + w[1], w[0] * w[1]
    R0 = I(p, -s - p, 1 + s, -1)                                                 # average of (1-z^2)(z^2-w1)(z^2-w2)
    R = [R0] + [(1 - w[k]) * (1 - w[k]) * (1 - w[k]) * J[k] * (1 if J[k].sign() > 0 else -1) for k in (0, 1)]
    A = [(1 - w[k]) * (1 - w[k]) * (1 - w[k]) * J[k] * (1 if J[k].sign() > 0 else -1) for k in (0, 1)]
    return w, R, A


def derivative(p, k=1):
    for _ in range(k):
        p = {e - 1: e * v for e, v in p.items() if e}
    return p


def proportional(p, q):
    ks = set(p) | set(q)
    return all(p.get(a, 0) * q.get(b, 0) == p.get(b, 0) * q.get(a, 0) for a in ks for b in ks)


def laplacian(p):
    r = {}
    for k, v in p.items():
        for i in range(3):
            if k[i] > 1:
                e = tuple(k[j] - 2 * (j == i) for j in range(3))
                r[e] = r.get(e, 0) + v * k[i] * (k[i] - 1)
    return {k: v for k, v in r.items() if v}


def cubic_lemma():
    """the linear algebra of Lemma 7: returns (coefficient of b^3, coefficient of b) in  11(beta-3alpha)+15alpha+b^3/6"""
    # weight 2:  a2 z D0 + a1^2 p^2/4 + a1 rho^2 p/2  proportional to 33 z^4 - 18 z^2 + 1,  a2=b, a1=b^2/12
    # store polynomials in b as dicts {power: coeff};  k = constant term
    k = {4: F(1, 576), 2: F(-1, 24)}
    lin = lambda *t: {e: sum(c * q.get(e, 0) for c, q in t) for e in {x for _, q in t for x in q}}
    five_alpha_b = lin((33, k), (-1, {4: F(25, 576), 2: F(-5, 24)}))
    bma_b = lin((-18, k), (-1, {4: F(-10, 576), 2: F(6, 24)}))
    s = lin((11, bma_b), (3, five_alpha_b), (1, {4: F(1, 6)}))                   # times b
    return s.get(4, 0), s.get(2, 0)


# =====================================================================================================
# 3. existence of 48
# =====================================================================================================
class Iv:
    def __init__(s, a, b=None): s.a, s.b = F(a), F(a if b is None else b)
    @staticmethod
    def c(x): return x if isinstance(x, Iv) else Iv(x)
    def __add__(s, o): o = Iv.c(o); return Iv(s.a + o.a, s.b + o.b)
    __radd__ = __add__
    def __neg__(s): return Iv(-s.b, -s.a)
    def __sub__(s, o): return s + (-Iv.c(o))
    def __rsub__(s, o): return Iv.c(o) - s
    def __mul__(s, o):
        o = Iv.c(o); v = (s.a * o.a, s.a * o.b, s.b * o.a, s.b * o.b); return Iv(min(v), max(v))
    __rmul__ = __mul__
    def inv(s): assert s.a > 0 or s.b < 0; return Iv(1 / s.b, 1 / s.a)


MP, MQ = 3 * moment(4, 0, 0), 3 * moment(6, 0, 0)
VAR = 3 * moment(8, 0, 0) + 6 * moment(4, 4, 0) - MP ** 2
COV = 3 * moment(10, 0, 0) + 6 * moment(6, 4, 0) - MP * MQ


def two_orbits(u):
    u = Iv.c(u); W1 = (1 + VAR * u * u).inv(); W2 = 1 - W1; o = []
    for d in (VAR * u, -u.inv()):
        p, q = MP + d, MQ + (COV / VAR) * d
        e2 = (1 - p) * F(1, 2); e3 = (q - 1 + 3 * e2) * F(1, 3)
        o.append((p, q, e2, e3, e2 * e2 - 4 * e2 * e2 * e2 - 4 * e3 + 18 * e2 * e3 - 27 * e3 * e3))
    return W1, W2, o, W1 * W1 * o[0][3] * o[0][4] - W2 * W2 * o[1][3] * o[1][4]


def exists_48(lo, hi):
    g = [two_orbits(x)[3] for x in (lo, hi)]
    if not (g[0].b < 0 < g[1].a or g[1].b < 0 < g[0].a):
        return False
    W1, W2, (a, b), _ = two_orbits(Iv(lo, hi))
    return all(v.a > 0 for v in (W1, W2, a[2], a[3], a[4], b[2], b[3], b[4], a[0] - b[0]))


def cube_invariants(lmax):
    """dimension of the harmonics of degree l fixed by the 24 rotations of the cube, from exact characters"""
    out = []
    for l in range(lmax + 1):
        q4 = [1, 1, -1, -1][l % 4]; q2 = (-1) ** l; q3 = [1, 0, -1][l % 3]
        out.append(F((2 * l + 1) + 6 * q4 + 9 * q2 + 8 * q3, 24))
    return out


# =====================================================================================================
def main():
    print("--- 1. Antipodal sets: no solution with 23 or fewer lines (46 or fewer outcomes)")
    c = CERT
    check("1a  multipliers belong to valid relations (parities, degrees <= 10, block shapes)", shape_ok(c),
          f"{len(c['eq'])} equality multipliers, {len(c['blocks'])} matrices")
    check("1b  all matrices Z are positive definite and all sign-constrained multipliers are >= 0 (exact)",
          all(positive_definite(B["Z"]) for B in c["blocks"]) and all(v >= 0 for v in c["lin"].values()))
    H, hb, hs, hA, val = build(c)
    check("1c  exact scalars: val < 1/23, h_s >= 1, h_A >= 0", val < F(1, 23) and hs >= 1 and hA >= 0,
          f"1/val = {float(1 / val):.6f}, h_s = {float(hs):.6f}, h_A = {float(hA):.6f}")
    check("1c' H3 is invariant under relabelling and sign changes; HB is even",
          all(len({x % 2 for x in e}) == 1 for e in H) and all(H.get(p) == v for e, v in H.items() for p in itertools.permutations(e))
          and not any(e % 2 for e in hb))
    ok, nb = positive_on_01([hb.get(2 * k, F(0)) for k in range(max(hb) // 2 + 1)])
    check("1d  HB > 0 on [-1,1] (exact Bernstein subdivision)", ok, f"{nb} intervals")
    ff = fourier(H)
    u, v, ph = math.cos(.7), math.cos(1.1), .9
    t = u * v + math.sin(.7) * math.sin(1.1) * math.cos(ph)
    e1 = float(sum(x * F(u) ** a * F(v) ** b * F(t) ** d for (a, b, d), x in H.items()))
    e2 = sum(float(x) * math.cos(k * ph) * (math.cos(i * .7) * math.cos(j * 1.1) if k % 2 == 0 else math.sin(i * .7) * math.sin(j * 1.1)) for (k, i, j), x in ff.items())
    check("1e  exact Fourier table agrees with the polynomial at a test point", abs(e1 - e2) < 1e-9)
    ok, nb, low, al = cover(ff)
    check("1f  H3 > 0 for all triples of unit vectors (box cover with remainder and rounding allowance)", ok,
          f"{nb} boxes, allowance {al:.1e}, least certified bound {low:.1e}")
    X, m = lebedev25()
    check("1g  test design: Lebedev's 50 points = 25 lines are exact in degree 10 (rational)", len(X) == 25 and exact_design(X, m, 10))
    gap, least = identity_gap(c, X, m)
    check("1h  identity (3.3) holds on this design, and its matrices are PSD (float test of the bookkeeping)",
          gap < 1e-9 and least > -1e-9, f"gap {gap:.1e}, least eigenvalue {least:.1e}")
    s = sum(x * x for x in m)
    check("1i  the design obeys the proved bound: sum of squares <= val", s <= val, f"1/sum = {float(1 / s):.4f}")

    print("--- 2. Sets that are not antipodal: no solution with 47 or fewer outcomes")
    lst = tails(47)
    for a, L, Y in lst:
        kind = ("Lemma 5" if a[0] == a[1] <= 4 else "Prop. 8(i)" if a[:2] == (2, 1) else "Prop. 8(ii)" if a[:2] == (3, 1) else
                "Lemma 6" if a[:2] == (3, 2) else "Prop. 8(iii)" if a[:2] == (4, 3) else "Prop. 8(iv)" if a[:2] == (5, 5) else "NONE")
        print("      a =", a, " L =", L, " |Y| by flat value:", Y, " removed by", kind)
    kinds = {a[:2] for a, _, _ in lst if not a[0] == a[1] <= 4}
    check("2a  every admissible Hilbert function for n <= 47 is covered by a lemma",
          len(lst) == 32 and kinds == {(2, 1), (3, 1), (3, 2), (4, 3), (5, 5)}
          and [a for a, _, _ in lst if a[:2] == (4, 3)] == [(4, 3, 3, 3, 3, 2, 1)] and [a for a, _, _ in lst if a[0] == 5] == [(5, 5, 5, 4, 3, 2, 1)]
          and [a for a, _, _ in lst if a[:2] == (3, 1)] == [(3, 1, 1, 1, 1, 1, 1)]
          and all(1 in Y for a, _, Y in lst if a[:2] == (2, 1)) and all(set(Y) == {2} for a, _, Y in lst if a[:2] == (3, 2)), f"{len(lst)} cases")
    check("2b  Lemma 5: weight-set count for sl2 on binary forms of degree 12, sizes 2..5 (exhaustive)", lemma_U_combinatorics(5))
    B0 = compressed_multiplication((0, 0, 0), 2)
    B3 = [compressed_multiplication(p, 1) for p in ((1, 1, 0), (1, 0, 1), (0, 1, 1))]
    dets = [minors(M, 3)[0] for M in B3]
    check("2c  Lemma 6: each 3x3 block has corank <= 1 for every conic", all(no_common_zero(minors(M, 2), 2) for M in B3))
    check("2d  Lemma 6: the three 3x3 blocks are never singular together", no_common_zero(dets, 7))
    m5, m4 = minors(B0, 5), minors(B0, 4)
    pairs = list(itertools.combinations(range(3), 2))
    d5 = next((d for d in range(5, 13) if no_common_zero(m4, d)), None)
    check("2e  Lemma 6: the 6x6 block never has corank >= 3", d5 is not None, f"ideal full in degree {d5}")
    pts = [(1, PR - 1, 0), (1, 0, PR - 1), (0, 1, PR - 1)]
    ev = lambda g, p: sum(v * pow(p[0], k[0], PR) * pow(p[1], k[1], PR) * pow(p[2], k[2], PR) for k, v in g.items()) % PR
    two = [no_common_zero(m5 + [dets[i], dets[j]], 9) for i, j in pairs]
    check("2f  Lemma 6: corank >= 2 of the 6x6 block never occurs with two singular 3x3 blocks", all(two))
    check("2f' sharpness: for D = x^2-y^2 the corank is 2+1 = 3, so the bound 3 in Lemma 6 is attained",
          all(ev(g, pts[0]) == 0 for g in m5) and sum(ev(d, pts[0]) == 0 for d in dets) == 1)
    P6 = LEG[6]
    prof = {1: {5: 33, 3: -30, 1: 5}, 2: {4: 33, 2: -18, 0: 1}, 3: {3: 11, 1: -3}, 4: {2: 11, 0: -1}, 5: {1: 1}}
    check("2g  profiles of P6^m, m = 1..5, and P6 ~ 231z^6-315z^4+105z^2-5",
          all(proportional(derivative(P6, k), q) for k, q in prof.items()) and proportional(P6, {6: 231, 4: -315, 2: 105, 0: -5}))
    w, R, A = ring_numbers()
    q33 = lambda x: 33 * x * x - 30 * x + 5
    check("2h  roots w1, w2 of 33w^2-30w+5 in (0,1); P6''' does not vanish there",
          all(q33(x).sign() == 0 and x > 0 and 1 - x > 0 and (11 * x - 3).sign() != 0 for x in w))
    check("2i  Prop. 8(ii): the two rings have different degree-8 amplitudes", (A[0] - A[1]).sign() != 0,
          f"{float(A[0]):.6f} vs {float(A[1]):.6f}")
    check("2j  Prop. 8(iv): R0 > R1 > R2 > 0", R[0] > R[1] and R[1] > R[2] and R[2] > 0, "R = " + ", ".join(f"{float(x):.6f}" for x in R))
    q = 1 - R[2] * R[2] * (R[0] * R[0]).inv()
    check("2k  Prop. 8(iv): R0(1-(R2/R0)^2) > R1 rho1 (squares compared exactly)", R[0] * R[0] * q * q > R[1] * R[1] * (1 - w[0]))
    b3, b1 = cubic_lemma()
    check("2l  Lemma 7: weights 2,3,4 force b^3/18 + 2b = 0, so b = 0 for real b", (b3, b1) == (F(1, 18), F(2)))
    # b = 0: gamma(121,-66,9)+(-1/2,3/2,-3/2) = k(231,-315,105)  -> gamma = -1/13
    g = F(-3, 39); k = (9 * g - F(3, 2)) / 105
    check("2m  Lemma 7: b = 0 forces gamma = -1/13 < 0", -66 * g + F(3, 2) == -315 * k and g < 0)

    print("--- 3. Existence: 48 outcomes suffice")
    check("3a  harmonics fixed by the cube rotations, degrees 0..11", cube_invariants(11) == [1, 0, 0, 0, 1, 0, 1, 0, 1, 1, 1, 0])
    check("3b  exact sign change gives two free orbits, 24 + 24 = 48", exists_48(F("6.0247744093"), F("6.0247744094")))

    print("--- 4. Negative controls: every false variant must be rejected")
    ok, why = certificate_ok(c, 24, full=False)
    check("N1  the certificate does not prove L > 24 (24 lines exist)", not ok, why)
    low3 = dict(H); low3[0, 0, 0] = low3.get((0, 0, 0), 0) - F(14, 100000)
    ok, _, lb, _ = cover(fourier(low3))
    check("N2  the box cover rejects H3 - 0.00014, which is negative somewhere", not ok, f"lower bound {lb:.1e}")
    bad = copy.deepcopy(c); bad["eq"][3][3] += 2 ** c["shift"] // 100
    ok, why = certificate_ok(bad, 23)
    check("N3  one equality multiplier moved by 0.01 is rejected", not ok, why)
    bad = copy.deepcopy(c); bad["blocks"][5]["Z"][1][1] = -bad["blocks"][5]["Z"][1][1]
    ok, why = certificate_ok(bad, 23)
    check("N4  an indefinite matrix is rejected", not ok, why)
    bad = copy.deepcopy(c); bad["eq"].append([8, 4, 0, 2 ** c["shift"]])
    ok, why = certificate_ok(bad, 23)
    check("N5  a relation of degree 12 (not implied by exactness 11) is rejected", not ok, why)
    m2 = m[:]; m2[0] += F(1, 100); m2[1] -= F(1, 100)
    check("N6  identity (3.3) fails for a set that is not a design", not exact_design(X, m2, 10) and identity_gap(c, X, m2)[0] > 1e-6)
    check("N7  Lebedev's 25 lines are not exact in degree 12", not exact_design(X, m, 12))
    check("N8  Lemma 5 count fails at size 12 (two intervals), so the size limit matters", not lemma_U_combinatorics(12))
    check("N9  'corank of the 6x6 block <= 1' is false and is not certified", not any(no_common_zero(m5, d) for d in range(5, 12)))
    l48 = [a for a, _, _ in tails(48) if a not in {x for x, _, _ in lst}]
    check("N10 for n = 48 new Hilbert functions appear, so the list does not prove too much", len(l48) > 0, f"{len(l48)} new")
    check("N11 the 48-outcome certificate fails on a bracket without a root", not exists_48(F("6.0247744094"), F("6.0247744095")))

    good = COUNT[0] == COUNT[1]
    print()
    print(f"{COUNT[1]} of {COUNT[0]} checks passed")
    print("Conclusion with proof.md: no optimal measurement for N = 11 has 47 or fewer outcomes; 48 is attained.")
    print("ALL CHECKS PASSED" if good else "SOME CHECKS FAILED")
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())

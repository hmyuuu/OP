#!/usr/bin/env python3
"""Integer certificate for PC-90133. Standard library only. See proof.md."""

import sys
from fractions import Fraction as Rat
from itertools import permutations
from math import isqrt

if sys.flags.optimize:
    raise SystemExit("Run with Python optimization disabled.")

# A trial point, decimal numerators with denominator 10**4270.
# No digits of it are assumed correct. They are checked by the residual test.
LAMBDA = (
    "51591456424665417112216748625993501893151700566462081663085803108692241336574218"
    "67742434153271681036564979640882516817233253969916802304526455567878660634998750"
    "91420849796730978062612810041356222696719255497537306596352279974214064312514533"
    "75500938570294957485302678015122319946205081407854460795796867835904706987101100"
    "37657619672345142438663761714016853148857171088722052200842923311506495220118902"
    "73484697588878533071046917263890978221070342164551650089340208435548517094681315"
    "18181595416164348303097094505475294037873724358622211205176054228269106152401351"
    "67416845257520282958068870798302723662962040163916823441905437482684483745591185"
    "43619811982886138989943636081170392558393158698486337395436838650223285485597362"
    "25628287255220432570948061084326923153766897783834980498124691419311994111865172"
    "06098112686644054075392490962791790236013031895396782720665879709524322910414056"
    "34306198987050538907725780626901255697086658468641806971411761700563077627030142"
    "80573423546741274722313819041080336623686142889342433872502783747573368455179347"
    "98479444427672021409497387211233215952516097169507707680841688438501508187467412"
    "49128931801933277400417674083491304270241016153742618082898684060917148818050461"
    "49843795675659817448160952049024125799552391197705415327258798065465388873530927"
    "81915586565527967431044290356709958802096679105318025810537077171268424942343886"
    "82322781914125427317056316948362521339195623755144842536861050789821280266699034"
    "77888717532392628470913465243133207155481386570485939383423881348895516513585557"
    "10311155383916131901773429105779998233595504978919534990320514756559332390833872"
    "28042918760743025763347647956741640591170413139648883887951708786978497118855337"
    "00792236226631704013914333289201734073712552590004344987792253962185374358973135"
    "82973428539837077091707423422345411841634240662974086207038022182909722450520192"
    "50359630576740052678922139343893626845091152315118857951937982536296245157647711"
    "28794620084686275036880381993457948707713910895975244951044537980347204647020086"
    "20966768099572016399890688464525153007281700439863868089719856216800828849990822"
    "92001182774643901583035147226112919758077370692258855050780422948657499247825543"
    "38374209412263098588573460587466175229369837136730993245307022710427144076627709"
    "07138663904570312589264951583646294261458813658110132194260109572007891444651944"
    "81386316130584888749764771271279503388951456986893896111226227419770304948288504"
    "46393142880951662599998025055692655671856184276107957038027962212680356645726276"
    "00426921675707217791343527925802302827015641460368359231780954816255445669639817"
    "28319778473675635951016983270417440383560809662943471959393167517659571393582612"
    "46907529283886250796503079928030689928050242676833846052534844867618515691151785"
    "56107723662968265387698761747074335402048910998814273572457988730165859083653438"
    "21760274242077878718428501123201626005841585611234081316498453209861099434300999"
    "58124961403829157325172951319041569624930820032750149764012766729485268397532235"
    "32042379759056262337791233785337217679868967109325039628245766033075496176175783"
    "22813118271432529952889026858625263785016742832438799564395471740497745776008713"
    "39340204048882866739957645438977206189109039439433696283102804603089792000529611"
    "27362549710365026976069777956861874527449665725535191230087481998898871648372802"
    "50976498187212425910251522178466868599118336948760619139720471864968844513443210"
    "92887002034071877928084421446125655299040969626262237816955814562171144085996387"
    "39746739821443245934153361894371249218114567180788657027825598053205042397043212"
    "90810626787436655063521849688645595928498061627894594172787765665868281508041241"
    "58199197641460033070290185181579323163149826755828465834414413457225946268608650"
    "85343939016634148970485913737563835308162321375695983244939164662928568087397881"
    "23542769401542648892154441403311824391352029061513102405421773629204626511214408"
    "85952143704733543887350690394697960609789046958812916100125360023079252144225878"
    "77432633025665584791394278833017897059016479759763431605427649213504037020923082"
    "93920674624985385235169824631469917826672652728602002659100221124985993808514351"
    "22291065926390764523211613654343449866592950001899409533434498684789820688464083"
    "80797544187613146431045825466494196038966075528559960668577632876323858739847916"
    "0172509865324856890846732592857"
)
KAPPA = (
    "17374463104301278602123189595281313159098300096443178374861556778799113702452451"
    "75094506953522606443357610872669509013998563811856567167760013573779462832817567"
    "02864539108380873812264681047166328235878725985852062344620026756728248876875743"
    "94106165941903895347690322693386004283977972117526660251108649743678088491769213"
    "38166067333961603580298353274213522515442959966094515868521770354967574956385424"
    "99081147592270236338831875762639652470297592650189851605981499863682040166835809"
    "05007093722311044687101437412426422639440453840351109545076385480744860363348713"
    "81489207576293222996620675169955357278457255016877711281578378976849186754401297"
    "16543174289357217294896593407788803146068932160585425933616305507875271276123170"
    "95748544752771103819952252830277082828170171910241908910540949969189014680981676"
    "71558631840046903885288325741398205291500585330463206856467349164513369989245746"
    "15639959342133019639113641835023152721028344721531000961859839136601300045348300"
    "99702026336342350452230662552302934118503717334649175109691447589772919997193240"
    "70721203065191048110608090786383461883253804830495035058564479009628422443363172"
    "45487656194555474701875399573990509373722493095471096060036734630847588627744236"
    "19912853989627390240522566771853726329850914230897952963549026190996401506078717"
    "09269584432095180470063445607250281021075495596352721445637739844125460578115256"
    "54780408620521015549378146224574692153926367872883899021022805104657232747479879"
    "46567137915105983889261927635532955792205944719547624772199265626936505603871080"
    "05296834709757718410445489854358325343858061999514522233372902138047848646749627"
    "76419830006310802971341127149987559359260558946397340808102574393003151629322361"
    "48972039106973871481861092994685192499217994896375310762718314177584932121076510"
    "47606571100150967654149590943524552953141647161025929568756747693127130290224400"
    "23754486288996157052571095398772954982623883114410607672502073257026368428072863"
    "09406244521970017278014269539291673517451964912061306620250114064380289315174564"
    "35765066288275182193343848883615360151848217522137609735238841605866169192442592"
    "64143924360219215616305014332575901247550391031467858880080336459570892706235759"
    "63515763723460835936061329881933898500219835012466268390160483369789590200261099"
    "64012969383559669686364092518421831667907807008345258147423452226053381030207944"
    "34768978665949693283323160729384762900996560183540071558663831033658134850837429"
    "46213511477003978867763325052261065811812909981255155116362989496706455191011624"
    "81143497573515194203988619488330650585004433155285036716246010453774498929321437"
    "54038590144165131757950878904365125627076770179606179329775875496479227056426423"
    "05623642240327428004431474606096043727289529224790658854814064654707833863879349"
    "92486024100279032233775779355732725310577475820479970794181420701924219957340150"
    "39007733071315572281051735945525694320230239672102726352273787313012247662648437"
    "98165743456287598369241312241715696667908070175665729428321631025812091927145929"
    "43496317081928361925220429614354936054048714343797612217418835781249144288468528"
    "87810129346996559747120631566339023112573892241978139717068011917112701164002075"
    "36748479279088271873258310145930640618856998407571265409163460779748793201748686"
    "46522970462523964784761894423421497633742721175378100468988893308681634530656254"
    "07213011558571314382161208313130723363846948493992268024724423153935796307441846"
    "84138324659850864163850619899246881709664361930094286057707087485721380460308162"
    "09489883375690799933903177675125967321325798872492599191012070209880164877634488"
    "67698623141456896997965121279284941213799120423518729242470441975623085391527165"
    "79089785033874922936400861177664046956168483383658540852680897570898876434747758"
    "23318654977735738884327339065941126160340522992674101557565305099837184612522504"
    "39681200914367792355555633286113753829544237695307039492217300798390813136075502"
    "48454160270052870852730835041415072496898935672659133095888479503630229251491807"
    "29739941286202031229807455639842451885945407315828126674233873533778174756629704"
    "05737998353556088341612508957185512957516876245968080964411173289491915555178351"
    "07261509335974409256669392752423835875131864626102445958819935920284309935533347"
    "57525123217862928928171442129924934387559754579452716143149340910951149750982989"
    "73070179958452955409019412482516"
)
BITS = 14100
Q = 1 << BITS
N = 5400
TOL = 10**4180  # residual tolerance = 1 / TOL
SCALE = 10**4180


def check(test, why):
    if not test:
        raise ArithmeticError(why)


def analytic_checks():
    """Finite algebra from Sections 2-4. No special-function evaluations."""

    # Follow the azimuthal order through each word from right to left.
    # Net-zero words are polynomials of degree <=4 in each of (m,lambda).
    def sum_words(letters, m, lam):
        total = 0
        for word in set(permutations(letters)):
            value, j = 1, m
            for step in reversed(word):
                if step == "Z":
                    value *= j
                elif step == "+":
                    value *= j * (j + 1) - lam
                    j += 1
                else:
                    value *= -1
                    j -= 1
            total += value
        return total

    for m in range(5):
        for lam in range(5):
            a = sum_words("ZZ+-", m, lam)
            b = sum_words("++--", m, lam)
            check(a == -12 * m**4 + (12 * lam - 10) * m * m + 2 * lam, "two Z words")
            check(
                b == 6 * (lam - m * m) ** 2 - 4 * (lam - m * m) + 6 * m * m,
                "no Z words",
            )
            check(
                4 * m**4 + 2 * a + b
                == -14 * m**4 + (12 * lam - 10) * m * m + 6 * lam**2,
                "diagonal D",
            )

    m = Rat(15, 2)
    check(Rat(7, 6) - Rat(31, 6) / m**2 - 18 / m**4 > 1, "Delta lower bound")
    check(4 * (m + Rat(3, 2)) * (m + 1) * (m + 2) * (m + 3) < 10 * m**4, "B bound")
    check(
        sum(1 / ((m - i) * (m - i + 1) - 6) for i in (1, 2, 3)) < Rat(112, 1000),
        "A logarithmic derivative",
    )
    check((m * m + 18) / m**4 < Rat(24, 1000), "Delta variation")
    check((Rat(136, 1000) / 6) / (1 - Rat(5, 9)) <= Rat(6, 100), "tail variation")
    m = Rat(9, 2)
    check(Rat(7, 6) * m**4 - Rat(31, 6) * m * m - 18 > 355, "Delta_1")
    check(
        Rat(1, 355) + Rat(3, 1000) * (Rat(153, 4) + 2145 * Rat(6, 100)) / 355
        < Rat(45, 10000),
        "r_1 variation",
    )
    check(Rat(33, 4) + Rat(315, 2) * Rat(45, 10000) < 9, "H variation")
    leading = -Rat(17, 45) + Rat(20, 315) * (Rat(25, 6) + Rat(1, 18) * (Rat(33, 4) + 1))
    check(leading < -Rat(8, 100), "leading derivative")
    z = Rat(1, 6)
    s = Rat(9, 2) / (1 - z) + 3 * z / (1 - z) ** 2
    ds = Rat(9, 2) / (1 - z) ** 2 + 3 * (1 + z) / (1 - z) ** 3
    tail = Rat(4, 3) * (Rat(45, 10000) * s + Rat(3, 1000) * Rat(6, 100) * ds)
    tail += Rat(5, 3) * Rat(3, 1000) / (1 - z)
    check(tail < Rat(46, 1000) and 40 * (-leading - tail) > 1, "inverse bound")
    print("Quartic diagonal identities and rational stability bounds passed.")


def up(a, b):
    """Ceiling of a / b, for positive b."""
    return -((-a) // b)


def trial(decimal_numerator):
    # Short chunks also work with Python's integer-string conversion limit.
    v = 0
    for i in range(0, len(decimal_numerator), 100):
        block = decimal_numerator[i : i + 100]
        v = v * 10 ** len(block) + int(block)
    return (v << BITS) // 10**4270


def radial(L):
    """Enclose the finite backward radial recurrence d, in units 1/Q.
    Return G^d_N,...,G^d_0. The projective error is accounted for separately.
    """
    lo = hi = next_lo = next_hi = Q
    values = []
    for j in range(3 * N + 1, 0, -1):
        v = (2 * j + 1) * (2 * j + 3)
        p = v * Q - 4 * L
        # d[j-1]=(d[j]+p/(v*Q)*d[j+1])/2, possibly p < 0 at j=1.
        a, b = (next_lo, next_hi) if p >= 0 else (next_hi, next_lo)
        prev_lo = (lo + ((p * a >> BITS) // v)) // 2
        prev_hi = up(hi + up(-((-p * b) >> BITS), v), 2)
        if j % 3 == 1:
            values.append(
                (
                    (2 * j + 1) * (4 * prev_lo - hi) // 6,
                    up((2 * j + 1) * (4 * prev_hi - lo), 6),
                )
            )
        next_lo, next_hi, lo, hi = lo, hi, prev_lo, prev_hi
    check(len(values) == N + 1, "radial order count")
    return values


def residual(L, K):
    """Enclose H and the finite sum with G^d. Pair endpoints are scaled by Q."""
    check(15 * Q <= 4 * L <= 24 * Q and K >= 0, "trial outside spectral strip")
    values = radial(L)
    L2, L3 = L * L >> BITS, L**3 >> (2 * BITS)

    def delta(m):
        # 96 Q (kappa - D(m/2)), rounded out using floor(Q lambda^2).
        v = 96 * K + 7 * m**4 * Q - 4 * (6 * L - 5 * Q) * m * m - 48 * L2
        return v - 48, v

    rlo, rhi = 0, up(Q, 6)  # tail r[N+1]
    slo = shi = 0
    for k in range(N, 0, -1):
        m = 6 * k + 3
        x, y, z = (t * (t + 2) for t in (m - 6, m - 4, m - 2))
        # P = (x-4 lambda)(y-4 lambda)(z-4 lambda).
        v = (
            x * y * z * Q
            - 4 * (x * y + x * z + y * z) * L
            + 16 * (x + y + z) * L2
            - 64 * L3
        )
        plo, phi = v - 64, v + 16 * (x + y + z)
        if k == 1:  # transport |r_1| = -r_1
            plo, phi = -phi, -plo
        d0, d1 = delta(m)
        b = 48 * (k + 1) * (m + 2) * (m + 4) * (m + 6)  # 96 B_k
        w = (m - 4) * (m - 2) * m
        d0, d1 = w * (d0 + b * rlo), w * (d1 + b * rhi)
        check(d1 >= d0 > 0 and phi >= plo > 0, "ratio signs")
        # -96 A_k = 6 k P / w
        rlo, rhi = (6 * k * plo << BITS) // d1, up(6 * k * phi << BITS, d0)
        g0, g1 = values[N - k]
        a, b = g0 + slo, g1 + shi
        check(b >= a > 0, "nested sum sign")
        slo, shi = (rlo * a >> BITS), -((-rhi * b) >> BITS)
        if k != 1:  # multiply by -r_k at every stage
            slo, shi = -shi, -slo
    g0, g1 = values[N]
    d0, d1 = delta(3)
    return (d0 - 15120 * rhi, d1 - 15120 * rlo), (slo + g0, shi + g1)


def magnitude(interval):
    a, b = interval
    check(a <= b, "reversed interval")
    return max(abs(a), abs(b))


def validate(h, f):
    # H uses scale 96 Q.  F uses Q, with 0 < C <= 1 and absolute
    # error at most 101 m_N / 6^N relative to C times the finite sum.
    check(magnitude(h) * TOL <= 96 * Q, "H residual")
    power = 6**N
    check(
        (2 * power * magnitude(f) + 101 * (6 * N + 3) * Q) * TOL <= 2 * power * Q,
        "F residual",
    )


def spectral_certificate():
    L, K = trial(LAMBDA), trial(KAPPA)
    h, f = residual(L, K)
    validate(h, f)
    print("Ground-state test: N =", N, "  fixed-point bits =", BITS)
    print("Both infinite residuals <= 10^-4180.  |lambda_1 - L/Q| <= 40*10^-4180.")
    # A shift by 1/1024 in kappa changes H by exactly this much if
    # the supplied continued-fraction enclosure is kept fixed.
    shift = 96 * Q // 1024
    try:
        validate((h[0] + shift, h[1] + shift), f)
    except ArithmeticError as err:
        check(str(err) == "H residual", "unexpected negative control failure")
        print("Negative control: rejected a shifted first row.")
    else:
        raise ArithmeticError("negative control accepted")
    return L, K


def least_denominator(lower, upper, scale):
    """Find strict determinant-one neighbors bracketing the closed interval."""
    a, b, c, d = 0, 1, 1, 0
    while True:
        if (a + c) * scale < (b + d) * lower:
            steps = (b * lower - a * scale - 1) // (c * scale - d * lower)
            a, b = a + steps * c, b + steps * d
        elif (a + c) * scale > (b + d) * upper:
            steps = (c * scale - d * upper - 1) // (b * upper - a * scale)
            c, d = c + steps * a, d + steps * b
        else:
            break
    check(b > 0 and d > 0 and b * c - a * d == 1, "neighbor determinant")
    check(a * scale < lower * b and upper * d < c * scale, "strict neighbors")
    check(lower * (b + d) <= (a + c) * scale <= upper * (b + d), "missing mediant")
    return a + c, b + d


def fraction_tests(L, K):
    s = SCALE
    t = isqrt(((Q + 4 * L) * s * s) // Q)
    b = (t - s) // 4
    l, k = L * s // Q, K * s // Q
    cases = [
        ("beta", b - 5, b + 6),
        ("2 beta", 2 * (b - 5), 2 * (b + 6)),
        ("2 beta + 3/2", 2 * (b - 5) + 3 * s // 2, 2 * (b + 6) + 3 * s // 2),
        ("lambda", l - 40, l + 41),
        ("kappa", k - 480, k + 481),
    ]
    print("The following q minima refer to the stated closed intervals.")
    for (name, low, high), threshold in zip(cases, (5643, 5138, 3074, 1206, 216)):
        check(0 < low < high, "interval order")
        p, q = least_denominator(low, high, s)
        check(threshold * 10**2086 < q < (threshold + 1) * 10**2086, "minimum q")
        print(
            name,
            ": ",
            threshold,
            "*10^2086 < minimum q < ",
            threshold + 1,
            "*10^2086",
            sep="",
        )
        if name == "beta":
            check(low // 10**4060 == high // 10**4060, "beta prefix")
            print("beta starts with 0." + str(low // 10**4060))
            print("Minimum q for the beta interval =", q)
            print("Numerator attaining that interval minimum =", p)
    return b - 5, b + 6


def short_rows(B):
    """Choose elementary row operations on B by approximate orthogonalization."""
    n = len(B)
    F = 1 << 96
    shift = max(0, max(abs(x).bit_length() for row in B for x in row) - 100)
    T = [[x >> shift for x in row] for row in B]
    mu = [[0] * n for i in range(n)]
    norm = []
    for i, u in enumerate(T):
        for j in range(i + 1):
            raw = sum(a * b for a, b in zip(u, T[j]))
            val = raw - (sum(mu[i][k] * mu[j][k] * norm[k] for k in range(j)) >> 192)
            if j == i:
                if val <= 0:
                    raise ArithmeticError("insufficient guard bits")
                norm.append(val)
            else:
                mu[i][j] = (val << 96) // norm[j]
    i = 1
    budget = 100000
    while i < n:
        budget -= 1
        check(budget > 0, "row search stalled")
        for j in reversed(range(i)):
            v = (mu[i][j] + (F >> 1)) >> 96
            if v:
                B[i] = [x - v * y for x, y in zip(B[i], B[j])]
                for k in range(j):
                    mu[i][k] -= v * mu[j][k]
                mu[i][j] -= v * F
        p = i - 1
        x = mu[i][p]
        h = norm[i] + (norm[p] * x * x >> 192)
        if 4 * h >= 3 * norm[p]:
            i += 1
            continue
        B[p], B[i] = B[i], B[p]
        mu[i][:p], mu[p][:p] = mu[p][:p], mu[i][:p]
        y = mu[i][p] = x * norm[p] // h
        norm[i] = norm[i] * norm[p] // h
        norm[p] = h
        for j in range(i + 1, n):
            t = mu[j][i]
            mu[j][i] = mu[j][p] - (x * t >> 96)
            mu[j][p] = t + (y * mu[j][i] >> 96)
        i = max(1, p)


def polynomial_test(low, high, degree, digits):
    bits = 13872
    M = 1 << bits
    check(0 < low < high < SCALE and (high - low) * M <= SCALE, "power radius")
    A = [M]
    for _ in range(degree):
        A.append(A[-1] * low // SCALE)
    # Row 0 represents (q,p_1,...,p_d) = (1,0,...,0).  The others
    # represent minus the remaining coordinate vectors.
    B = [A] + [
        [M * int(i == j) for j in range(degree + 1)] for i in range(1, degree + 1)
    ]
    check(bits % 24 == 0, "block length")
    for _ in range(bits // 24):
        for row in B:
            check(row[0] % (1 << 24) == 0, "nonintegral rescaling")
            row[0] >>= 24
        short_rows(B)
    # All decisions in short_rows are untrusted.  Every row change there
    # is a swap or integer shear. Now test the simultaneous approximations.
    worst = 0
    for row in B:
        q = row[0]
        check(
            all((q * A[j] - row[j]) % M == 0 for j in range(1, degree + 1)),
            "simultaneous approximation integrality",
        )
        worst = max(worst, sum(map(abs, row[1:])) + degree * (degree + 1) * abs(q))
    check(2 * worst * 10**digits < M, "weak polynomial certificate")
    print(
        "degree <=",
        degree,
        "and height <= 10^" + str(digits),
        "give |P(beta)| > 10^" + str(digits) + "/2^13872 for P nonzero.",
    )


def main():
    analytic_checks()
    L, K = spectral_certificate()
    low, high = fraction_tests(L, K)
    for degree, digits in [
        (2, 1390),
        (3, 1042),
        (4, 833),
        (6, 594),
        (8, 462),
        (12, 318),
        (16, 243),
    ]:
        polynomial_test(low, high, degree, digits)
    print("PASS. These are finite exclusions. Irrationality remains undecided.")


if __name__ == "__main__":
    main()

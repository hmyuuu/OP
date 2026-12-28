#!/usr/bin/env python3
"""Certified check for the PC-90121 challenge (single-threaded, offline, needs only numpy).

Claim under test: the success test printed on the card ("achieving T <= T_target per tier ...
and improving upon the current challenger") is met by the card's own challenger schedule after
the one-line edit  dt -> max(0.02, 0.9999*dt).  No optimization is involved.

How the numbers are certified
* Durations and control bounds: exact rational arithmetic (fractions.Fraction) on the decimal
  strings of the pinned JSON files.
* Fidelities: full 2^N state propagation with a proved error radius.  In a segment write
  H = c*I + A, with c the midpoint of the diagonal of H; c only changes the global phase.
  |A| (entrywise) has 2-norm at most a = max|diag A| + N*Omega/2.  The segment is cut into
  steps h with a*h <= 1 and each step uses the Taylor polynomial of degree J = 20.
  Per step the 2-norm error is at most
     truncation  e/(J+1)!   +   rounding  e*(g(K) + g(2J)),   g(k) = k*u/(1-k*u), u = 2^-53,
  because every Taylor term is one more application of |A|h/j with at most K = 64 roundings per
  output entry (this count includes the roundings of the stored coefficients).  Exact steps are
  unitary, so step errors only add.  If the total error is r, |F_exact - F_computed| <= 2r+r^2+1e-14.
* cos and sin of the pulse phases come from integer fixed-point Taylor series (no libm).
* The N=4 tier is recomputed with 160-bit integer fixed-point arithmetic as an independent test
  of the error radius, and every fidelity is recomputed by dense diagonalization.
Exit status 0 only if every claim holds and every negative control fails as it should.
Optional: --compare CHALLENGER.json ACCEPTED.json checks the embedded arrays against the files.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import hashlib
import json
import math
import sys
import time
from fractions import Fraction as Q

import numpy as np

# Tier table exactly as printed on the card (equal to instances.json, commit f4895731).
TIERS = [
    dict(id="tier1_ghz4_ideal", N=4, V1=Q(20), Dmax=Q(5), Kmax=24, Ttar=Q("10.80"), Fmin=Q("0.9999"), eps=Q(0), Rmin=Q("0.9999")),
    dict(id="tier2_ghz6_blockade", N=6, V1=Q(15), Dmax=Q(5), Kmax=36, Ttar=Q("19.20"), Fmin=Q("0.9995"), eps=Q(0), Rmin=Q("0.9995")),
    dict(id="tier3_ghz8_robust", N=8, V1=Q(12), Dmax=Q(6), Kmax=64, Ttar=Q("41.60"), Fmin=Q("0.9990"), eps=Q("0.02"), Rmin=Q("0.9950")),
]
DTMIN = Q("0.02")
CARD_T = [Q("7.961272"), Q("19.193994"), Q("40.307885")]
CARD_SUM = Q("67.463151")
CARD_F = [("0.99991295", "0.99991295"), ("0.99951699", "0.99951699"), ("0.99902004", "0.99583935")]
ACC_T = [Q("7.914193"), Q("14.455842"), Q("29.597047")]
ACC_SUM = Q("51.967082")
BASELINE_T = [Q("13.50"), Q("24.00"), Q("52.00")]
SHA = dict(challenger="c0f51198ec910fc6f0d61b67f22a544acc0cf56536d4bdf6996cc9d52aa09264", accepted="2dfccf28ba67b854f1f462c5fc5275de9ca9fee27d95fde3ea1110042c6d9918")

# Data: [dt, omega, phi, delta] per tier, decimal strings copied from the pinned files.
# CHALLENGER: radiatus-generis/rydberg-ghz-transfer @ f4895731, challenger_submission.json (Apache-2.0)
# ACCEPTED:   QingyunQian/OpenProblemHunter @ 3ab8ce81, .../static-radius/submission/submission.json (issue #2081)
CHALLENGER = {
    "tier1_ghz4_ideal": (
        "0.026087677127689522 0.03247052240892449 0.06403133278062863 0.08476270554754015 0.024409217982368295 "
        "0.09349421115379161 0.6580045725517918 0.31322954444413165 0.8620237749813427 1.0664774627484301 0.9912367187131728 "
        "0.5839584336073284 0.9004568425958783 0.5324705645916877 0.16084104358863288 0.6433299549864913 0.26688313005064773 "
        "0.20852528266609913 0.20171851276523362 0.02862618569855236 0.037466013868598345 0.11796563588534206 "
        "0.028443261213508056 0.034358957218255146",
        "1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0",
        "-0.35749709332181645 -0.3124093263465957 -0.2522759040158129 -0.22550156970805801 -0.1968495522526541 "
        "-0.16081343937602233 -0.12111794372389406 -0.002249300325196657 0.04159244992892974 0.2245204663743583 "
        "0.27415805614977895 0.1380180050033828 -0.05704911671378943 -0.27089070928525816 0.9343484710491365 2.3134873665379816 "
        "1.2594931884100289 0.379846786022775 -0.3938759299057102 -0.2278218146272244 -0.12316044104299939 -1.0458833544540362 "
        "-1.2615670798282432 -1.3135397235589317",
        "-2.1401973841729793 -1.5516774253990349 -1.1595432132714698 -0.5036475626693281 -0.3552561308007631 "
        "-0.18437349294190028 0.35208489928781866 0.18357355096725952 0.8601400818122847 1.1699816285517692 0.372754827461019 "
        "0.11518866039441068 -0.15462771175141618 1.4646888023201476 0.9309270575134487 -0.23679578556805525 "
        "-0.1564113387639738 1.0589785559353575 1.26942580542592 2.5184787206362604 2.10952431433924 1.7130418744258094 "
        "2.0151013303181298 2.911881224113306",
    ),
    "tier2_ghz6_blockade": (
        "0.02 0.5125232959449971 0.02 0.08905611316021604 0.5995920757369981 0.09282935544156262 0.4897927289032901 "
        "0.7144911773585988 0.40090674337456683 0.6614056796479191 0.2635284831871705 0.09830607040491594 0.16620106881157973 "
        "0.2832473728403853 0.6238587555513292 0.8145390290829103 1.0222413651016957 1.0480047633475216 0.8785374830023781 "
        "0.6873650793347154 0.6926355420618803 0.7316053200766092 0.34543212730055917 0.18143358254317785 0.7564904606762322 "
        "0.4520848520197224 0.4248091930070334 0.5090695297475352 0.7287982471368898 0.6457152084867666 0.9189505389811524 0.02 "
        "1.2989992216552302 0.8437147525459818 0.6097326608378228 0.5480959758765173",
        "0.999992426676692 1.0 0.9032109203614612 0.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 0.993778311925785 1.0 1.0 1.0 1.0 1.0 1.0 "
        "1.0 1.0 1.0 1.0 1.0 1.0 0.36091028387549845 0.5226897687007002 0.9999930993217364 1.0 0.9999218933635469 1.0 0.0 1.0 "
        "1.0 1.0 1.0",
        "0.5670726811774349 2.038454149383206 0.8080906339357949 -0.025414523898559693 -1.4270709270454287 -0.23524476122290983 "
        "-0.47381610611819136 -0.5879684930103153 -0.8419444267174514 -0.38999238075425247 0.20039596770296297 "
        "0.286928303730142 0.03106691583507004 0.0013907683776102076 -0.13178609496681082 0.28706023681205606 "
        "0.10536641350213527 0.0994776009783851 0.04680153963880773 -0.3459408778447264 -0.25820087248671975 "
        "-0.0922428971436875 0.23599498234850724 0.1649641234873287 -0.30578095214366874 -0.9575473922822688 1.269928201472343 "
        "0.11338792653249463 -0.5869579787059163 -1.8189127223283177 3.119897583603991 -0.1902636929344621 2.276347987341703 "
        "1.6571850753767503 0.9826800618644098 0.17860768735307753",
        "-1.4276081967756455 -1.7284433590182704 -2.213549936366235 -2.577749149829686 -3.1355417445055487 -1.4518788144624801 "
        "-1.4308250189935658 -1.1694943101639532 -0.11832506721098111 0.9132369056305092 0.15551375624141614 "
        "-0.23000647079589812 -0.5152716968631136 0.14607661987091608 0.4153071929909474 0.6400905549603286 "
        "0.059038934017733004 0.8523213447954178 0.3597970546299675 0.3423563232421139 1.291694165369258 1.0986424298924635 "
        "1.0557362422655603 1.5875794896454436 1.1575998424728917 1.1891435845875487 1.6677612431169269 0.786641684527675 "
        "1.3143759914880335 2.1013359791893196 2.1657930790337936 3.9617472243786342 0.27691239843062965 1.3215972945603223 "
        "4.159305818309959 3.207004108640003",
    ),
    "tier3_ghz8_robust": (
        "0.02035170296084906 1.0929055782282477 0.9768088432712337 0.9942081506278875 1.0275341090275452 0.6368223064513914 "
        "0.9387298144281996 1.0221455797332386 0.7018333729121213 0.8193488871350573 0.6527782902151232 0.6742324037977402 "
        "0.8205952107746268 0.9771786271447361 1.411062384384753 0.02348612021784592 1.2338100861455759 1.1627477956989465 "
        "1.4572095904183477 1.0431635578384544 0.35119691912686557 1.2892521075923202 1.1984350024729558 1.6981668111155872 "
        "1.3137875344350198 0.25326583715369055 1.5979462717550936 0.07603642189978715 0.9868525641842548 0.8472608672562748 "
        "0.5693473218563544 0.5689972819546399 0.33269234844051987 0.7473663682226487 1.2611060803580807 1.2271940526194438 "
        "0.3034698660564217 1.8205688483454976 0.3851237172858575 0.758781218784643 1.1325182917535448 0.8166548393895127 "
        "0.6657178217561748 0.8026485218926 0.9935617259909201 0.3845912067663595 0.21839289953094718 0.02",
        "0.3822306826395167 1.0 0.09690456317529142 0.9972677208499273 0.06244146844440895 0.9589236028803921 "
        "0.9239309928628031 0.07568642828719868 0.9999854099651407 1.0 0.9999923418721177 0.5375289005647441 0.9540319013450911 "
        "1.0 1.0 0.9898435922244861 1.0 1.0 1.0 0.9951708864846613 0.7999342171876057 0.9746430769631137 1.0 1.0 1.0 1.0 1.0 "
        "1.0 1.0 1.0 1.0 1.0 0.009260066177260927 1.0 1.0 0.9751851256783614 0.9033581402164496 0.9605629149956723 "
        "0.01297663901655741 0.9081983367054066 1.0 0.9738302343125042 1.0 0.9960497637020389 0.0039558427487405125 "
        "0.9951188686796656 1.0 0.052774384292434535",
        "-0.06084196805483755 0.5350515633271828 0.23687783536026785 0.46075935029811044 0.22075608282636283 "
        "-1.3796914294848481 0.8047971465421959 0.41222338364214517 -1.1297913949546645 -0.3728310615381396 0.3669363748772887 "
        "-0.005840921631082185 -0.9503701563230447 -0.32521869240108847 0.14491121656607042 -0.04751706253664478 "
        "0.5613268311990995 0.11974844880729174 -0.29862330443184426 0.79392084672061 0.13323151524524324 -0.593357888613494 "
        "0.2562691635354639 0.11254221492364946 -0.07259217309786381 -0.0518965940251066 0.17343309214814218 "
        "0.13686874216483202 -0.40701341486092435 -0.14184611949111758 -1.2062725148191416 -1.919818096375244 "
        "0.42070558512148937 1.600858142138355 0.651121169417288 0.11152136345933306 -0.011137952268462037 -0.28845403930272884 "
        "-1.0242152056973772 1.758131619562267 0.21884525433191282 -1.6167718173973846 1.8826975404537833 -0.40409042056235744 "
        "0.07178199123213069 0.8843699655520236 -0.48623706810432044 -0.27525714345932073",
        "-2.4445820182186697 -1.116519058627252 -2.787885981060572 -1.3481505808425809 -3.206909014362287 -2.1911224231332262 "
        "-1.142560721069291 -2.6502168786287066 -1.9271110238374765 -0.8857488458831556 -0.9447293393984142 -1.5208373577318204 "
        "-0.8496271136975765 0.7569515504493723 -0.5770260845986918 -0.3142168731371984 0.021675752275962565 0.5205800481456847 "
        "0.46652820870297756 -0.7642874131923472 -0.9973951889559615 -0.43405272100049536 -0.5530049008072314 "
        "0.6659637280788362 -1.8109838166973726 1.29613742613648 2.3601930606559365 0.6855996186794656 0.9661756931745946 "
        "1.195359765629754 1.5163787368082355 2.5548128409111963 4.245554304655321 2.090891806814026 1.023326105577778 "
        "1.1876752001130548 1.712360290017081 2.2274983560112176 3.283872061934557 1.0097086722686506 -0.40756748588542147 "
        "3.5848037264888015 2.3661773829423605 1.5759011450275937 2.8024605513125502 2.1346890511917906 1.81193817216015 "
        "2.7980358314933675",
    ),
}
ACCEPTED = {
    "tier1_ghz4_ideal": (
        "0.02069562715805933 0.28362673241299285 0.30568547656691414 0.330895451375538 0.5366267644489316 0.4768122312962979 "
        "0.48236862436907285 0.3244622755945076 0.5296980121579653 0.509647751656079 0.46964544715219225 0.26565980126955085 "
        "0.5534257991176662 0.5794352854277632 0.042407026440298916 0.09565966465124418 0.18487061367126986 0.2932047861986257 "
        "0.3044810684208038 0.3795722732639692 0.581971315374861 0.2075318680948597 0.08335097483005809 0.07245822813659182",
        "1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0",
        "-0.15791003414428406 -0.1570648766362548 -0.10432800921940233 -0.028548345225979155 0.012139968139530222 "
        "-0.014307801265360798 0.00455559968412933 0.11336378114259205 0.21278562886991859 0.14641604185191825 "
        "0.18972692263867108 0.05696242735229351 -0.05833779984952514 -0.09654154077185106 -0.18744362586090313 "
        "-0.2016497697434727 -0.12666468909717343 -0.5055399921883246 0.2110157584310981 0.5406934348257351 0.208693443320088 "
        "0.013622904417460724 -0.23985793157139446 -0.6128919412250453",
        "-0.7920707452198877 0.003947306501917614 0.14915992605114733 0.22719499294113835 0.5854104269507807 0.9933655162297911 "
        "1.263475594981083 0.8512093152374982 1.0452097851309101 0.5319536098110655 0.11045062784441104 0.6989910794419447 "
        "-0.23750772240438264 -0.22410695446392662 0.41589267266262725 1.0820414126777056 0.6427097291324358 5.0 5.0 "
        "-2.3620559091798876 -3.020126118101373 1.0853270010272096 0.4822781361646901 1.575849425815934",
    ),
    "tier2_ghz6_blockade": (
        "0.055987123078023164 0.5085553321250295 0.5839609691594531 0.2601882239903836 1.065121089550276 0.5588077797694777 "
        "0.1363650890957387 0.3888179648190082 0.4242805374190795 0.47982885135866193 0.4329216902797912 0.6266593687829562 "
        "0.5632180694928789 0.25285686976305727 0.7643968849755581 0.6914737773129164 0.6153018398698188 0.6272062831080122 "
        "0.8693450539316311 0.6630766643532189 0.7299036650693963 0.45940772215278636 0.4142639952979613 0.3008259739085325 "
        "0.049464491869644814 0.026039892418191636 0.03543946087468852 0.19752942980003663 0.2221636022466233 0.02000001 "
        "0.04376868486656681 0.1330970147769425 0.32594651693327703 0.3005016833240136 0.5059743180991545 0.1231460229939529",
        "1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 "
        "0.08798108444215828 0.0 0.0 1.0 1.0 1.0 1.0",
        "0.6340590188225415 0.7052491269422969 0.5137719086465724 0.8272946133662051 1.0279001179632257 0.8579824082830507 "
        "1.0512822591433721 1.0889668045083196 0.7613713421909241 0.2027771144843773 0.2971473659092476 2.0133690421129478 "
        "1.3586582086178183 2.6066874770894826 3.057769201624467 -0.06170986598975148 -1.6113017687677267 -1.6279797038801964 "
        "-1.5158348145723002 -1.3655670974137122 -1.383548587443686 -1.2506641147374307 -1.005533741010475 -1.3613467722522437 "
        "-1.6109463485717825 -1.7801817729486284 -1.9965491240926838 -2.240960266296188 -2.18586073276116 -0.5448200403367509 "
        "-0.10476398928564334 -0.1305436853986075 0.20990233187873564 -0.6386234142634732 0.06531645101540962 "
        "-0.7113073418854703",
        "-1.1007867034728813 -1.207820135295884 -1.704724125591394 -2.6320617899354115 0.3697990880132924 0.337172255839744 "
        "-0.6439696836509338 1.9118908901248866 2.024539762602648 1.7644881139126845 -0.44188927248250387 -0.7144724726879529 "
        "5.0 2.3979775249100137 -0.7764533041764128 4.818019286381799 -0.23622302458301386 -1.098988058460553 "
        "-0.818433961761608 -1.1482206410037425 -1.090287837981137 3.6110456266673827 -2.234766806459341 -1.0310863061318505 "
        "-1.3387135730270017 0.7126942968492684 0.50331980213049 0.3636753723355643 5.0 2.8482841284563776 3.268917499410538 "
        "4.559809062122223 3.203857940863179 2.2250847604571833 1.1804580149560397 -2.192984274053443",
    ),
    "tier3_ghz8_robust": (
        "0.030836919479652038 0.4010675029274039 0.05971636080302667 0.09179429694644528 0.02583329787957302 "
        "0.06958687569254478 0.2980860182854755 0.26304860926523094 0.07520371105179459 0.16397946530547483 0.47462177952925827 "
        "0.4900152004386265 0.4306844920709494 0.4932204098812673 0.4876625173221369 0.29142083752363684 0.9533387020245495 "
        "0.3326182719048051 0.1937262597762143 0.20829891613937176 0.12506530005114116 0.8849796443297385 0.9576132724337453 "
        "0.44807625996332356 0.2965994167821418 0.4112055109819192 0.31208519395530465 0.5984363235106285 1.204672487134526 "
        "0.47658882212739695 0.5087558110766698 0.7464173554661558 0.6211768215860921 0.7684976831307877 0.5384726585143264 "
        "0.3401540115386224 0.5842098621508591 0.5085691912097332 0.45821531612136623 0.46306739852821766 1.0598304998064398 "
        "0.4798492092059438 0.34070440256229445 0.357527347752854 0.6577433683464206 1.1382420126889525 0.6141748557511915 "
        "0.18186942304637993 0.1595065121841172 0.5914308881825581 0.47020208526042395 0.6566595618023537 0.22197800025743603 "
        "1.2170799267392272 0.37675618931385557 1.000178906784711 0.44140445683971036 0.7486509917666858 0.6909621746684349 "
        "0.1622515106060831 0.3167515119565737 0.4925079726945966 0.06707802602920909 0.06608814271523104",
        "1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 0.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 "
        "1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 0.0 1.0 1.0 1.0 1.0 1.0 "
        "1.0 0.9883247760944938 0.0 1.0 1.0 1.0",
        "0.89291869166947 0.9979301073390623 1.2219400423743432 1.5723566295157267 1.8632414854940063 2.009043944077491 "
        "2.1924398321414014 2.8300028682991822 -2.716478004822619 -1.9321512405426016 -1.1986209100576233 -0.7804989114416987 "
        "-0.5117082879256518 -0.3137335177838265 -2.8648033017594683 -2.359031425363816 -1.6439759753375653 -1.1853558076448742 "
        "-0.9969504069616963 -0.7387974135048729 -0.4757886566487093 -0.13181044160388256 -0.1103376463078467 "
        "-0.00827423897241486 0.000994971623561547 0.16121592208407387 0.11322571926625447 0.2632983962002209 "
        "0.32608134661086385 0.04949625315017414 -0.23830088932425175 -0.4740104799924163 -0.14989150142676833 "
        "-0.07584888920147081 -0.15917215267271745 -0.5029037258294045 -0.3093752871249915 -0.25072166143435437 "
        "0.16560235857014316 0.05132569607978743 -0.16915508695446446 -0.3415289422713168 -0.7249449581332374 "
        "-0.5862044880244786 0.02095704776664631 -1.0085607493636668 -1.5660101079307356 -1.8767937155256396 "
        "-1.6027979602475002 -1.5360372025548237 -1.5511614705872594 -2.278098062090052 -1.0240008640093086 2.300609351762839 "
        "1.1082451847990837 -0.4605858781251997 -1.889716228396476 1.9023330225956272 -1.6119280930029207 -2.9540539362657885 "
        "0.19789711614976557 1.1057795294422004 0.39454571607424693 0.3375353071600222",
        "-2.2972201269017525 -0.5138419663222393 -4.479296749159436 -4.342170679841657 -5.074391471726322 -3.023821975385508 "
        "1.0236250337064556 1.0587988166155653 -6.0 -3.38815060913185 -1.9038373163711673 -1.9223594264951376 "
        "3.3892991445671927 -6.0 3.4906632733120095 -5.034077795613827 -1.2018675222651627 -1.4192032318505472 "
        "0.8767977656302236 -3.739868213528823 -1.608187494897762 -0.8324598922613478 0.7849169678105287 3.832933089467097 "
        "0.2822208969833149 -0.936839375164962 -3.2002101681756163 -2.6083352388905903 -0.26878185306908314 "
        "-0.39713765727560596 -0.6668036405004023 0.12425540896255088 -0.21284133178714407 -1.2753780970814197 "
        "-1.4410983596544484 1.9379784417480754 5.3013252591271725 -0.5264083562213068 0.5627293592079419 1.2427387405956118 "
        "0.6732958697873337 1.4229654531966256 1.5269232258722945 5.621621397163569 5.418323015628523 1.4416490023554953 "
        "1.439895005263164 -1.6138918117398504 1.2536996629036508 4.190425496404119 1.767041793669848 0.22945646559256505 "
        "4.585315238930249 -1.0600961927179766 4.865516813542571 0.7509498429419875 5.792731585336497 2.497799066352685 "
        "2.185943898053967 2.405857813201239 6.0 2.308436135547794 2.771743288610309 3.817798741705605",
    ),
}

U = 2.0 ** -53
J = 20
KOPS = 64
FP = 200  # fixed-point bits for cos/sin


def gam(k):
    return k * U / (1 - k * U)


STEP_ERR = 1.001 * math.e * (1 / math.factorial(J + 1) + gam(KOPS) + gam(2 * J))


def cos_sin(x):
    """cos, sin of a Fraction |x| < 4 as Fractions, absolute error < 2^-180."""
    one = 1 << FP
    X = (x.numerator << FP) // x.denominator
    out = []
    for start in (0, 1):
        term = one if start == 0 else X
        s, k = term, start
        while term:
            term = -(((term * X) >> FP) * X >> FP) // ((k + 1) * (k + 2))
            k += 2
            s += term
            if abs(term) <= 1:
                break
        out.append(Q(s, one))
    return out


class Model:
    def __init__(self, t):
        N = self.N = t["N"]
        D = self.D = 1 << N
        self.t = t
        occ = [[(b >> (N - 1 - i)) & 1 for i in range(N)] for b in range(D)]
        self.n = [sum(o) for o in occ]
        self.V = [sum((t["V1"] / (j - i) ** 6 for i in range(N) for j in range(i + 1, N) if o[i] and o[j]), Q(0)) for o in occ]
        idx = np.arange(D)
        self.flip = [idx ^ (1 << (N - 1 - i)) for i in range(N)]
        # H = Omega/2 (e^{i phi}|0><1| + h.c.): entry <b|H|b'> has phase e^{+i phi} if site i of b is 0.
        self.zero = [np.array([o[i] == 0 for o in occ]) for i in range(N)]
        self.neel = (int("01" * (N // 2), 2), int("10" * (N // 2), 2))

    def segments(self, s, scale):
        for dt, om, ph, de in zip(*s):
            diag = [v - de * k for v, k in zip(self.V, self.n)]
            c = (max(diag) + min(diag)) / 2
            diag = [x - c for x in diag]
            om = om * scale
            a = max(abs(x) for x in diag) + self.N * om / 2
            co, si = cos_sin(ph)
            yield dt, om, co, si, diag, a

    def certified(self, s, scale=Q(1)):
        """(computed F, rigorous radius)."""
        psi = np.zeros(self.D, complex)
        psi[0] = 1
        steps = 0
        for dt, om, co, si, diag, a in self.segments(s, scale):
            m = math.ceil(a * dt)
            h = dt / m
            d = np.array([float(x) for x in diag])
            up = complex(float(om / 2 * co), float(om / 2 * si))
            coef = [np.where(z, up, up.conjugate()) for z in self.zero]
            fac = [-1j * float(h / j) for j in range(1, J + 1)]
            for _ in range(m):
                w, out = psi, psi.copy()
                for f in fac:
                    x = d * w
                    for cf, fl in zip(coef, self.flip):
                        x = x + cf * w[fl]
                    w = f * x
                    out = out + w
                psi = out
            steps += m
        r = steps * STEP_ERR
        r = r * (1 + r) * 1.01  # computed vector is not exactly normalized
        F = abs(psi[self.neel[0]] + psi[self.neel[1]]) ** 2 / 2
        return float(F), 2 * r + r * r + 1e-14

    def dense(self, s, scale=Q(1)):
        """Independent floating-point route: dense diagonalization."""
        psi = np.zeros(self.D, complex)
        psi[0] = 1
        idx = np.arange(self.D)
        for dt, om, co, si, diag, _ in self.segments(s, scale):
            H = np.diag(np.array([float(x) for x in diag])).astype(complex)
            up = complex(float(om / 2 * co), float(om / 2 * si))
            for z, fl in zip(self.zero, self.flip):
                H[idx, fl] += np.where(z, up, up.conjugate())
            w, W = np.linalg.eigh(H)
            psi = W @ (np.exp(-1j * w * float(dt)) * (W.conj().T @ psi))
        return float(abs(psi[self.neel[0]] + psi[self.neel[1]]) ** 2 / 2)

    def integer(self, s, scale=Q(1), P=160):
        """Independent exact-integer fixed-point route (used for N=4)."""
        fx = lambda q: (q.numerator << P) // q.denominator
        re, im = [0] * self.D, [0] * self.D
        re[0] = 1 << P
        for dt, om, co, si, diag, a in self.segments(s, scale):
            m = math.ceil(a * dt)
            h = dt / m
            d, uc, us = [fx(x * h) for x in diag], fx(om / 2 * co * h), fx(om / 2 * si * h)
            fl = [[int(v) for v in f] for f in self.flip]
            for _ in range(m):
                wr, wi, sr, si_ = re, im, re[:], im[:]
                for j in range(1, 41):
                    nr, ni = [], []
                    for b in range(self.D):
                        xr, xi = d[b] * wr[b], d[b] * wi[b]
                        for z, f in zip(self.zero, fl):
                            q, sg = f[b], us if z[b] else -us
                            xr += uc * wr[q] - sg * wi[q]
                            xi += uc * wi[q] + sg * wr[q]
                        nr.append((xi >> P) // j)       # multiply by -i
                        ni.append((-xr >> P) // j)
                    wr, wi = nr, ni
                    sr = [x + y for x, y in zip(sr, wr)]
                    si_ = [x + y for x, y in zip(si_, wi)]
                re, im = sr, si_
        a_, b_ = self.neel
        return Q((re[a_] + re[b_]) ** 2 + (im[a_] + im[b_]) ** 2, 2 << (2 * P))


MODELS = [Model(t) for t in TIERS]


def load(raw):
    return [[[Q(x) for x in col.split()] for col in raw[t["id"]]] for t in TIERS]


def with_dt(S, f):
    return [[[f(x) for x in s[0]], s[1], s[2], s[3]] for s in S]


def evaluate(k, s, dense=False):
    """Certified verdict for tier k. Every inequality is decided outside the error radius."""
    t, mod = TIERS[k], MODELS[k]
    T = sum(s[0])
    why = []
    if not 1 <= len(s[0]) <= t["Kmax"] or len({len(c) for c in s}) != 1:
        why.append("segment count")
    if min(s[0]) < DTMIN:
        why.append("dt<0.02")
    if min(s[1]) < 0 or max(s[1]) > 1:
        why.append("Omega bound")
    if max(map(abs, s[2])) > Q(math.pi):
        why.append("phi bound")
    if max(map(abs, s[3])) > t["Dmax"]:
        why.append("Delta bound")
    scales = [Q(1)] if t["eps"] == 0 else [Q(1), 1 - t["eps"], 1 + t["eps"]]
    vals = [mod.certified(s, x) for x in scales]
    if dense:
        for x, (F, r) in zip(scales, vals):
            assert abs(mod.dense(s, x) - F) < 1e-9, "dense cross-check disagrees"
    F, r = vals[0]
    R, rr = (F, r) if len(vals) == 1 else ((vals[1][0] + vals[2][0]) / 2, max(vals[1][1], vals[2][1]) + 1e-15)
    for name, val, rad, thr in (("F_nom", F, r, t["Fmin"]), ("F_rob", R, rr, t["Rmin"])):
        assert abs(Q(val) - thr) > Q(rad), "verdict inside the error radius"
        if Q(val) < thr:
            why.append(name + " too low")
    return dict(T=T, F=F, R=R, rad=max(r, rr), why=why, target=T <= t["Ttar"])


def report(title, S, ref, dense=False):
    """Print one schedule; return (rows, meets_card_goal)."""
    rows = [evaluate(k, s, dense) for k, s in enumerate(S)]
    tot = sum(r["T"] for r in rows)
    better = all(r["T"] < x for r, x in zip(rows, ref[0])) and tot < ref[1]
    valid = all(not r["why"] for r in rows)
    target = all(r["target"] for r in rows)
    print("\n" + title)
    for t, r in zip(TIERS, rows):
        print("  %-20s T=%.9f  F_nom=%.10f  F_rob=%.10f  +/-%.1e  T<=T_target:%s  %s" % (
            t["id"], r["T"], r["F"], r["R"], r["rad"], "yes" if r["target"] else "NO ", "valid" if not r["why"] else "INVALID: " + ", ".join(r["why"])))
    print("  T_sum=%.9f  valid=%s  all T_target met=%s  shorter than reference in every tier and in sum=%s" % (tot, valid, target, better))
    return rows, valid and target and better


CHECKS = []


def check(name, ok):
    CHECKS.append(bool(ok))
    print("  [%s] %s" % ("ok" if ok else "FAILED", name))


def compare(paths):
    for label, raw, path in zip(("challenger", "accepted"), (CHALLENGER, ACCEPTED), paths):
        blob = open(path, "rb").read()
        tiers = json.loads(blob, parse_float=str, parse_int=str)["tiers"]
        same = all([" ".join(tiers[t["id"]][key]) for key in ("dt", "omega", "phi", "delta")] == list(raw[t["id"]]) for t in TIERS)
        check("%s: embedded arrays equal the pinned file and SHA-256 matches" % label, same and hashlib.sha256(blob).hexdigest() == SHA[label])


def main():
    t0 = time.time()
    C, A = load(CHALLENGER), load(ACCEPTED)
    card, acc = (CARD_T, CARD_SUM), (ACC_T, ACC_SUM)
    print("PC-90121: certified test of the card's success criterion")
    if len(sys.argv) == 4 and sys.argv[1] == "--compare":
        compare(sys.argv[2:])

    print("\n== A. The card's own challenger ==")
    rows, _ = report("card challenger, unchanged", C, card, dense=True)
    check("durations round to the printed 7.961272 / 19.193994 / 40.307885", all(abs(r["T"] - x) <= Q(1, 2 * 10 ** 6) for r, x in zip(rows, CARD_T)))
    check("total rounds to the printed 67.463151", abs(sum(r["T"] for r in rows) - CARD_SUM) <= Q(1, 2 * 10 ** 6))
    check("fidelities round to the printed values", all(("%.8f" % r["F"], "%.8f" % r["R"]) == x for r, x in zip(rows, CARD_F)))
    check("it already satisfies T <= T_target in all three tiers, so T_target excludes nothing new", all(r["target"] and not r["why"] for r in rows))
    base = [r["T"] for r in rows]

    print("\n== B. Same schedule, dt -> max(0.02, 0.9999*dt), nothing optimized ==")
    g = Q("0.9999")
    triv = with_dt(C, lambda x: max(DTMIN, g * x))
    rows, goal = report("trivially rescaled challenger (reference = card challenger)", triv, card, dense=True)
    check("strictly shorter than the exact challenger in every tier", all(r["T"] < b for r, b in zip(rows, base)))
    check("segments held at the 0.02 floor: 0, 3, 1", [sum(g * x < DTMIN for x in s[0]) for s in C] == [0, 3, 1])
    check("MEETS THE CARD'S STATED GOAL", goal)

    print("\n== C. Accepted community result #2081 ==")
    rows, goal = report("accepted schedules of #2081 (reference = card challenger)", A, card, dense=True)
    check("durations round to 7.914193 / 14.455842 / 29.597047, sum 51.967082", all(abs(r["T"] - x) <= Q(1, 2 * 10 ** 6) for r, x in zip(rows, ACC_T)) and abs(sum(r["T"] for r in rows) - ACC_SUM) <= Q(1, 2 * 10 ** 6))
    check("meets the card's stated goal; 22.97% below the printed 67.463151", goal and round(100 * (1 - ACC_SUM / CARD_SUM), 2) == Q("22.97"))
    exact = [r["T"] for r in rows]
    rows, goal = report("same schedules, dt -> max(0.02, 0.99999*dt) (reference = exact #2081)", with_dt(A, lambda x: max(DTMIN, Q("0.99999") * x)), (exact, sum(exact)))
    check("so replacing the record alone does not close the loophole: a minimum margin is needed", goal)

    rows, _ = report("same schedules, dt -> max(0.02, 0.999*dt) (a 0.1% cut)", with_dt(A, lambda x: max(DTMIN, Q("0.999") * x)), (exact, sum(exact)))
    check("a required margin of 0.1% blocks this rescaling of the record: every tier loses its fidelity", all("F_nom too low" in r["why"] for r in rows))

    print("\n== D. Independent integer recomputation of tier 1 (160-bit fixed point) ==")
    for name, S in (("card challenger", C), ("rescaled challenger", triv), ("accepted #2081", A)):
        F, r = MODELS[0].certified(S[0])
        d = abs(MODELS[0].integer(S[0]) - Q(F))
        check("%s: |difference| = %.1e <= radius %.1e" % (name, d, r), d <= Q(r))

    print("\n== E. Negative controls (each must fail the stated goal) ==")
    def control(name, S, want):
        rows, goal = report(name, S, card)
        seen = {w for r in rows for w in r["why"]} | ({"target"} if not all(r["target"] for r in rows) else set())
        check("rejected, for the expected reason (%s)" % want, not goal and want in seen)
    rows, goal = report("E1 unchanged challenger against its own exact durations", C, (base, sum(base)))
    check("rejected: no improvement", not goal)
    control("E2 plain dt -> 0.9999*dt without the 0.02 floor", with_dt(C, lambda x: g * x), "dt<0.02")
    control("E3 rescaling too far: dt -> max(0.02, 0.999*dt)", with_dt(C, lambda x: max(DTMIN, Q("0.999") * x)), "F_nom too low")
    control("E4 challenger with all pulse phases set to zero", [[s[0], s[1], [Q(0)] * len(s[2]), s[3]] for s in triv], "F_nom too low")
    control("E5 schedule stretched to the 13.5/24/52 baseline durations", [[[x * b / sum(s[0]) for x in s[0]], s[1], s[2], s[3]] for s, b in zip(C, BASELINE_T)], "target")

    ok = all(CHECKS)
    print("\n%d/%d checks ok" % (sum(CHECKS), len(CHECKS)))
    print("RESULT: %s" % ("CHALLENGE CONFIRMED" if ok else "CHECK FAILED"))
    print("elapsed %.0f s" % (time.time() - t0), file=sys.stderr)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

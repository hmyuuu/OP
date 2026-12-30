"""PC-11325. Exact certificate for the partial result in proof.md.
No input files, network, third-party libraries, subprocesses or numerical floats.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations as choose, product
from math import comb, factorial, gcd

# Data from the public Section 5 archive. Index 0 is the origin.
# Key = example (1 shared by 1--3), values = rays with origin, dual
# lattice points, O7 labels. HEIGHTS has both published lifts per example.
POLY = {
1 : (
(
    (0, 0, 0, 0),(1, 0, 0, 0),(0, 1, 0, 0),(1, 0, 2, 0),(-19, -2, -6, -10),
    (-9, -2, -6, 0),(-7, 0, -2, -4),(-1, -2, -2, 4),(1, -2, 4, 0),(1, 0, 0, 2),
    (1, 0, 1, 0),(3, -2, 2, 4),(3, -2, 4, 2),(-18, -2, -6, -9),(-17, -2, -6, -8),
    (-17, -2, -5, -9),(-16, -2, -6, -7),(-15, -2, -6, -6),(-15, -2, -4, -8),(-14, -2, -6, -5),
    (-13, -2, -6, -4),(-13, -2, -3, -7),(-13, -1, -4, -7),(-12, -2, -6, -3),(-11, -2, -6, -2),
    (-11, -2, -2, -6),(-10, -2, -6, -1),(-9, -2, -1, -5),(-9, -1, -3, -5),(-7, -2, -5, 1),
    (-7, -2, 0, -4),(-6, -1, -4, 0),(-5, -2, -4, 2),(-5, -2, 1, -3),(-5, 0, -1, -3),
    (-4, -1, -3, 0),(-3, -2, -3, 3),(-3, -2, 2, -2),(-3, 0, -2, 0),(-3, 0, -1, -2),
    (-3, 0, 0, -2),(-1, -2, 3, -1),(-1, 0, 1, -1),(0, -2, -1, 4),(0, -1, -1, 2),
    (0, -1, -1, 3),(1, -2, 0, 4),(1, -1, 2, 0),(1, -1, 3, 0),(1, 0, 0, 1),
    (2, -2, 1, 4),(2, -2, 4, 1),(2, -1, 1, 2),(2, -1, 1, 3),(2, -1, 2, 1),
    (2, -1, 3, 1),(3, -2, 3, 3),(-16, -2, -5, -8),(-15, -2, -5, -7),(-14, -2, -5, -6),
    (-14, -2, -4, -7),(-13, -2, -5, -5),(-13, -2, -4, -6),(-12, -2, -5, -4),(-12, -2, -4, -5),
    (-12, -2, -3, -6),(-12, -1, -4, -6),(-11, -2, -5, -3),(-11, -2, -4, -4),(-11, -2, -3, -5),
    (-11, -1, -4, -5),(-11, -1, -3, -6),(-10, -2, -5, -2),(-10, -2, -4, -3),(-10, -2, -3, -4),
    (-10, -2, -2, -5),(-10, -1, -4, -4),(-9, -2, -5, -1),(-9, -2, -4, -2),(-9, -2, -3, -3),
    (-9, -2, -2, -4),(-9, -1, -4, -3),(-9, -1, -2, -5),(-8, -2, -5, 0),(-8, -2, -4, -1),
    (-8, -2, -3, -2),(-8, -2, -2, -3),(-8, -2, -1, -4),(-8, -1, -4, -2),(-8, -1, -3, -4),
    (-7, -2, -4, 0),(-7, -2, -3, -1),(-7, -2, -2, -2),(-7, -2, -1, -3),(-7, -1, -4, -1),
    (-7, -1, -3, -3),(-7, -1, -2, -4),(-7, -1, -1, -4),(-6, -2, -4, 1),(-6, -2, -3, 0),
    (-6, -2, -2, -1),(-6, -2, -1, -2),(-6, -2, 0, -3),(-6, -1, -3, -2),(-6, 0, -2, -3),
    (-5, -2, -3, 1),(-5, -2, -2, 0),(-5, -2, -1, -1),(-5, -2, 0, -2),(-5, -1, -3, -1),
    (-5, -1, -1, -3),(-5, -1, 0, -3),(-5, 0, -2, -2),(-4, -2, -3, 2),(-4, -2, -2, 1),
    (-4, -2, -1, 0),(-4, -2, 0, -1),(-4, -2, 1, -2),(-4, -1, -3, 1),(-4, 0, -2, -1),
    (-3, -2, -2, 2),(-3, -2, -1, 1),(-3, -2, 0, 0),(-3, -2, 1, -1),(-3, -1, 0, -2),
    (-3, -1, 1, -2),(-2, -2, -2, 3),(-2, -2, -1, 2),(-2, -2, 0, 1),(-2, -2, 1, 0),
    (-2, -2, 2, -1),(-2, -1, -2, 1),(-2, -1, -2, 2),(-1, -2, -1, 3),(-1, -2, 0, 2),
    (-1, -2, 1, 1),(-1, -2, 2, 0),(-1, -1, 1, -1),(-1, -1, 2, -1),(-1, 0, -1, 0),
    (-1, 0, -1, 1),(-1, 0, 0, -1),(0, -2, 0, 3),(0, -2, 1, 2),(0, -2, 2, 1),
    (0, -2, 3, 0),(1, -2, 1, 3),(1, -2, 2, 2),(1, -2, 3, 1),(1, -1, 0, 2),
    (1, -1, 0, 3),(1, 0, 1, 1),(2, -2, 2, 3),(2, -2, 3, 2),(2, -1, 2, 2),
),
(
    (0, 0, 0, 0),(1, -1, -1, -1),(-1, 2, 1, 1),(-1, -1, 0, 0),(-1, -1, 2, 0),
    (-1, -1, 2, 1),(-1, 0, 0, 2),(-1, -1, 0, 2),(-1, 0, 0, 1),(-1, 0, 1, 0),
    (-1, -1, 0, 1),(-1, -1, 1, 0),(-1, -1, 1, 1),(-1, 0, 1, 1),(-1, 1, 1, 1),
    (0, -1, 0, 0),
),
(1, 3, 4, 5, 6, 7, 8, 9, 11, 12, 14, 17, 18, 20, 24, 25, 30, 32, 37, 38, 40, 46, 62, 68, 78, 80, 90, 92, 106, 108, 112, 120, 122, 134, 136, 147) ),
4 : (
(
    (0, 0, 0, 0),(1, 0, 0, 0),(-1, 0, 2, -2),(-1, 4, -2, -2),(-5, -4, -2, 2),
    (-5, 0, -2, -2),(-1, -4, 2, 2),(-1, 0, -2, 2),(0, 0, 1, -1),(0, 2, -1, -1),
    (1, -2, 2, 2),(1, 0, 0, 2),(1, 0, 2, 0),(1, 2, 0, 0),(-5, -3, -2, 1),
    (-5, -2, -2, 0),(-5, -1, -2, -1),(-4, -4, -1, 2),(-4, -3, -2, 2),(-4, 0, -1, -2),
    (-4, 1, -2, -2),(-3, -4, 0, 2),(-3, -2, -2, 2),(-3, 0, 0, -2),(-3, 2, -2, -2),
    (-2, -4, 1, 2),(-2, -2, -1, 1),(-2, -1, -2, 2),(-2, 0, -1, -1),(-2, 0, 1, -2),
    (-2, 3, -2, -2),(-1, -3, 2, 1),(-1, -2, 2, 0),(-1, -1, 2, -1),(-1, 1, -2, 1),
    (-1, 1, 1, -2),(-1, 2, -2, 0),(-1, 2, 0, -2),(-1, 3, -2, -1),(-1, 3, -1, -2),
    (0, -3, 2, 2),(0, -2, 1, 1),(0, 0, -1, 1),(0, 0, -1, 2),(0, 0, 2, -1),
    (0, 3, -1, -1),(1, -1, 1, 1),(1, -1, 1, 2),(1, -1, 2, 1),(1, 0, 0, 1),
    (1, 0, 1, 0),(1, 1, 0, 0),(1, 1, 0, 1),(1, 1, 1, 0),(-4, -3, -1, 1),
    (-4, -2, -2, 1),(-4, -2, -1, 0),(-4, -1, -2, 0),(-4, -1, -1, -1),(-4, 0, -2, -1),
    (-3, -3, -1, 2),(-3, -3, 0, 1),(-3, -2, 0, 0),(-3, -1, -2, 1),(-3, -1, 0, -1),
    (-3, 0, -2, 0),(-3, 1, -2, -1),(-3, 1, -1, -2),(-2, -3, 0, 2),(-2, -3, 1, 1),
    (-2, -2, -1, 2),(-2, -2, 1, 0),(-2, -1, -1, 0),(-2, -1, 1, -1),(-2, 0, -2, 1),
    (-2, 1, -2, 0),(-2, 1, 0, -2),(-2, 2, -2, -1),(-2, 2, -1, -2),(-1, -3, 1, 2),
    (-1, -2, 0, 1),(-1, -2, 0, 2),(-1, -1, -1, 1),(-1, -1, -1, 2),(-1, 0, 0, -1),
    (-1, 1, -1, -1),(0, -2, 1, 2),(0, -2, 2, 1),(0, -1, 0, 2),(0, -1, 1, 0),
    (0, -1, 2, 0),(0, 1, -1, 0),(0, 1, -1, 1),(0, 1, 0, -1),(0, 1, 1, -1),
    (0, 2, -1, 0),(0, 2, 0, -1),(1, 0, 1, 1),
),
(
    (0, 0, 0, 0),(1, -1, -1, -1),(-1, 1, 1, 0),(-1, 0, 0, 0),(-1, 0, 0, 1),
    (-1, 0, 1, 0),(-1, 1, 0, 1),(-1, 1, 2, 1),(-1, 2, 1, 2),(-1, 1, 1, 2),
    (-1, 1, 1, 1),
),
(1, 2, 3, 4, 5, 6, 7, 10, 11, 12, 13, 15, 21, 22, 23, 24, 32, 36, 37, 62, 65, 81) ),
5 : (
(
    (0, 0, 0, 0),(1, 0, 0, 0),(-1, -4, 2, 2),(1, 2, 0, 0),(-7, 2, -4, -4),
    (-3, 2, -4, 0),(-3, 2, 0, -4),(-1, 0, -2, 2),(-1, 0, 2, -2),(0, -2, 1, 1),
    (1, -2, 2, 2),(1, 0, 0, 2),(1, 0, 2, 0),(1, 1, 0, 0),(-6, 1, -3, -3),
    (-6, 2, -4, -3),(-6, 2, -3, -4),(-5, 0, -2, -2),(-5, 2, -4, -2),(-5, 2, -2, -4),
    (-4, -1, -1, -1),(-4, 2, -4, -1),(-4, 2, -1, -4),(-3, -2, 0, 0),(-3, 1, -2, -2),
    (-2, -3, 1, 1),(-2, 1, -3, 1),(-2, 1, 1, -3),(-2, 2, -3, 0),(-2, 2, 0, -3),
    (-1, -3, 1, 2),(-1, -3, 2, 1),(-1, -2, 0, 2),(-1, -2, 2, 0),(-1, -1, -1, 2),
    (-1, -1, 2, -1),(-1, 1, -2, 0),(-1, 1, 0, -2),(-1, 2, -2, 0),(-1, 2, 0, -2),
    (0, -3, 2, 2),(0, 0, -1, 1),(0, 0, -1, 2),(0, 0, 1, -1),(0, 0, 2, -1),
    (0, 2, -1, 0),(0, 2, 0, -1),(1, -1, 1, 1),(1, -1, 1, 2),(1, -1, 2, 1),
    (1, 0, 0, 1),(1, 0, 1, 0),(1, 1, 0, 1),(1, 1, 1, 0),(-5, 1, -3, -2),
    (-5, 1, -2, -3),(-5, 2, -3, -3),(-4, 0, -2, -1),(-4, 0, -1, -2),(-4, 1, -3, -1),
    (-4, 1, -1, -3),(-4, 2, -3, -2),(-4, 2, -2, -3),(-3, -1, -1, 0),(-3, -1, 0, -1),
    (-3, 0, -2, 0),(-3, 0, 0, -2),(-3, 1, -3, 0),(-3, 1, 0, -3),(-3, 2, -3, -1),
    (-3, 2, -2, -2),(-3, 2, -1, -3),(-2, -2, 0, 1),(-2, -2, 1, 0),(-2, -1, -1, 1),
    (-2, -1, 1, -1),(-2, 0, -2, 1),(-2, 0, -1, -1),(-2, 0, 1, -2),(-2, 1, -2, -1),
    (-2, 1, -1, -2),(-2, 2, -2, -1),(-2, 2, -1, -2),(-1, -1, 0, 0),(-1, 1, -2, 1),
    (-1, 1, 1, -2),(-1, 2, -1, -1),(0, -2, 1, 2),(0, -2, 2, 1),(0, -1, 0, 1),
    (0, -1, 0, 2),(0, -1, 1, 0),(0, -1, 2, 0),(0, 1, -1, 0),(0, 1, -1, 1),
    (0, 1, 0, -1),(0, 1, 1, -1),(1, 0, 1, 1),
),
(
    (0, 0, 0, 0),(1, -1, -1, -1),(-1, 0, 0, 0),(-1, 0, 0, 1),(-1, 0, 1, 0),
    (-1, 0, 1, 1),(-1, 1, 0, 1),(-1, 1, 1, 0),(-1, 2, 1, 2),(-1, 2, 2, 1),
    (-1, 1, 1, 1),
),
(1, 2, 3, 4, 5, 6, 7, 8, 10, 11, 12, 17, 18, 19, 23, 32, 33, 38, 39, 65, 66, 70) ),
}
HEIGHTS = {
    "1A": (
        8194424,8236109,8194424,8637644,57455075,33969018,27102198,15714420,10031807,
        8194424,8194424,2478787,2990947,54044965,50824193,52003840,47934593,45201893,
        46671725,42784362,40516290,41572496,42201138,38552631,36744018,36562633,35261115,
        31765299,32812404,29021102,27053209,25285306,24271223,22563720,22032602,21070904,
        19887205,18168675,16670722,17641971,17190307,14035310,12768606,12160638,11943880,
        11868316,8731199,9088419,9283996,8194424,5552445,6444986,5323825,5251994,
        5573050,5733965,0,48437782,45177436,42220978,43042497,39515227,39673036,
        37091184,36719732,37834717,38644394,34912170,33976441,34438369,35507791,36800384,
        33004410,31624765,31425153,32797235,32733132,31365926,29479190,28715537,29313046,
        30348545,31667410,30014926,27725647,26379383,26306539,27926525,28299780,29483219,
        26198905,24359034,23565001,24429719,26601660,26668556,27383655,26741618,25102810,
        22701342,21326415,21357090,23219387,24324372,23380496,21404459,19380543,18642198,
        19645569,22442626,22319390,22022472,20374859,20466784,17940009,16450592,16560052,
        18688946,20371930,18203197,16808219,14701519,13796447,15116142,17566527,17532338,
        16148002,13433918,11744981,11915469,14344810,16212316,15882756,12626763,10179024,
        9125368,10712308,13135298,13271371,12373725,12002974,12665936,9287471,7209770,
        7441004,10241488,6094433,4502136,6688705,8420117,8393560,5457071,3010872,
        3295270,2725591,
    ),
    "1d": (
        8417885,8460969,8417885,8901118,59266020,34950364,27943045,16148419,10387763,
        8417885,8417885,2545029,3111454,55734702,52403233,53645291,49410606,46583657,
        48150420,44078655,41731455,42893573,43522563,39696043,37824324,37731120,36286529,
        32786018,33828867,29849704,27930866,26010972,24958307,23302951,22713941,21672603,
        20441947,18774621,17144284,18173763,17723170,14512878,13158849,12493326,12271983,
        12192039,8969423,9376128,9590479,8417885,5701714,6679853,5468009,5392050,
        5743538,5921813,0,49954227,46580511,43519708,44392725,40719481,40908037,
        38208892,37849275,39024977,39841265,35952802,35011642,35511731,36595172,37955493,
        33976807,32574610,32392098,33833298,33723996,32279567,30354565,29588696,30230950,
        31253730,32663433,30880653,28536414,27168546,27117278,28813764,29131541,30383070,
        26956729,25076822,24282348,25197769,27372865,27469495,28232091,27586019,25818746,
        23359407,21961637,22016980,23963294,25042043,24089427,22015505,19948416,19209297,
        20269280,23093135,23012285,22722129,20980716,21043893,18453834,16937777,17074249,
        19294898,20946984,18729333,17283165,15126497,14217525,15601127,18114076,18092947,
        16596513,13813528,12089390,12288786,14819104,16666533,16323485,12975951,10469734,
        9404167,11065341,13547520,13700235,12719357,12333966,13041515,9543542,7417790,
        7679372,10590538,6262124,4640851,6917642,8648681,8620853,5606122,3093794,
        3408714,2800155,
    ),
    "2A": (
        8816429,8861072,8816429,9339104,62197148,36628664,29318528,16915883,10929061,
        8816429,8816429,2665556,3281571,58485460,54981702,56302088,51836069,48862698,
        50537768,46229594,43760527,45024890,45672420,41620968,39651574,39609909,38035160,
        34424091,35493170,31280899,29331572,27258427,26151044,24478125,23834174,22710570,
        21417428,19728036,17963647,19060474,18597811,15257637,13807599,13087304,12854531,
        12771036,9395067,9844378,10077340,8816429,5972616,7032885,5726966,5647671,
        6026410,6222032,0,52421693,48874411,45656482,46588216,42711917,42923547,
        40072231,39708506,40958371,41802095,37699622,36723926,37264437,38388975,39832938,
        35621632,34162229,33984851,35513371,35369911,33836554,31826712,31036790,31725404,
        32772596,34282392,32364947,29915444,28492208,28452583,30249057,30541044,31870380,
        28252969,26292204,25470836,26447388,28691273,28806928,29622707,28956785,27057016,
        24485961,23031220,23103459,25162000,26254421,25267371,23072450,20913066,20150617,
        21278178,24204817,24148127,23854985,21998266,22050349,19341812,17762147,17919436,
        20265811,21948441,19631393,18109599,15856917,14914702,16382781,19010933,18998902,
        17388207,14475826,12676955,12900072,15571261,17461251,17101358,13595252,10972796,
        9866069,11625258,14221201,14390221,13325456,12920594,13675949,9999591,7776812,
        8065082,11135507,6561862,4869225,7274820,9058726,9029796,5871800,3242186,
        3585319,2932986,
    ),
    "2d": (
        8968353,9013854,8968353,9510111,63356106,37278983,29860175,17208983,11146904,
        8968353,8968353,2711024,3351990,59570264,55997990,57352022,52789399,49757767,
        51482266,47071464,44553677,45867758,46520335,42370620,40362375,40353839,38712834,
        35072591,36148220,31832662,29887181,27740709,26610239,24944346,24273637,23111326,
        21790450,20107653,18279848,19407066,18941232,15554527,14060532,13312905,13076714,
        12990885,9556865,10028263,10270070,8968353,6074663,7175177,5825295,5743790,
        6136816,6340423,0,53394770,49777604,46495689,47453990,43492966,43717888,
        40800419,40438427,41720757,42573420,38380574,37395469,37954516,39092897,40573455,
        36260892,34781918,34609680,36175961,36014353,34440008,32400469,31603691,32314521,
        33364802,34920471,32939049,30450125,29007936,28976183,30815252,31088461,32453728,
        28754986,26764150,25936456,26939577,29201677,29329527,30169484,29496930,27534017,
        24921547,23447113,23529239,25635220,26726064,25728218,23479457,21287374,20518855,
        21676415,24635427,24594370,24301496,22395284,22436709,19683635,18081890,18250597,
        20649533,22333242,19980151,18427358,16138594,15187835,16691159,19363055,19355798,
        17690403,14729814,12903919,13139686,15869382,17766231,17398446,13830999,11166510,
        10046866,11847540,14485617,14662154,13557915,13144400,13922359,10172701,7914832,
        8216779,11352377,6675346,4958926,7416819,9214347,9184710,5973080,3298298,
        3655549,2983624,
    ),
    "3A": (
        9263390,9311496,9263390,9841740,65450121,38457005,30857273,17739571,11551519,
        9263390,9263390,2800867,3487266,61521896,57836885,59244782,54507911,51381137,
        53193671,48589525,45990706,47391416,48053098,43719625,41648754,41705411,39929897,
        36247665,37340553,32821256,30900454,28620223,27440528,25791126,25076797,23845601,
        22454916,20803758,18871390,20052280,19582022,16094756,14529704,13717602,13487659,
        13389879,9855712,10374097,10631155,9263390,6260218,7435465,6015945,5923094,
        6349411,6562807,0,55147396,51407697,48008678,49014378,44904369,45160931,
        42113642,41756622,43095120,43967755,39609390,38618761,39204399,40368358,41915719,
        37412795,35901825,35738302,37371212,37187484,35526635,33445759,32633356,33389237,
        34438706,36076107,33974218,31414743,29940409,29923143,31836958,32079129,33517094,
        29668842,27619014,26791103,27833943,30125976,30284219,31166108,30477041,28391041,
        25708992,24199589,24299204,26490230,27587911,26571418,24212856,21973637,21194017,
        22406800,25422633,25410258,25114896,23134386,23131698,20299875,18660653,18849460,
        21343210,23030274,20620960,19008434,16649257,15696242,17252551,20009991,20006730,
        18231167,15190479,13313358,13572426,16410450,18326162,17935832,14252909,11525554,
        10383876,12259460,14975374,15160765,13994746,13559383,14386303,10482442,8164629,
        8491580,11746248,6878238,5130834,7674423,9505580,9472631,6170280,3399113,
        3783329,3082479,
    ),
    "3d": (
        9412419,9461320,9412419,10005966,66557837,39088821,31376352,18026767,11754958,
        9412419,9412419,2845630,3551426,62560376,58810862,60248034,55423125,52241532,
        54095493,49400437,46755898,48195735,48864499,44444437,42337095,42414520,40587569,
        36865170,37968598,33358601,31428526,29089301,27888389,26233400,25498233,24235724,
        22819818,21162640,19179423,20386168,19911128,16374318,14772730,13939063,13705494,
        13605768,10014564,10549511,10813550,9412419,6360683,7567686,6112525,6017826,
        6455358,6674976,0,56078686,52273369,48814511,49842657,45655618,45921883,
        42815592,42457481,43824089,44707409,40267136,39264658,39865314,41044781,42624010,
        38031655,36499531,36338230,38004254,37808048,36112085,34000295,33178804,33952926,
        35010614,36686209,34532193,31933079,30438218,30425714,32377319,32609278,34077952,
        30156444,28075838,27238962,28304528,30621554,30788177,31690316,30993186,28855679,
        26131944,24601358,24707696,26941125,28044261,27015024,24609212,22336292,21548224,
        22786833,25840674,25837895,25540929,23517864,23508821,20632554,18969872,19166879,
        21707981,23405773,20959697,19318408,16922894,15958774,17546257,20347138,20346844,
        18526998,15438254,13533278,13801709,16692860,18624112,18226675,14483880,11714114,
        10557598,12470019,15228167,15419357,14221893,13778652,14624350,10652163,8298759,
        8636111,11950450,6989544,5216872,7808032,9658468,9624903,6269600,3454136,
        3849326,3132123,
    ),
    "4A": (
        3997925,6032200,6578505,4562442,14613585,13295854,5918295,6262111,5872546,
        5279649,0,2028665,2042838,2019077,13929850,13447032,13261865,12112826,
        12034307,11217573,10314795,9788001,9730330,9354071,7447095,7744365,10280011,
        7834960,9615486,7824884,4732641,5699645,5701528,6033879,5434532,5585426,
        4759186,4794593,4428632,4443636,2911053,5926613,6109615,3997925,4051616,
        3255155,3011548,979396,992549,3997925,3997925,3997925,1799934,1818977,
        11434914,11174759,11056146,10579212,10975541,10270078,9403916,9219813,8927833,
        8800132,9013730,8027297,7548388,8265357,6982177,7293766,7097772,7178544,
        9670256,7362412,6869808,6059371,6658846,5360865,5651346,4775179,7837175,
        4595069,7830816,5277869,7578300,6643985,2269034,2783092,2960691,5741266,
        3202803,5334091,3312167,5318590,3342724,3031760,3049283,973310,
    ),
    "4d": (
        3975285,5996937,6542415,4536823,14526748,13218805,5883781,6225819,5839342,
        5249367,0,2018106,2032218,2008575,13847646,13368143,13184600,12041102,
        11962991,11153261,10255303,9730212,9672846,9301133,7404368,7698891,10219285,
        7789013,9559679,7781209,4705549,5667135,5669663,6000517,5403502,5554692,
        4732482,4768293,4403955,4418787,2894142,5892066,6074124,3975285,4029595,
        3237397,2993987,974417,987477,3975285,3975285,3975285,1791560,1809360,
        11367806,11108975,10991848,10517357,10912234,10210442,9348372,9166105,8876456,
        8748567,8962391,7980567,7504713,8218378,6941063,7251688,7056092,7137790,
        9613667,7321098,6829936,6024483,6621676,5330159,5619569,4747163,7791159,
        4568253,7784825,5247251,7534926,6605617,2255863,2767651,2943847,5708492,
        3185441,5303558,3294134,5288432,3324770,3015823,3032691,968424,
    ),
    "5A": (
        8356737,11494960,3320043,6173127,24150258,18626861,12684320,11524890,5288303,
        7381133,355644,5322235,1427333,8356737,20152338,22391951,20976092,16316510,
        20836432,17972198,12750711,19619241,15241182,9347134,17780640,6242649,14934359,
        8887039,15274165,10730423,4708972,3308324,6373248,3570303,8770839,4275410,
        15019915,12044359,12036556,8933390,1701909,11476640,8356737,8356737,3253330,
        9043392,7429250,5903351,2685716,0,8356737,6414484,5525343,3619478,
        18289557,16933981,19091736,14418389,13149730,16746450,13983607,17503797,16047207,
        10803864,9618626,12800464,10220801,15606651,11299270,16227573,14361702,13256982,
        7558137,6333888,9050041,6794188,11914550,13834165,7645895,16108795,14665537,
        13059083,11540591,10354315,11605152,6856147,10118968,3327779,1591591,8906653,
        5638560,7490169,2082321,11574699,8478401,10073857,5084029,2717047,
    ),
    "5d": (
        8448758,11620907,3352453,6244350,24416993,18836385,12825584,11651061,5346990,
        7460122,359082,5381498,1444227,8448758,20373881,22640146,21208212,16494794,
        21068560,18171472,12888740,19838665,15410509,9447032,17976604,6307601,15099359,
        8985916,15446794,10850594,4756730,3341911,6440142,3608251,8864454,4321986,
        15187253,12177541,12173825,9034165,1717976,11602459,8448758,8448758,3289894,
        9146829,7513661,5967925,2714897,0,8448758,6485429,5587872,3661021,
        18491030,17120561,19303929,14575563,13293815,16931671,14138123,17699431,16226103,
        10919775,9723074,12940179,10333229,15779893,11424477,16410001,14522892,13404998,
        7637574,6401512,9145214,6868187,12044094,13985641,7730260,16287316,14827458,
        13206605,11670376,10466670,11734599,6933171,10233695,3362672,1607906,9002941,
        5699340,7571746,2105141,11703845,8573714,10185402,5141715,2748004,
    ),
}

class Failure(Exception):
    pass


def check(test, reason):
    if not test:
        raise Failure(reason)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def det(a):
    if len(a) == 1:
        return a[0][0]
    return sum((-1)**j * x * det([r[:j]+r[j+1:] for r in a[1:]])
               for j, x in enumerate(a[0]) if x)


def minors(mat, k):
    for rows in choose(mat, k):
        for cols in choose(range(4), k):
            yield det([tuple(r[j] for j in cols) for r in rows])


def box(vectors):
    return product(*(range(min(col), max(col)+1) for col in zip(*vectors)))


def polar_check(p, q):
    # The four-dimensional half-space intersection <q,x> >= -1.
    normals = q[1:]
    check(any(minors(normals, 4)), "rank")
    for a in choose(normals, 3):
        b = tuple((-1)**j * det([v[:j]+v[j+1:] for v in a]) for j in range(4))
        if any(b):
            s = [dot(b, v) for v in normals]
            check(min(s) < 0 < max(s), "unbounded")
    vertices = set()
    for a in choose(normals, 4):
        d = det(a)
        if not d:
            continue
        b = tuple(det([r[:j]+(-1,)+r[j+1:] for r in a]) for j in range(4))
        if all((dot(b, v)+d)*d >= 0 for v in normals):
            check(all(x % d == 0 for x in b), "nonintegral vertex")
            vertices.add(tuple(x//d for x in b))
    check(vertices <= set(p) and len(vertices) >= 5, "polar vertices")
    qm = {x for x in box(q) if all(dot(x, y) >= -1 for y in vertices)}
    check(qm == set(q) and len(qm) == len(q), "dual point list")
    pm = set()
    for x in box(vertices):
        s = [dot(x, y) for y in normals]
        if min(s) == -1 and s.count(-1) >= 2:
            pm.add(x)
    check(pm == set(p[1:]) and len(pm)+1 == len(p), "ray list")
    check(q[0] == p[0] == (0,)*4 and p[1] == (1,0,0,0), "origin and sign")


def dual(p, q, face):
    return tuple(w for w in q if all(dot(w, p[j]) == -1 for j in face))


def support_type(a):
    # Returns dimension of the affine span. All differences must generate
    # a saturated sublattice. Width one is tested for the rationality argument.
    check(len(a) >= 2 and all(w[0] % 2 for w in a), "missing monomial")
    rows = [sub(w, a[0]) for w in a[1:]]
    check(not any(minors(rows, 3)), "Newton dimension")
    r = 2 if any(minors(rows, 2)) else 1
    check(gcd(*minors(rows, r)) == 1, "character saturation")
    if r == 2:
        check(any(max(vals)-min(vals) == 1 for vals in
                  ([dot(w,u) for w in a] for u in product(range(-1,2), repeat=4))),
              "lattice width")
    return r


def two_faces(p, q):
    sets = [{j for j,v in enumerate(p) if dot(v,w) == -1} for w in q[1:]]
    out = {}
    for f in sorted({tuple(sorted(a & b)) for a,b in choose(sets,2) if len(a & b) >= 3}):
        for i,j in choose(range(4),2):
            xy = {k:(p[k][i], p[k][j]) for k in f}
            x,y = xy[f[0]]
            if any((a-x)*(d-y) != (c-x)*(b-y)
                   for (a,b),(c,d) in choose(xy.values(),2)):
                out[f] = xy
                break
    return out


def slack(xy, tri, h):
    i,j,k = tri
    x,y = xy[i]
    a,b = xy[j]
    c,d = xy[k]
    area = (a-x)*(d-y)-(b-y)*(c-x)
    if not area:
        return
    u = (h[j]-h[i])*(d-y)-(h[k]-h[i])*(b-y)
    v = (h[k]-h[i])*(a-x)-(h[j]-h[i])*(c-x)
    for z,(s,t) in xy.items():
        if z not in tri:
            yield z, area*(area*(h[z]-h[i])-u*(s-x)-v*(t-y))


def triangulation(faces,h):
    res = set()
    for f,xy in faces.items():
        covered = set()
        for tri in choose(f,3):
            tight = False
            for _,val in slack(xy,tri,h):
                if val < 0:
                    break
                tight |= val == 0
            else:
                (x,y),(a,b),(c,d) = (xy[k] for k in tri)
                if (a-x)*(d-y) == (b-y)*(c-x):
                    continue
                check(not tight, "nontriangular endpoint")
                res.add(tri)
                covered.update(tri)
        check(covered == set(f), "unused point")
    return res


def edges(t):
    return {e for tri in t for e in choose(tri,2)}


def plane_set(p):
    return {j for j,v in enumerate(p) if tuple(x%2 for x in v) == p[1]}


def audit_surface(p,q,o,ed,t,seen):
    check(set().union(*t) == set(range(1,len(p))), "triangle coverage")
    for a in t | edges(t):
        if a in seen:
            continue
        seen.add(a)
        check(len(set(a) & o) <= 1, "O7 collision")
        check(gcd(*minors([p[j] for j in a],len(a))) == 1, "singular cone")
        da = dual(p,q,a)
        if len(a)==3:
            check(len(da) in (2,3), "dual length")
            if not o.intersection(a):
                check(len(da)==2, "O3 multiplicity")
                check(tuple(sum(z)%2 for z in zip(*(p[j] for j in a))) == p[1],
                      "O3 parity")
        elif not o.intersection(a):
            check(tuple(sum(z)%2 for z in zip(*(p[j] for j in a))) != p[1],
                  "extra fixed edge")
        if len(a)==3:
            check(gcd(*minors([sub(w,da[0]) for w in da[1:]],1))==1, "segment lattice")
        if ed.intersection(a):
            r = support_type(da)
            if len(a)==3:
                check(r==1, "triangle dual")
            if len(a)==2 and o.intersection(a):
                check(r==2 or len(da)==2, "split intersection")


def counts(t,o,ed):
    f = Counter(j for e in edges(t) if o.intersection(e) for j in e if j in ed)
    u = Counter(j for a in t if not o.intersection(a) for j in a if j in ed)
    return f, {j:2*f[j]+u[j] for j in ed}


def shape(f,ed):
    return tuple(sum(f[j]==i for j in ed) for i in range(8))


def reflect(tag,v):
    a,b,c,d = v
    return (a,c-d,b+d,d) if tag==4 else (a,b,d,c)


def local(q, b_parity, correction=1, k=None):
    # q are D.C entries. s is O.C.
    s = sum(a*b for a,b in zip(q,b_parity))
    check(sorted(q)==[-1,-1,1,1] and abs(s)==1, "wall B pairing")
    if k is None:
        k = (s+1)//2
    check(2*k==1+s, "twisted duality")
    for a in q:
        check({k-(s+a)//2,k-(s-a)//2}=={0,1}, "local resolution")
        # constant and x^2 coefficients of new action minus old (before 1/g_s)
        tree = (0,-F(a,2))
        curvature = (-F(correction*a,24),0)
        # Li2 inversion, with the factor pi^2 removed.
        bracket = (-F(1,6),-2)
        delta = tuple(x+y-F(a,4)*z for x,y,z in zip(tree,curvature,bracket))
        check(delta==(0,0), "action discontinuity")
    return k


def candidates(t,p,h,g):
    opposite = defaultdict(list)
    for tri in t:
        for v in tri:
            opposite[tuple(x for x in tri if x!=v)].append(v)
    for (a,b),others in opposite.items():
        for c,d in choose(sorted(others),2):
            if sub(p[a],p[c]) != sub(p[d],p[b]):
                continue
            x = h[c]+h[d]-h[a]-h[b]
            y = g[c]+g[d]-g[a]-g[b]
            if x>0>y:
                yield F(x,x-y), (a,b,c,d)


def support_interval(xy,tri,h,g,start,end):
    # Each birth or death lies on one and only one common supporting square.
    ties = [set(), set()]
    for (i,v),(j,w) in zip(slack(xy,tri,h),slack(xy,tri,g)):
        check(i==j, "alignment")
        for k,(r,extra) in enumerate((start,end)):
            y = (r.denominator-r.numerator)*v+r.numerator*w
            check(y>=0, "path below supporting plane")
            if not y:
                ties[k].add(i)
    for tie,(_,extra) in zip(ties,(start,end)):
        check(tie == (set() if extra is None else {extra}), "non-simple wall")


def walk(p,q,faces,o,ed,h,g,t,goal,seen):
    t = t.copy()
    born = {a:(F(0),None) for a in t}
    places = {a:xy for f,xy in faces.items() for a in t if set(a)<=xy.keys()}
    last = F(0)
    path = []
    _,chi = counts(t,o,ed)
    while t!=goal:
        options = sorted(candidates(t,p,h,g))
        check(bool(options), "path stuck")
        time,quad = options[0]
        check(last<time<1, "wall order")
        last = time
        a,b,c,d = quad
        where = [xy for xy in faces.values() if set(quad)<=xy.keys()]
        check(len(where)==1, "wall face")
        xy = where[0]
        seg = dual(p,q,quad)
        check(len(seg)==2 and gcd(*sub(*seg))==1, "wall multiplicity")
        check(len(o.intersection(quad))==1, "wall plane count")
        signs = (-1,-1,1,1)
        window = local(signs, [int(j in o) for j in quad])
        check(sum(signs)==0, "crepant")
        for j in quad:
            tri = tuple(sorted(set(quad)-{j}))
            if j in (c,d):
                support_interval(xy,tri,h,g,born.pop(tri),(time,j))
                t.remove(tri)
            else:
                check(tri not in t, "old diagonal")
                t.add(tri)
                places[tri] = xy
                born[tri] = time,j
        audit_surface(p,q,o,ed,t,seen)
        _,chinew = counts(t,o,ed)
        change = dict(zip(quad,signs))
        check(all(chinew[j]-chi[j]==change.get(j,0) for j in ed), "Euler jump")
        chi = chinew
        path.append((time,quad,window))
    for a in t:
        support_interval(places[a],a,h,g,born[a],(F(1),None))
    return path


def log_n(n):
    # log(n) = m log 2 + log(n/2^m); rational lower/upper rounding.
    def series(x):
        z = (x-1)/(x+1)
        lo = 2*sum(z**k/k for k in range(1,52,2))
        return lo,lo+2*z**53/(53*(1-z*z))
    m = n.bit_length()-1
    a,b = series(F(2))
    c,d = series(F(n,2**m))
    scale = 10**32
    return F(int((m*a+c)*scale),scale), F(int((m*b+d)*scale)+1,scale)


def zeta_prime():
    # Euler--Maclaurin at s=-1 with 8 Bernoulli terms and integral remainder.
    n = 16
    bern = [F(1)]
    for a in range(1,17):
        bern.append(-sum(comb(a+1,j)*bern[j] for j in range(a))/(a+1))
    check(bern[2]==F(1,6) and bern[16]==-F(3617,510), "Bernoulli")
    center = -F(n*n,4)+F(1,12)
    for j in range(2,9):
        center -= bern[2*j]*factorial(2*j-3)/(factorial(2*j)*n**(2*j-2))
    err = F(4*factorial(14),6**16 * 14 * n**14)
    lo,hi = center-err,center+err
    for j in range(1,n+1):
        weight = -j if j<n else F(n*n-n,2)+F(1,12)
        a,b = log_n(j)
        lo += min(weight*a,weight*b)
        hi += max(weight*a,weight*b)
    return lo,hi


def exp_bounds(a,b):
    # Positive argument. Round outwards before Taylor evaluation.
    check(0<a<b<16, "range")
    unit = 10**22
    x,y = F(int(a*unit),unit),F(int(b*unit)+1,unit)
    def partial(t):
        acc = F(1)
        for j in range(96,0,-1):
            acc = 1+acc*t/j
        return acc
    return partial(x),partial(y)+y**97/factorial(97)/(1-y/98)


def enclosure(name,bounds,digits=14):
    a,b = bounds
    den = 10**digits
    lo,hi = (a*den)//1, -((-b*den)//1)
    check(hi-lo<=2 and a<b, "interval width")
    def dec(x):
        s = str(abs(x)).zfill(digits+1)
        return ('-' if x<0 else '')+s[:-digits]+'.'+s[-digits:]
    print(name, '['+dec(lo)+', '+dec(hi)+']')


def fermions(nreal=8):
    a,b = zeta_prime()
    check(nreal%2==0, "pairing")
    # nreal/2 complex chiral determinants, zeta(D- D+) = 2 zeta_R(2s-1).
    lo,hi = -nreal*b,-nreal*a
    z = exp_bounds(lo,hi)
    check(F(37,10)<z[0]<z[1]<F(38,10), "fermion multiplicity")
    return (a,b),z,exp_bounds(5*lo,5*hi)


def charge(p,o,weight,cf):
    # Test inclusion in the integral principal-divisor lattice directly,
    # by a unimodular ray submatrix on the active set when available.
    used = [j for j in range(2,len(p)) if j!=cf]
    a = next(js for js in choose(used,4) if abs(det([p[j] for j in js]))==1)
    mat = [p[j] for j in a]
    rhs = [F(weight[j],6 if j in o else 1) for j in a]
    u = tuple(det([v[:k]+(z,)+v[k+1:] for v,z in zip(mat,rhs)])/F(det(mat))
              for k in range(4))
    check(all(dot(v,u)*(6 if j in o else 1)==weight[j] for j,v in enumerate(p)),
          "principal weights")
    check(gcd(*weight)==1 and weight[1]==weight[cf]==0 and sum(weight)==0,
          "active primitive relation")


def involution(p,q,o,tag):
    m = [p.index(reflect(tag,v)) for v in p]
    check(m[1]==1 and all(m[m[j]]==j for j in m) and {m[j] for j in o}==o,
          "orientifold symmetry")
    check({tuple(dot(w,reflect(tag,e)) for e in
                 ((1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1))) for w in q} == set(q),
          "dual symmetry")
    return m


def weights(p,o,u):
    return [dot(v,u)*(6 if j in o else 1) for j,v in enumerate(p)]


def nonresonance(tag,p,o):
    cf = {1:10,4:8,5:13}[tag]
    omitted = [1,2] if tag==1 else [1]
    total = tuple(sum((6 if j in o else 1)*x for j,x in enumerate(col))
                  for col in zip(*p))
    check(total=={1:(-1848,-521,-540,-486),4:(-321,-108,-72,36),
                  5:(-375,54,-126,-126)}[tag], "normalization row")
    mins = []
    for banned in (omitted,omitted+[cf]):
        base = [p[j] for j in banned]
        check(any(minors(base,len(base))), "omission rank")
        active = [v for j,v in enumerate(p) if j and j not in banned]
        best = len(p)
        for more in choose(active,3-len(base)):
            a = base+list(more)
            u = tuple((-1)**j*det([v[:j]+v[j+1:] for v in a]) for j in range(4))
            if any(u):
                r = [dot(v,u) for v in active]
                best = min(best,sum(x>0 for x in r),sum(x<0 for x in r))
        mins.append(best)
    check(mins=={1:[37,47],4:[25,25],5:[24,29]}[tag], "support minimum")
    if tag==4:
        charge(p,o,weights(p,o,(0,1,-3,-3)),cf)
    print('minimum signed supports full/retained',mins,'normalization row',total)


def ratios(tag,p,q,o,ed,faces,h,t,f,seen):
    m = involution(p,q,o,tag)
    g = tuple(h[j] for j in m)
    target = triangulation(faces,g)
    check(target=={tuple(sorted(m[j] for j in a)) for a in t}, "reflected lift")
    path = walk(p,q,faces,o,ed,h,g,t,target,seen)
    n,cf,exp,delta = (102,8,-14,147) if tag==4 else (48,13,5,83)
    check(len(path)==n and len(t-target)==delta, "reflection path")
    check(sum(r[2] for r in path)==n//2, "balanced windows")
    for (x,y,k),(x2,y2,k2) in zip(path,reversed(path)):
        check(x+x2==1 and k+k2==1 and
              {m[j] for j in y[:2]}==set(y2[2:]) and
              {m[j] for j in y[2:]}==set(y2[:2]), "reverse path")
    mid = triangulation(faces,tuple(a+b for a,b in zip(h,g)))
    check(mid=={tuple(sorted(m[j] for j in a)) for a in mid}, "midpoint")
    pairs = [(j,k) for j,k in enumerate(m) if j<k]
    e = [(j,k) for j,k in pairs if j in ed]
    s = [(j,k) for j,k in pairs if j in o]
    check((len(e),len(s))==((32,8) if tag==4 else (31,7)), "pair counts")
    check(all((j in ed)==(k in ed) for j,k in pairs), "sector")
    u = (0,-1,1,-1) if tag==4 else (0,0,1,-1)
    w = weights(p,o,u)
    check(all(w[j]==-w[m[j]] and bool(w[j])==(j!=m[j]) for j in m),
          "anti-invariant weights")
    check(gcd(*w)==1 and w[cf]==(2 if tag==4 else 0), "conifold weight")
    check(sum(map(abs,w))==(392 if tag==4 else 326), "absolute weights")
    if tag==5:
        charge(p,o,w,cf)
    check(sum(w[j]*f[j] for j in ed)==exp, "defect exponent")
    print('reflection',tag,'triangles lost',delta,'walls',n,'first',path[0])
    print('  E3 pairs',e)
    print('  stack pairs',s)
    print('  retained pairs',sum(cf not in pair for pair in pairs),
          'weight at omission',w[cf],'defect exponent',exp)


HIST = {
    '1A':(1,3,91,17,3,1,1,0), '1d':(1,3,91,17,3,1,1,0),
    '2A':(1,3,91,17,3,1,1,0), '2d':(1,4,90,17,3,1,1,0),
    '3A':(2,4,91,17,1,1,1,0), '3d':(2,4,91,18,0,1,1,0),
    '4A':(0,2,58,10,3,0,2,0), '4d':(0,2,58,10,3,0,2,0),
    '5A':(0,1,52,20,0,0,1,1), '5d':(0,1,52,20,0,0,1,1)
}


def example(tag):
    p,q,planes = POLY[tag]
    o = set(planes)
    polar_check(p,q)
    check(o==plane_set(p), "O7 list")
    ed = set(range(3 if tag==1 else 2,len(p)))-o
    check((len(ed),len(o)-1)==((117,35) if tag==1 else (75,21)), "sectors")
    duals = Counter((len(dual(p,q,[j])),support_type(dual(p,q,[j]))) for j in ed)
    check(duals==({(2,1):84,(3,2):31,(4,2):1,(5,2):1} if tag==1 else
                   {(2,1):41,(3,2):32,(4,2):2}), "Newton counts")
    faces = two_faces(p,q)
    check(len(faces)==24, "two-faces")
    print('polytope',tag,'rays',len(p)-1,'O7',len(o),'E3',len(ed))
    nonresonance(tag,p,o)
    seen = set()
    ts,fs = {},{}
    for name,h in HEIGHTS.items():
        if (1 if int(name[0])<=3 else int(name[0]))!=tag:
            continue
        check(len(h)==len(p), "lift size")
        t = ts[name] = triangulation(faces,h)
        check(len(t)==(364 if tag==1 else 248), "triangles")
        audit_surface(p,q,o,ed,t,seen)
        f,chi = counts(t,o,ed)
        fs[name] = f
        check(shape(f,ed)==HIST[name], "curve histogram")
        cf = {1:10,4:8,5:13}[tag]
        check(cf in ed and f[cf]==(5 if tag==1 else 6), "omitted sector")
        print(name,'O3',sum(not o.intersection(a) for a in t),
              'curves',sum(f.values()),'histogram',shape(f,ed),
              'sum E3 Euler',sum(chi.values()))
        print('  f_j from ray 1 (dot = outside E3 list)',
              ''.join(str(f[j]) if j in ed else '.' for j in range(1,len(p))))
    if tag==1:
        for a,b,n in [('1A','1d',1),('2A','2d',1),('3A','3d',1),
                      ('1d','2d',1),('1d','3d',8)]:
            path = walk(p,q,faces,o,ed,HEIGHTS[a],HEIGHTS[b],ts[a],ts[b],seen)
            check(len(path)==n, "phase path")
            print('path',a,b,'walls',n,'first',path[0])
        w = weights(p,o,(0,0,0,1))
        check(w[1]==w[2]==w[10]==0 and gcd(*w)==1, "shared weights")
        vals = [sum(w[j]*fs[k][j] for j in ed) for k in ('1d','2d','3d')]
        check(vals==[-359,-360,-341], "shared defect powers")
        print('  fourth-coordinate defect exponents',vals)
    else:
        k = str(tag)+'d'
        check(ts[k]==ts[str(tag)+'A'], "AdS/dS fan")
        ratios(tag,p,q,o,ed,faces,HEIGHTS[k],ts[k],fs[k],seen)


def controls():
    p,q,planes = POLY[5]
    o = set(planes)
    w = weights(p,o,(0,0,1,-1))
    w[15] += 1
    signs = (-1,-1,1,1)
    b = (1,0,0,0)
    h = HEIGHTS['5d']
    g = [h[j] for j in involution(p,q,o,5)]
    xy = next(xy for xy in two_faces(p,q).values() if {10,90,48,87}<=xy.keys())
    trials = [
        ('remove O7 at first wall',lambda: local(signs,(0,)*4),'wall B pairing'),
        ('reverse window',lambda: local(signs,b,k=1),'twisted duality'),
        ('omit curvature',lambda: local(signs,b,0),'action discontinuity'),
        ('wrong curvature sign',lambda: local(signs,b,-1),'action discontinuity'),
        ('move first wall to zero',
         lambda: support_interval(xy,(10,90,48),h,g,(F(0),None),(F(0),87)),
         'non-simple wall'),
        ('shift one exponent',lambda: charge(p,o,w,13),'principal weights'),
        ('double fermions',lambda: fermions(16),'fermion multiplicity'),
        ('index-two segment',lambda: support_type([(-1,0,0,0),(-1,0,2,0)]),
         'character saturation'),
        ('delete all lift differences',
         lambda: triangulation(two_faces(p,q),(0,)*len(p)),'nontriangular endpoint'),
    ]
    for name,fn,expected in trials:
        try:
            fn()
        except Failure as err:
            if str(err)!=expected:
                raise
            print('REJECT',name,'->',err)
        else:
            raise Failure('surviving mutant: '+name)
    print('negative controls rejected',len(trials))


if __name__ == '__main__':
    print('PC-11325 | exact geometry and free charged-sector checks')
    for key in POLY:
        example(key)
    zp,Z,Z5 = fermions()
    enclosure("zeta_R'(-1)",zp)
    enclosure('Z',Z)
    enclosure('Z^5',Z5,12)
    controls()
    print('PASS | physical analytic continuation and full string normalization remain unverified')

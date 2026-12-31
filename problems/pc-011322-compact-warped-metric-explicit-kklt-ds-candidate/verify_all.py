"""PC-11322. Integer geometry, polynomial and rational interval certificates.
Run with python3 -I -B verify_all.py. No input files or network needed.
Raw integer facts from the public data.p identified in proof.md, reindexed
only where stated. No pickle is loaded. Python 3.9+.
"""
from fractions import Fraction as Rat
from itertools import combinations, product
from collections import Counter, defaultdict
from math import gcd
from functools import lru_cache


class Invalid(Exception):
    pass


def check(ok, reason):
    if not ok:
        raise Invalid(reason)


def rows(raw, n=4):
    nums = tuple(map(int, raw.split()))
    check(len(nums) % n == 0, "incomplete data")
    return tuple(nums[j:j+n] for j in range(0, len(nums), n))


# The points prefixes are indexed from 0 including the origin.

P1 = rows("""
0 0 0 0   1 0 0 0   0 1 0 0   1 0 2 0   -19 -2 -6 -10   -9 -2 -6 0
-7 0 -2 -4   -1 -2 -2 4   1 -2 4 0   1 0 0 2   1 0 1 0   3 -2 2 4
3 -2 4 2   -18 -2 -6 -9   -17 -2 -6 -8   -17 -2 -5 -9   -16 -2 -6 -7   -15 -2 -6 -6
-15 -2 -4 -8   -14 -2 -6 -5   -13 -2 -6 -4   -13 -2 -3 -7   -13 -1 -4 -7   -12 -2 -6 -3
-11 -2 -6 -2   -11 -2 -2 -6   -10 -2 -6 -1   -9 -2 -1 -5   -9 -1 -3 -5   -7 -2 -5 1
-7 -2 0 -4   -6 -1 -4 0   -5 -2 -4 2   -5 -2 1 -3   -5 0 -1 -3   -4 -1 -3 0
-3 -2 -3 3   -3 -2 2 -2   -3 0 -2 0   -3 0 -1 -2   -3 0 0 -2   -1 -2 3 -1
-1 0 1 -1   0 -2 -1 4   0 -1 -1 2   0 -1 -1 3   1 -2 0 4   1 -1 2 0
1 -1 3 0   1 0 0 1   2 -2 1 4   2 -2 4 1   2 -1 1 2   2 -1 1 3
2 -1 2 1   2 -1 3 1   3 -2 3 3   -16 -2 -5 -8   -15 -2 -5 -7   -14 -2 -5 -6
-14 -2 -4 -7   -13 -2 -5 -5   -13 -2 -4 -6   -12 -2 -5 -4   -12 -2 -4 -5   -12 -2 -3 -6
-12 -1 -4 -6   -11 -2 -5 -3   -11 -2 -4 -4   -11 -2 -3 -5   -11 -1 -4 -5   -11 -1 -3 -6
-10 -2 -5 -2   -10 -2 -4 -3   -10 -2 -3 -4   -10 -2 -2 -5   -10 -1 -4 -4   -9 -2 -5 -1
-9 -2 -4 -2   -9 -2 -3 -3   -9 -2 -2 -4   -9 -1 -4 -3   -9 -1 -2 -5   -8 -2 -5 0
-8 -2 -4 -1   -8 -2 -3 -2   -8 -2 -2 -3   -8 -2 -1 -4   -8 -1 -4 -2   -8 -1 -3 -4
-7 -2 -4 0   -7 -2 -3 -1   -7 -2 -2 -2   -7 -2 -1 -3   -7 -1 -4 -1   -7 -1 -3 -3
-7 -1 -2 -4   -7 -1 -1 -4   -6 -2 -4 1   -6 -2 -3 0   -6 -2 -2 -1   -6 -2 -1 -2
-6 -2 0 -3   -6 -1 -3 -2   -6 0 -2 -3   -5 -2 -3 1   -5 -2 -2 0   -5 -2 -1 -1
-5 -2 0 -2   -5 -1 -3 -1   -5 -1 -1 -3   -5 -1 0 -3   -5 0 -2 -2   -4 -2 -3 2
-4 -2 -2 1   -4 -2 -1 0   -4 -2 0 -1   -4 -2 1 -2   -4 -1 -3 1   -4 0 -2 -1
-3 -2 -2 2   -3 -2 -1 1   -3 -2 0 0   -3 -2 1 -1   -3 -1 0 -2   -3 -1 1 -2
-2 -2 -2 3   -2 -2 -1 2   -2 -2 0 1   -2 -2 1 0   -2 -2 2 -1   -2 -1 -2 1
-2 -1 -2 2   -1 -2 -1 3   -1 -2 0 2   -1 -2 1 1   -1 -2 2 0   -1 -1 1 -1
-1 -1 2 -1   -1 0 -1 0   -1 0 -1 1   -1 0 0 -1   0 -2 0 3   0 -2 1 2
0 -2 2 1   0 -2 3 0   1 -2 1 3   1 -2 2 2   1 -2 3 1   1 -1 0 2
1 -1 0 3   1 0 1 1   2 -2 2 3   2 -2 3 2   2 -1 2 2
""", 4)

Q1 = rows("""
0 0 0 0   1 -1 -1 -1   -1 2 1 1   -1 -1 0 0   -1 -1 2 0   -1 -1 2 1
-1 0 0 2   -1 -1 0 2   -1 0 0 1   -1 0 1 0   -1 -1 0 1   -1 -1 1 0
-1 -1 1 1   -1 0 1 1   -1 1 1 1   0 -1 0 0
""", 4)

O7_1 = tuple(map(int, """
1 3 4 5 6 7 8 9 11 12 14 17 18 20 24 25 30 32 37 38 40 46 62 68 78 80 90 92 106 108 112 120 122 134
136 147
""".split()))

P4 = rows("""
0 0 0 0   1 0 0 0   -1 0 2 -2   -1 4 -2 -2   -5 -4 -2 2   -5 0 -2 -2
-1 -4 2 2   -1 0 -2 2   0 0 1 -1   0 2 -1 -1   1 -2 2 2   1 0 0 2
1 0 2 0   1 2 0 0   -5 -3 -2 1   -5 -2 -2 0   -5 -1 -2 -1   -4 -4 -1 2
-4 -3 -2 2   -4 0 -1 -2   -4 1 -2 -2   -3 -4 0 2   -3 -2 -2 2   -3 0 0 -2
-3 2 -2 -2   -2 -4 1 2   -2 -2 -1 1   -2 -1 -2 2   -2 0 -1 -1   -2 0 1 -2
-2 3 -2 -2   -1 -3 2 1   -1 -2 2 0   -1 -1 2 -1   -1 1 -2 1   -1 1 1 -2
-1 2 -2 0   -1 2 0 -2   -1 3 -2 -1   -1 3 -1 -2   0 -3 2 2   0 -2 1 1
0 0 -1 1   0 0 -1 2   0 0 2 -1   0 3 -1 -1   1 -1 1 1   1 -1 1 2
1 -1 2 1   1 0 0 1   1 0 1 0   1 1 0 0   1 1 0 1   1 1 1 0
-4 -3 -1 1   -4 -2 -2 1   -4 -2 -1 0   -4 -1 -2 0   -4 -1 -1 -1   -4 0 -2 -1
-3 -3 -1 2   -3 -3 0 1   -3 -2 0 0   -3 -1 -2 1   -3 -1 0 -1   -3 0 -2 0
-3 1 -2 -1   -3 1 -1 -2   -2 -3 0 2   -2 -3 1 1   -2 -2 -1 2   -2 -2 1 0
-2 -1 -1 0   -2 -1 1 -1   -2 0 -2 1   -2 1 -2 0   -2 1 0 -2   -2 2 -2 -1
-2 2 -1 -2   -1 -3 1 2   -1 -2 0 1   -1 -2 0 2   -1 -1 -1 1   -1 -1 -1 2
-1 0 0 -1   -1 1 -1 -1   0 -2 1 2   0 -2 2 1   0 -1 0 2   0 -1 1 0
0 -1 2 0   0 1 -1 0   0 1 -1 1   0 1 0 -1   0 1 1 -1   0 2 -1 0
0 2 0 -1   1 0 1 1
""", 4)

Q4 = rows("""
0 0 0 0   1 -1 -1 -1   -1 1 1 0   -1 0 0 0   -1 0 0 1   -1 0 1 0
-1 1 0 1   -1 1 2 1   -1 2 1 2   -1 1 1 2   -1 1 1 1
""", 4)

O7_4 = tuple(map(int, """
1 2 3 4 5 6 7 10 11 12 13 15 21 22 23 24 32 36 37 62 65 81
""".split()))

P5 = rows("""
0 0 0 0   1 0 0 0   -1 -4 2 2   1 2 0 0   -7 2 -4 -4   -3 2 -4 0
-3 2 0 -4   -1 0 -2 2   -1 0 2 -2   0 -2 1 1   1 -2 2 2   1 0 0 2
1 0 2 0   1 1 0 0   -6 1 -3 -3   -6 2 -4 -3   -6 2 -3 -4   -5 0 -2 -2
-5 2 -4 -2   -5 2 -2 -4   -4 -1 -1 -1   -4 2 -4 -1   -4 2 -1 -4   -3 -2 0 0
-3 1 -2 -2   -2 -3 1 1   -2 1 -3 1   -2 1 1 -3   -2 2 -3 0   -2 2 0 -3
-1 -3 1 2   -1 -3 2 1   -1 -2 0 2   -1 -2 2 0   -1 -1 -1 2   -1 -1 2 -1
-1 1 -2 0   -1 1 0 -2   -1 2 -2 0   -1 2 0 -2   0 -3 2 2   0 0 -1 1
0 0 -1 2   0 0 1 -1   0 0 2 -1   0 2 -1 0   0 2 0 -1   1 -1 1 1
1 -1 1 2   1 -1 2 1   1 0 0 1   1 0 1 0   1 1 0 1   1 1 1 0
-5 1 -3 -2   -5 1 -2 -3   -5 2 -3 -3   -4 0 -2 -1   -4 0 -1 -2   -4 1 -3 -1
-4 1 -1 -3   -4 2 -3 -2   -4 2 -2 -3   -3 -1 -1 0   -3 -1 0 -1   -3 0 -2 0
-3 0 0 -2   -3 1 -3 0   -3 1 0 -3   -3 2 -3 -1   -3 2 -2 -2   -3 2 -1 -3
-2 -2 0 1   -2 -2 1 0   -2 -1 -1 1   -2 -1 1 -1   -2 0 -2 1   -2 0 -1 -1
-2 0 1 -2   -2 1 -2 -1   -2 1 -1 -2   -2 2 -2 -1   -2 2 -1 -2   -1 -1 0 0
-1 1 -2 1   -1 1 1 -2   -1 2 -1 -1   0 -2 1 2   0 -2 2 1   0 -1 0 1
0 -1 0 2   0 -1 1 0   0 -1 2 0   0 1 -1 0   0 1 -1 1   0 1 0 -1
0 1 1 -1   1 0 1 1
""", 4)

Q5 = rows("""
0 0 0 0   1 -1 -1 -1   -1 0 0 0   -1 0 0 1   -1 0 1 0   -1 0 1 1
-1 1 0 1   -1 1 1 0   -1 2 1 2   -1 2 2 1   -1 1 1 1
""", 4)

O7_5 = tuple(map(int, """
1 2 3 4 5 6 7 8 10 11 12 17 18 19 23 32 33 38 39 65 66 70
""".split()))

ADS1 = tuple(map(int, """
8194424 8236109 8194424 8637644 57455075 33969018 27102198 15714420 10031807 8194424 8194424
2478787 2990947 54044965 50824193 52003840 47934593 45201893 46671725 42784362 40516290 41572496
42201138 38552631 36744018 36562633 35261115 31765299 32812404 29021102 27053209 25285306 24271223
22563720 22032602 21070904 19887205 18168675 16670722 17641971 17190307 14035310 12768606 12160638
11943880 11868316 8731199 9088419 9283996 8194424 5552445 6444986 5323825 5251994 5573050 5733965 0
48437782 45177436 42220978 43042497 39515227 39673036 37091184 36719732 37834717 38644394 34912170
33976441 34438369 35507791 36800384 33004410 31624765 31425153 32797235 32733132 31365926 29479190
28715537 29313046 30348545 31667410 30014926 27725647 26379383 26306539 27926525 28299780 29483219
26198905 24359034 23565001 24429719 26601660 26668556 27383655 26741618 25102810 22701342 21326415
21357090 23219387 24324372 23380496 21404459 19380543 18642198 19645569 22442626 22319390 22022472
20374859 20466784 17940009 16450592 16560052 18688946 20371930 18203197 16808219 14701519 13796447
15116142 17566527 17532338 16148002 13433918 11744981 11915469 14344810 16212316 15882756 12626763
10179024 9125368 10712308 13135298 13271371 12373725 12002974 12665936 9287471 7209770 7441004
10241488 6094433 4502136 6688705 8420117 8393560 5457071 3010872 3295270 2725591
""".split()))

DS1 = tuple(map(int, """
8417885 8460969 8417885 8901118 59266020 34950364 27943045 16148419 10387763 8417885 8417885
2545029 3111454 55734702 52403233 53645291 49410606 46583657 48150420 44078655 41731455 42893573
43522563 39696043 37824324 37731120 36286529 32786018 33828867 29849704 27930866 26010972 24958307
23302951 22713941 21672603 20441947 18774621 17144284 18173763 17723170 14512878 13158849 12493326
12271983 12192039 8969423 9376128 9590479 8417885 5701714 6679853 5468009 5392050 5743538 5921813 0
49954227 46580511 43519708 44392725 40719481 40908037 38208892 37849275 39024977 39841265 35952802
35011642 35511731 36595172 37955493 33976807 32574610 32392098 33833298 33723996 32279567 30354565
29588696 30230950 31253730 32663433 30880653 28536414 27168546 27117278 28813764 29131541 30383070
26956729 25076822 24282348 25197769 27372865 27469495 28232091 27586019 25818746 23359407 21961637
22016980 23963294 25042043 24089427 22015505 19948416 19209297 20269280 23093135 23012285 22722129
20980716 21043893 18453834 16937777 17074249 19294898 20946984 18729333 17283165 15126497 14217525
15601127 18114076 18092947 16596513 13813528 12089390 12288786 14819104 16666533 16323485 12975951
10469734 9404167 11065341 13547520 13700235 12719357 12333966 13041515 9543542 7417790 7679372
10590538 6262124 4640851 6917642 8648681 8620853 5606122 3093794 3408714 2800155
""".split()))

O3_1 = rows("""
1 44 139   49 145 151   117 131 139   14 56 59   18 75 80   26 109 123
18 94 102   65 69 103   80 87 118   42 43 148   42 44 149   25 30 93
99 106 114   72 78 84   40 129 144   15 88 94   15 69 75   120 127 142
97 104 112   1 93 118   122 128 143   41 124 137   33 81 96   25 76 82
20 64 74   84 90 99   14 21 70   47 50 54   1 80 118   1 117 139
35 112 125   26 96 110   22 66 71   32 123 136   55 128 143   50 144 147
1 21 103   83 90 98   28 82 97   22 102 108   49 51 148   49 52 149
12 56 57   20 95 109   46 50 53   71 76 83   87 93 118   98 104 113
42 125 132   62 66 72   14 27 95   28 30 117   40 46 136   115 128 134
74 86 92   126 132 141   59 64 68   92 100 115   1 69 103
""", 3)

ADS2 = tuple(map(int, """
8816429 8861072 8816429 9339104 62197148 36628664 29318528 16915883 10929061 8816429 8816429
2665556 3281571 58485460 54981702 56302088 51836069 48862698 50537768 46229594 43760527 45024890
45672420 41620968 39651574 39609909 38035160 34424091 35493170 31280899 29331572 27258427 26151044
24478125 23834174 22710570 21417428 19728036 17963647 19060474 18597811 15257637 13807599 13087304
12854531 12771036 9395067 9844378 10077340 8816429 5972616 7032885 5726966 5647671 6026410 6222032
0 52421693 48874411 45656482 46588216 42711917 42923547 40072231 39708506 40958371 41802095
37699622 36723926 37264437 38388975 39832938 35621632 34162229 33984851 35513371 35369911 33836554
31826712 31036790 31725404 32772596 34282392 32364947 29915444 28492208 28452583 30249057 30541044
31870380 28252969 26292204 25470836 26447388 28691273 28806928 29622707 28956785 27057016 24485961
23031220 23103459 25162000 26254421 25267371 23072450 20913066 20150617 21278178 24204817 24148127
23854985 21998266 22050349 19341812 17762147 17919436 20265811 21948441 19631393 18109599 15856917
14914702 16382781 19010933 18998902 17388207 14475826 12676955 12900072 15571261 17461251 17101358
13595252 10972796 9866069 11625258 14221201 14390221 13325456 12920594 13675949 9999591 7776812
8065082 11135507 6561862 4869225 7274820 9058726 9029796 5871800 3242186 3585319 2932986
""".split()))

DS2 = tuple(map(int, """
8968353 9013854 8968353 9510111 63356106 37278983 29860175 17208983 11146904 8968353 8968353
2711024 3351990 59570264 55997990 57352022 52789399 49757767 51482266 47071464 44553677 45867758
46520335 42370620 40362375 40353839 38712834 35072591 36148220 31832662 29887181 27740709 26610239
24944346 24273637 23111326 21790450 20107653 18279848 19407066 18941232 15554527 14060532 13312905
13076714 12990885 9556865 10028263 10270070 8968353 6074663 7175177 5825295 5743790 6136816 6340423
0 53394770 49777604 46495689 47453990 43492966 43717888 40800419 40438427 41720757 42573420
38380574 37395469 37954516 39092897 40573455 36260892 34781918 34609680 36175961 36014353 34440008
32400469 31603691 32314521 33364802 34920471 32939049 30450125 29007936 28976183 30815252 31088461
32453728 28754986 26764150 25936456 26939577 29201677 29329527 30169484 29496930 27534017 24921547
23447113 23529239 25635220 26726064 25728218 23479457 21287374 20518855 21676415 24635427 24594370
24301496 22395284 22436709 19683635 18081890 18250597 20649533 22333242 19980151 18427358 16138594
15187835 16691159 19363055 19355798 17690403 14729814 12903919 13139686 15869382 17766231 17398446
13830999 11166510 10046866 11847540 14485617 14662154 13557915 13144400 13922359 10172701 7914832
8216779 11352377 6675346 4958926 7416819 9214347 9184710 5973080 3298298 3655549 2983624
""".split()))

O3_2 = rows("""
1 44 139   49 145 151   117 131 139   14 56 59   18 75 80   26 109 123
18 94 102   65 69 103   80 87 118   42 43 148   42 44 149   25 30 93
99 106 114   72 78 84   40 129 144   15 88 94   15 69 75   120 127 142
97 104 112   1 93 118   122 128 143   41 124 137   33 81 96   25 76 82
20 64 74   84 90 99   14 21 70   47 50 54   1 80 118   1 117 139
35 112 125   26 96 110   22 66 71   32 123 136   55 128 143   50 144 147
1 21 103   83 90 98   1 54 150   28 82 97   22 102 108   49 51 148
49 52 149   12 56 57   20 95 109   46 50 53   71 76 83   87 93 118
98 104 113   42 125 132   62 66 72   14 27 95   28 30 117   40 46 136
115 128 134   74 86 92   126 132 141   59 64 68   92 100 115   1 69 103
""", 3)

ADS3 = tuple(map(int, """
9263390 9311496 9263390 9841740 65450121 38457005 30857273 17739571 11551519 9263390 9263390
2800867 3487266 61521896 57836885 59244782 54507911 51381137 53193671 48589525 45990706 47391416
48053098 43719625 41648754 41705411 39929897 36247665 37340553 32821256 30900454 28620223 27440528
25791126 25076797 23845601 22454916 20803758 18871390 20052280 19582022 16094756 14529704 13717602
13487659 13389879 9855712 10374097 10631155 9263390 6260218 7435465 6015945 5923094 6349411 6562807
0 55147396 51407697 48008678 49014378 44904369 45160931 42113642 41756622 43095120 43967755
39609390 38618761 39204399 40368358 41915719 37412795 35901825 35738302 37371212 37187484 35526635
33445759 32633356 33389237 34438706 36076107 33974218 31414743 29940409 29923143 31836958 32079129
33517094 29668842 27619014 26791103 27833943 30125976 30284219 31166108 30477041 28391041 25708992
24199589 24299204 26490230 27587911 26571418 24212856 21973637 21194017 22406800 25422633 25410258
25114896 23134386 23131698 20299875 18660653 18849460 21343210 23030274 20620960 19008434 16649257
15696242 17252551 20009991 20006730 18231167 15190479 13313358 13572426 16410450 18326162 17935832
14252909 11525554 10383876 12259460 14975374 15160765 13994746 13559383 14386303 10482442 8164629
8491580 11746248 6878238 5130834 7674423 9505580 9472631 6170280 3399113 3783329 3082479
""".split()))

DS3 = tuple(map(int, """
9412419 9461320 9412419 10005966 66557837 39088821 31376352 18026767 11754958 9412419 9412419
2845630 3551426 62560376 58810862 60248034 55423125 52241532 54095493 49400437 46755898 48195735
48864499 44444437 42337095 42414520 40587569 36865170 37968598 33358601 31428526 29089301 27888389
26233400 25498233 24235724 22819818 21162640 19179423 20386168 19911128 16374318 14772730 13939063
13705494 13605768 10014564 10549511 10813550 9412419 6360683 7567686 6112525 6017826 6455358
6674976 0 56078686 52273369 48814511 49842657 45655618 45921883 42815592 42457481 43824089 44707409
40267136 39264658 39865314 41044781 42624010 38031655 36499531 36338230 38004254 37808048 36112085
34000295 33178804 33952926 35010614 36686209 34532193 31933079 30438218 30425714 32377319 32609278
34077952 30156444 28075838 27238962 28304528 30621554 30788177 31690316 30993186 28855679 26131944
24601358 24707696 26941125 28044261 27015024 24609212 22336292 21548224 22786833 25840674 25837895
25540929 23517864 23508821 20632554 18969872 19166879 21707981 23405773 20959697 19318408 16922894
15958774 17546257 20347138 20346844 18526998 15438254 13533278 13801709 16692860 18624112 18226675
14483880 11714114 10557598 12470019 15228167 15419357 14221893 13778652 14624350 10652163 8298759
8636111 11950450 6989544 5216872 7808032 9658468 9624903 6269600 3454136 3849326 3132123
""".split()))

O3_3 = rows("""
1 44 139   49 145 151   117 131 139   14 56 59   18 75 80   26 109 123
18 94 102   32 110 124   65 69 103   80 87 118   42 43 148   42 44 149
25 30 93   99 106 114   72 78 84   40 129 144   15 88 94   15 69 75
120 127 142   21 65 103   97 104 112   1 93 118   122 128 143   41 124 137
33 81 96   54 150 153   25 76 82   20 64 74   84 90 99   14 21 70
47 50 54   1 80 118   1 117 139   68 73 85   57 58 63   35 112 125
26 96 110   22 66 71   32 123 136   55 128 143   101 116 122   50 144 147
1 21 103   83 90 98   18 60 62   1 54 150   28 82 97   22 102 108
49 51 148   49 52 149   12 56 57   20 95 109   46 50 53   71 76 83
87 93 118   98 104 113   54 55 153   42 125 132   62 66 72   14 27 95
28 30 117   40 46 136   115 128 134   74 86 92   126 132 141   59 64 68
92 100 115   1 69 103
""", 3)

ADS4 = tuple(map(int, """
3997925 6032200 6578505 4562442 14613585 13295854 5918295 6262111 5872546 5279649 0 2028665 2042838
2019077 13929850 13447032 13261865 12112826 12034307 11217573 10314795 9788001 9730330 9354071
7447095 7744365 10280011 7834960 9615486 7824884 4732641 5699645 5701528 6033879 5434532 5585426
4759186 4794593 4428632 4443636 2911053 5926613 6109615 3997925 4051616 3255155 3011548 979396
992549 3997925 3997925 3997925 1799934 1818977 11434914 11174759 11056146 10579212 10975541
10270078 9403916 9219813 8927833 8800132 9013730 8027297 7548388 8265357 6982177 7293766 7097772
7178544 9670256 7362412 6869808 6059371 6658846 5360865 5651346 4775179 7837175 4595069 7830816
5277869 7578300 6643985 2269034 2783092 2960691 5741266 3202803 5334091 3312167 5318590 3342724
3031760 3049283 973310
""".split()))

DS4 = tuple(map(int, """
3975285 5996937 6542415 4536823 14526748 13218805 5883781 6225819 5839342 5249367 0 2018106 2032218
2008575 13847646 13368143 13184600 12041102 11962991 11153261 10255303 9730212 9672846 9301133
7404368 7698891 10219285 7789013 9559679 7781209 4705549 5667135 5669663 6000517 5403502 5554692
4732482 4768293 4403955 4418787 2894142 5892066 6074124 3975285 4029595 3237397 2993987 974417
987477 3975285 3975285 3975285 1791560 1809360 11367806 11108975 10991848 10517357 10912234
10210442 9348372 9166105 8876456 8748567 8962391 7980567 7504713 8218378 6941063 7251688 7056092
7137790 9613667 7321098 6829936 6024483 6621676 5330159 5619569 4747163 7791159 4568253 7784825
5247251 7534926 6605617 2255863 2767651 2943847 5708492 3185441 5303558 3294134 5288432 3324770
3015823 3032691 968424
""".split()))

O3_4 = rows("""
37 91 94   8 44 50   39 40 45   66 75 77   17 54 62   28 32 72
13 25 71   26 69 82   24 39 78   18 57 63   45 46 48   33 41 90
33 42 91   15 27 71   33 73 74   29 66 77   15 55 57   17 59 69
24 40 79   13 16 53   33 74 76   56 58 65   29 34 77   42 46 87
18 19 66   82 85 87   16 25 79   30 40 88   38 93 95   16 59 67
30 39 86   62 73 74   19 27 84   63 70 72   18 27 83   13 54 56
24 60 68   30 68 70   53 55 60   32 86 89
""", 3)

ADS5 = tuple(map(int, """
8356737 11494960 3320043 6173127 24150258 18626861 12684320 11524890 5288303 7381133 355644 5322235
1427333 8356737 20152338 22391951 20976092 16316510 20836432 17972198 12750711 19619241 15241182
9347134 17780640 6242649 14934359 8887039 15274165 10730423 4708972 3308324 6373248 3570303 8770839
4275410 15019915 12044359 12036556 8933390 1701909 11476640 8356737 8356737 3253330 9043392 7429250
5903351 2685716 0 8356737 6414484 5525343 3619478 18289557 16933981 19091736 14418389 13149730
16746450 13983607 17503797 16047207 10803864 9618626 12800464 10220801 15606651 11299270 16227573
14361702 13256982 7558137 6333888 9050041 6794188 11914550 13834165 7645895 16108795 14665537
13059083 11540591 10354315 11605152 6856147 10118968 3327779 1591591 8906653 5638560 7490169
2082321 11574699 8478401 10073857 5084029 2717047
""".split()))

DS5 = tuple(map(int, """
8448758 11620907 3352453 6244350 24416993 18836385 12825584 11651061 5346990 7460122 359082 5381498
1444227 8448758 20373881 22640146 21208212 16494794 21068560 18171472 12888740 19838665 15410509
9447032 17976604 6307601 15099359 8985916 15446794 10850594 4756730 3341911 6440142 3608251 8864454
4321986 15187253 12177541 12173825 9034165 1717976 11602459 8448758 8448758 3289894 9146829 7513661
5967925 2714897 0 8448758 6485429 5587872 3661021 18491030 17120561 19303929 14575563 13293815
16931671 14138123 17699431 16226103 10919775 9723074 12940179 10333229 15779893 11424477 16410001
14522892 13404998 7637574 6401512 9145214 6868187 12044094 13985641 7730260 16287316 14827458
13206605 11670376 10466670 11734599 6933171 10233695 3362672 1607906 9002941 5699340 7571746
2105141 11703845 8573714 10185402 5141715 2748004
""".split()))

O3_5 = rows("""
21 59 67   61 70 81   13 23 76   63 72 74   20 58 66   8 24 82
56 62 73   26 43 84   29 71 73   62 71 73   24 30 72   21 36 79
25 27 83   60 68 80   19 57 63   33 41 89   45 52 95   45 81 85
15 55 61   26 67 77   13 53 56   44 51 93   14 55 60   25 66 75
54 57 59   40 41 49   29 39 86   44 80 85   41 83 93   39 48 87
66 73 75   15 23 79   34 74 77   19 76 82
""", 3)


# Entries give the rays, dual points, input heights, stored orientifold
# lists, deleted ray, distinguished character and mirror Hodge number.
CASES = (
    (P1, Q1, ADS1, DS1, O3_1, O7_1, 10, 2, 8),
    (P1, Q1, ADS2, DS2, O3_2, O7_1, 10, 2, 8),
    (P1, Q1, ADS3, DS3, O3_3, O7_1, 10, 2, 8),
    (P4, Q4, ADS4, DS4, O3_4, O7_4, 8, 2, 5),
    (P5, Q5, ADS5, DS5, O3_5, O7_5, 13, 1, 5),
)
# One-based labels (s,c,a,b) and signed diagonal height excesses.
FLIPS = ((12,2,55,151,-5665,1404), (12,151,55,154,-1647,1023),
         (80,74,69,86,-3,128), None, None)
MOMENTS = (
    ((-972,-254,-316,-244), (-1224,-372,-348,-334)),
    ((-967,-256,-310,-240), (-1227,-370,-352,-336)),
    ((-1126,-290,-346,-308), (-1162,-356,-338,-306)),
    ((-224,-100,-60,34), (-170,-76,-26,28)),
    ((-220,26,-86,-70), (-222,46,-84,-90)),
)
NORMAL = ((0,5158,1483,-7290), (0,1640,232,-2049), (0,443,5227,-6289),
          (0,-199,54,-490), (0,465,-220,443))
DEGREES = (1483,232,5227,544,465)
W = range(4)
ZERO = (0,0,0,0)
E = (1,0,0,0)


def dot(a, b):
    return sum(x*y for x,y in zip(a,b))


def sub(a, b):
    return tuple(x-y for x,y in zip(a,b))


def det3(a,b,c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1]) + a[1]*(b[2]*c[0]-b[0]*c[2])
            + a[2]*(b[0]*c[1]-b[1]*c[0]))


def minors3(a,b,c):
    return [det3(*[tuple(v[k] for k in J) for v in (a,b,c)])
            for J in combinations(W,3)]


def det4(m):
    return sum((-1)**k*m[0][k]*v for k,v in enumerate(reversed(minors3(*m[1:]))))


def replace_col(m,k,r):
    return tuple(tuple(v if j!=k else r[i] for j,v in enumerate(row))
                 for i,row in enumerate(m))


def lattice_points(bounds, normals):
    box = [range(min(c),max(c)+1) for c in zip(*bounds)]
    return {p for p in product(*box) if all(dot(p,u)>=-1 for u in normals)}


@lru_cache(None)
def skeleton(P,Q,cf,axis):
    # Certify boundedness by a positive spanning subset of Q. Equivalently,
    # each signed coordinate vector belongs to a full-dimensional cone.
    pending = {tuple(s*int(i==j) for j in W) for i in W for s in [-1,1]}
    verts = set()
    for m in combinations(Q[1:],4):
        d = det4(m)
        if not d:
            continue
        if pending:
            mt = tuple(zip(*m))
            pending = {r for r in pending
                       if any(d*det4(replace_col(mt,k,r))<0 for k in W)}
        x = [det4(replace_col(m,k,(-1,)*4)) for k in W]
        if all((dot(x,q)+d)*d>=0 for q in Q):
            check(all(v%d==0 for v in x), "nonintegral polar")
            verts.add(tuple(v//d for v in x))
    check(not pending and verts, "bounded polar")
    points = lattice_points(verts,Q)
    rays = {p for p in points if sum(dot(p,q)==-1 for q in Q)>=2}
    check(P[0]==ZERO and rays==set(P[1:]) and len(P)==len(rays)+1, "ray list")
    check(Q[0]==ZERO and lattice_points(Q,verts)==set(Q) and len(set(Q))==len(Q),
          "dual points")
    # Even first-coordinate lattice terms are projected out. None are
    # vertices of the dual polytope.
    for q in Q:
        if q[0]%2==0:
            check(sum(dot(p,q)==-1 for p in P)<4, "projected vertex")
    face = [q for q in Q if dot(q,P[cf])==-1]
    diffs = [sub(q,face[0]) for q in face[1:]]
    check(all(v[0]==0 for v in diffs) and P[cf][axis]==1, "tip character")
    # Prescribed face frame (q0,r,s) and powers of s in A+r B.
    frames = {
        10: ((-1,-1,0,0),(0,1,0,0),(0,0,0,1),(0,1,2),(1,2)),
        8: ((-1,0,0,1),(0,0,1,1),(0,1,0,0),(0,1),(1,2)),
        13: ((-1,0,0,0),(0,0,1,0),(0,0,0,1),(0,1),(0,1)),
    }
    q0,ru,su,ap,bp = frames[cf]
    support = {tuple(q0[j]+i*ru[j]+k*su[j] for j in W)
               for i,powers in enumerate((ap,bp)) for k in powers}
    check(support==set(face), "face polynomial")
    x = tuple(int(j==axis) for j in W)
    y = sub(E,tuple(P[cf][0]*v for v in x))
    check(abs(det4((x,y,ru,su)))==1 and dot(P[cf],ru)==dot(P[cf],su)==0,
          "local basis")
    r = [q[0] for q in Q if q[0]%2 and dot(q,P[cf])==0]
    check(set(r)=={-1,1}, "linear term powers")


def area(A,B,C):
    return (B[0]-A[0])*(C[1]-A[1])-(C[0]-A[0])*(B[1]-A[1])


def triangles(P,Q,H):
    check(len(P)==len(H), "heights")
    # Only two-faces can yield nonzero square-free triple intersections.
    faces = {}
    for u,v in combinations(Q[1:],2):
        f = tuple(i for i in range(1,len(P)) if dot(P[i],u)==dot(P[i],v)==-1)
        if len(f)>=3:
            faces[f] = max(faces.get(f,0),gcd(*sub(u,v)))
    out = {}
    for f,L in faces.items():
        for a,b in combinations(W,2):
            r = {i:(P[i][a],P[i][b],H[i]) for i in f}
            if any(area(r[f[0]],r[j],r[k]) for j,k in combinations(f[1:],2)):
                break
        else:
            continue
        used = set()
        for i,j,k in combinations(f,3):
            A,B,C = r[i],r[j],r[k]
            d = area(A,B,C)
            if not d:
                continue
            dx = (B[2]-A[2])*(C[1]-A[1])-(C[2]-A[2])*(B[1]-A[1])
            dy = (C[2]-A[2])*(B[0]-A[0])-(B[2]-A[2])*(C[0]-A[0])
            tied = False
            for m in f:
                if m==i or m==j or m==k:
                    continue
                x,y,h = r[m]
                z = ((h-A[2])*d-(x-A[0])*dx-(y-A[1])*dy)*d
                if z<0:
                    break
                tied |= z==0
            else:
                check(not tied and (i,j,k) not in out, "strict triangulation")
                check(gcd(*minors3(P[i],P[j],P[k]))==1, "smooth cone")
                out[i,j,k] = L
                used.update((i,j,k))
        check(used==set(f), "fine triangulation")
    check(set().union(*out)==set(range(1,len(P))), "missing ray")
    return out


def div(n,d):
    check(d!=0 and n%d==0, "integrality")
    return n//d


def eulers(P,tri):
    t=Counter()
    rhs=defaultdict(lambda:[0]*4)
    for face,l in tri.items():
        for i in face:
            t[i]+=l
            u,v=[m for m in face if m!=i]
            for a in W: rhs[u,v][a]-=l*P[i][a]
    rep=defaultdict(dict)
    for (i,j),z in rhs.items():
        u,v=P[i],P[j]
        for a,b in combinations(W,2):
            d=u[a]*v[b]-u[b]*v[a]
            if d:break
        x=div(z[a]*v[b]-z[b]*v[a],d)
        y=div(u[a]*z[b]-u[b]*z[a],d)
        check(all(x*u[k]+y*v[k]==z[k] for k in W), "pair equations")
        rep[i][j]=x
        rep[j][i]=y
    chi={}
    cube={}
    for i in range(1,len(P)):
        v=P[i]
        z=[-sum(x*P[j][k] for j,x in rep[i].items()) for k in W]
        a=next(k for k in W if v[k])
        d=div(z[a],v[a])
        check(all(d*v[k]==z[k] for k in W), "cube equations")
        cube[i]=d
        chi[i]=d+sum(rep[i].values())+t[i]
    return chi,cube,rep

def parity(P,f):
    return tuple(sum(P[j][a] for j in f)%2 for a in W)


def moment(P,d):
    return tuple(sum(P[j][a]*d[j] for j in d) for a in W)


def geometry(P,Q,H,cf,axis,h21):
    skeleton(P,Q,cf,axis)
    tri = triangles(P,Q,H)
    chi,cube,rep = eulers(P,tri)
    S = {i for i in range(1,len(P)) if parity(P,(i,))==E}
    T = {f:l for f,l in tri.items() if parity(P,f)==E}
    check(all(parity(P,pair)!=E for f in tri for pair in combinations(f,2)),
          "fixed pair")
    check(all(len(S.intersection(f))<=1 for f in tri) and
          all(not S.intersection(f) for f in T), "fixed loci overlap")
    n = Counter()
    for f,l in T.items():
        for j in f:
            n[j] += l
    check(all(l==1 for l in T.values()), "O3 multiplicity")
    check(cf not in S and n[cf]==0, "fixed tip divisor")
    fixed = sum(chi[j] for j in S)+sum(T.values())
    check(fixed==2*(len(P)-5+h21+2), "fixed Euler number")
    first = 3 if h21==8 else 2
    for i in range(first,len(P)):
        check(chi[i]+cube[i]==12, "arithmetic genus")
        if i not in S:
            check(n[i]==4+sum(rep[i].get(j,0) for j in S), "surface Lefschetz")
    return tri,S,T,chi,n,(moment(P,n),moment(P,{j:chi[j] for j in S}))


def compare(row, flip, A, D, expected, normal, degree, emit):
    P,Q,ha,hd,stored,stacks,cf,axis,h21 = row
    ad,SA,TA,ca,na,ma = A
    ds,S,T,c,n,md = D
    check(SA==S==set(stacks) and len(S)==len(stacks), "O7 input")
    check(md==expected, "source moments")
    raw = {tuple(j+1 for j in f) for f in stored}
    check(len(raw)==len(stored) and raw <= set(T) and
          raw in (set(TA),set(T)), "O3 input")
    if flip is not None:
        s,j,a,b,u,v = flip
        check(u<0<v and [h[s]+h[j]-h[a]-h[b] for h in (ha,hd)]==[u,v],
              "flip heights")
        check(sub(P[s],P[a])==sub(P[b],P[j]), "parallelogram")
        old,new = [{tuple(sorted((i,k,t))) for t in (r,l)}
                   for i,k,r,l in [(s,j,a,b),(a,b,s,j)]]
        check(set(ad)-set(ds)==old and set(ds)-set(ad)==new and
              all(ad[f]==ds[f] for f in ad.keys() & ds.keys()) and
              all(ad[f]==1 for f in old) and all(ds[f]==1 for f in new), "flip faces")
        extra = tuple(sorted((j,a,b)))
        check(s in S and set(T)==set(TA)|{extra} and extra not in TA and
              all(c[i]-ca[i]==-int(i==s) for i in S), "charge transfer")
        check(all(sum(md[r][k]-ma[r][k] for r in (0,1))==2*P[j][k] for k in W),
              "wall moment")
    else:
        check(ds==ad and T==TA and md==ma, "unchanged skeleton")
    u,v = md
    r = (0,)+tuple(u[j]*v[k]-u[k]*v[j] for j,k in [(2,3),(3,1),(1,2)])
    check(gcd(*r)>0 and tuple(x//gcd(*r) for x in r)==normal, "primitive kernel")
    check(dot(normal,P[cf])==degree and dot(normal,u)==dot(normal,v)==0,
          "contact-free degree")
    active = list(range(3 if h21==8 else 2,len(P)))
    e = (0,0,0,1) if h21==8 else ((0,1,0,0) if cf==8 else (0,0,1,0))
    check(all(dot(e,P[i])==0 for i in range(1,len(P)) if i not in active or i==cf)
          and dot(e,u)+dot(e,v)!=0, "active relation")
    if emit:
        print("  O3 AdS/dS/stored",len(TA),len(T),len(raw),"dS-only vs stored",
              sorted(set(T)-raw),"O7 count/Euler",len(S),sum(c[i] for i in S))
        print("  moments",u,v,"normal",normal,"degree",degree)
        print("  active slope numerator",dot(e,u)+dot(e,v),
              "triangles",len(ds),"dual lengths",sorted(Counter(ds.values()).items()))
        print("  rigid non-stack O3 incidences",sorted(Counter(n[i] for i in active if i not in S).items()))
        print("  all stack Euler numbers",sorted(Counter(c[i] for i in S).items()))


def run_geometry():
    for i,row in enumerate(CASES):
        print("Candidate",i+1)
        P,Q,ha,hd,stored,stacks,cf,axis,h21 = row
        A,D = [geometry(P,Q,h,cf,axis,h21) for h in (ha,hd)]
        args = (row,FLIPS[i],A,D,MOMENTS[i],NORMAL[i],DEGREES[i])
        compare(*args,True)
        if not i:
            first = args
    return first


# Symbolic differentiation in Q[t,h], h=coth(t), with h'=1-h^2.
class Poly(dict):
    def __add__(self,b):
        z = Counter(self)
        z.update(poly(b))
        return Poly({k:v for k,v in z.items() if v})

    __radd__ = __add__

    def __mul__(self,b):
        z = Counter()
        for (i,j),v in self.items():
            for (k,l),w in poly(b).items():
                z[i+k,j+l] += v*w
        return Poly({k:v for k,v in z.items() if v})

    __rmul__ = __mul__

    def __sub__(self,b):
        return self+(-1)*poly(b)

    def diff(self):
        z = Poly()
        for (i,j),v in self.items():
            if i:
                z += Poly({(i-1,j):i*v})
            if j:
                z += Poly({(i,j-1):j*v, (i,j+1):-j*v})
        return z


def poly(b):
    return b if isinstance(b,Poly) else Poly({(0,0):b})


def primitive(t,h,coef=3):
    s = h*h-1
    return ((2*t*t+1)*h - 4*t - 3*t*s - t*t*t*s*s + coef*t*t*h*s)*Rat(1,4)


def identity(coef=3):
    t,h = Poly({(1,0):1}),Poly({(0,1):1})
    s = h*h-1
    f = t*h-1
    check(f.diff()==h-t*s and f.diff().diff()==2*s*f, "F derivatives")
    check(primitive(t,h,coef).diff()==f*f.diff()*f.diff(), "KS primitive")
    # Unit-mass log variance, after combining E[log^2 U]-E[log U]^2
    # for U uniform on [exp(-t),exp(t)].
    check(t*t-2*t*h+2-f*f==poly(1)-t*t*s, "angular variance")


class I:
    def __init__(self,l,h=None):
        self.l,self.h = Rat(l),Rat(h if h is not None else l)
        check(self.l<=self.h, "interval order")

    def __add__(self,b):
        b = box(b)
        return I(self.l+b.l,self.h+b.h)

    __radd__ = __add__

    def __sub__(self,b):
        b = box(b)
        return I(self.l-b.h,self.h-b.l)

    def __rsub__(self,b):
        return box(b)-self

    def __mul__(self,b):
        b = box(b)
        ends = [x*y for x in (self.l,self.h) for y in (b.l,b.h)]
        return I(min(ends),max(ends))

    __rmul__ = __mul__

    def __truediv__(self,b):
        b = box(b)
        check(b.l>0, "positive denominator")
        return self*I(1/b.h,1/b.l)

    def __rtruediv__(self,b):
        return box(b)/self

    def inside(self,lo,hi,label):
        check(Rat(lo)<self.l<=self.h<Rat(hi),label)
        return self

    def display(self,n=6):
        # Outward-rounded nonnegative intervals
        check(self.l>=0,"display")
        d = 10**n
        def fmt(x):
            return str(x//d)+"."+str(x%d).zfill(n)
        return "["+fmt(self.l*d//1)+", "+fmt(-((-self.h*d)//1))+"]"


def box(b):
    return b if isinstance(b,I) else I(b)


def atan_inv(n):
    s = sum(Rat((-1)**k,(2*k+1)*n**(2*k+1)) for k in range(30))
    return I(s,s+Rat(1,61*n**61))


PI = 16*atan_inv(5)-4*atan_inv(239)
SCALE = 10**55


def exp_bounds(x,N=200):
    # Bounds for exp(x) multiplied by SCALE, rounded outwards.
    check(0<=x<N+2, "exp domain")
    term = s = Rat(1)
    for k in range(1,N+1):
        term *= Rat(x,k)
        s += term
    u = s+term*x/(N+1)/(1-Rat(x,N+2))
    return s*SCALE//1,-((-u*SCALE)//1)


def ks(t):
    t = Rat(t)
    a,b = exp_bounds(2*t)
    h = 1+2/I(Rat(a,SCALE)-1,Rat(b,SCALE)-1)
    f = t*h-1
    fp = h-t*(h*h-1)
    return f*fp,primitive(I(t),h)


def icbrt(n):
    check(n>0,"positive radicand")
    u = 1<<((n.bit_length()+2)//3)
    while True:
        v = (2*u+n//(u*u))//3
        if v>=u:
            check(u**3<=n<(u+1)**3,"cube bracket")
            return u
        u = v


def radial_factors(k,N,e0,e1):
    # For t=k/N, enclose A=(t cosh t-sinh t)/t^3,
    # B=(sinh(2t)-2t)/t^3 and C=sinh(t)/t by monotone endpoints.
    if k==0:
        return I(Rat(1,3)),I(Rat(4,3)),I(1)
    q = SCALE
    si = I(Rat(e0*e0-q*q,2*e0*q),Rat(e1*e1-q*q,2*e1*q))
    co = I(Rat(e0*e0+q*q,2*e0*q),Rat(e1*e1+q*q,2*e1*q))
    t = Rat(k,N)
    return (co*t-si)/(t**3),(2*si*co-2*t)/(t**3),si/t


def root_box(b):
    scale = 10**17
    return I(Rat(icbrt((b.l*scale**3)//1),scale),
             Rat(icbrt((b.h*scale**3)//1)+1,scale))


def tip_integrals(N=512):
    # Bound the integral on [0,3] and [3,10] separately.
    scale = 10**17
    l,h = exp_bounds(Rat(1,N),24)
    e0 = e1 = SCALE
    a,b,c = radial_factors(0,N,e0,e1)
    rb = root_box(b)
    lo = hi = 0
    result = []
    for k in range(1,10*N+1):
        e0,e1 = e0*l//SCALE,-((-e1*h)//SCALE)
        A,B,C = radial_factors(k,N,e0,e1)
        rB = root_box(B)
        # t*A*B^(1/3)/(2*C^3) with integral of t/2 exact
        w = Rat(2*k-1,4*N*N)
        lo += (w*a.l*rb.l*scale/C.h**3)//1
        hi -= (-w*A.h*rB.h*scale/c.l**3)//1
        a,rb,c = A,rB,C
        if k in (3*N,10*N):
            result.append(I(Rat(lo,scale),Rat(hi,scale)))
            lo = hi = 0
    return result


def separation():
    q3,i3 = ks(3)
    q10,i10 = ks(10)
    i3.inside("1.81810","1.81812","inner volume")
    i10.inside("40.25000","40.25001","outer volume")
    frac = (i3/i10).inside("0.045","0.046","volume fraction")
    a,b = tip_integrals()
    # For t>=10, S=sinh(2t)-2t >= exp(2t)/4.
    check(exp_bounds(20)[0]>100*SCALE,"tail threshold")
    tail = 3*(Rat(30,4)+Rat(9,16))*Rat(SCALE,exp_bounds(Rat(40,3))[0])
    tips = I(a.l/(a.l+b.h+tail),a.h/(a.h+b.l))
    tips.inside("0.83","0.84","tip fraction")
    print("I(3)",i3.display(8),"I(10)",i10.display(8),"ratio",frac.display())
    print("Tip integral [0,3]",a.display(),"[3,10]",b.display(),
          "tail <=",I(tail).display(8))
    print("Tip fraction for every T>=10",tips.display())
    return i10


# M, gs center in units 1e-4, hundredths bracketing the flux cap radius,
# and hundredths bracketing the two-patch period at T=10.
SAMPLES = ((16,657,3123,3129,1713,1717), (16,571,3578,3585,1489,1492),
           (18,442,3649,3658,1458,1462), (20,404,2080,2086,1645,1650),
           (16,466,2783,2789,1214,1218))


def budget(i,params,i10):
    M,gs,l,h,a,b = params
    B = 81 if i<3 else 51
    alpha = I(Rat(2*gs-1,20000),Rat(2*gs+1,20000))*M*M/(2*PI)
    low,high = Rat(l,100),Rat(h,100)
    check(low>10 and (alpha*ks(low)[0]).h<B<(alpha*ks(high)[0]).l,
          "flux cap bracket")
    value = (alpha*i10/(2*PI)).inside(Rat(a,100),Rat(b,100),"sample period")
    maxval = (alpha*ks(high)[1]/(2*PI)).h
    print("  example",i+1,"cap",I(low,high).display(2),
          "P(10)",value.display(3),"P(cap) <=",I(maxval).display(2))


def replace(seq,index,x):
    return seq[:index]+(x,)+seq[index+1:]


def reject(label,fn,want):
    try:
        fn()
    except Invalid as err:
        check(str(err)==want,"unexpected diagnostic: "+str(err))
        print("  rejected",label,"("+str(err)+")")
        return
    raise Invalid("accepted mutation: "+label)


def controls(args,i10):
    row,flip,ad,ds,mom,normal,degree = args
    def test(k,x):
        return lambda: compare(*replace(args,k,x),False)
    shifted = tuple(tuple(x+1 for x in f) for f in row[4])
    reject("read O3 rows as one-based",test(0,replace(row,4,shifted)),"O3 input")
    reject("omit O7 stack 12",test(0,replace(row,5,tuple(s for s in row[5] if s!=12))),
           "O7 input")
    reject("reverse wall sign",test(1,replace(flip,4,-flip[4])),"flip heights")
    reject("reuse AdS O3 locus",test(3,replace(ds,2,ad[2])),"charge transfer")
    reject("miss stack Euler jump",test(3,replace(ds,3,ad[3])),"charge transfer")
    reject("perturb character",test(5,replace(normal,2,normal[2]+1)),"primitive kernel")
    reject("omit contact normalization",test(6,1),"contact-free degree")
    reject("change mixed coefficient",lambda: identity(2),"KS primitive")
    reject("replace M=16 by 15",lambda: budget(0,replace(SAMPLES[0],0,15),i10),
           "flux cap bracket")


def main():
    print("PC-11322 | partial result | compact scalar response")
    witness = run_geometry()
    identity()
    print("Polynomial identities: PASS")
    i10 = separation()
    print("Conditional paired KS responses, positive bulk flux budget")
    for i,row in enumerate(SAMPLES):
        budget(i,row,i10)
    print("Negative controls")
    controls(witness,i10)
    print("PASS: 5 geometries, 9 rejected mutations. No full metric or dS verdict.")


if __name__ == "__main__":
    main()

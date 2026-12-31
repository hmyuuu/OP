#!/usr/bin/env python3
"""PC-11347, revision 2. Offline, deterministic certificate for the stated finite models.
Integers have implicit denominator S unless explicitly noted. No float calls.
Revision 2 adds the harmonic baseline's long-range dipole term L - J(L) to the
thermal stiffness, keeps the uncorrected fit as a labelled sensitivity row, and
certifies the diagnostics that separate the consistent and inconsistent variants.
"""
from math import isqrt
from bisect import bisect_right
from itertools import product, permutations, combinations_with_replacement
from functools import lru_cache
from fractions import Fraction
import base64
import zlib
import struct
import hashlib


def check(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def unpack_data(data, sha):
    b = zlib.decompress(base64.b85decode(''.join(data.split())))
    check(hashlib.sha256(b).hexdigest() == sha, 'data digest')
    return struct.unpack('>%dq' % (len(b)//8), b)


# Embedded observations, with format and provenance in proof.md.
# MODES: three fields, eight corners, fifteen signed frequencies + eigenvectors.
# COV: two time halves, thirty-four q-stars, triangular entries of C.
# REF: rounded 300 K reference samples, used only in the archive control.
# The three arrays and their SHA-256 digests are unchanged from revision 1.
MODES = unpack_data("""
c-q}v2V4_Puunqoy$T`-VgVFIEFfS-MX({w-WxVlup=sVR1~b(#R8&&T@*w>1W{12prRm3ktV(8-tOh{awK=;0>RJs?)UpXyllCh
+1=Us&(6*w2z;93!GF<aaat#6|NH2!UG$(bnEi$zdEREP5e?3JbI+80hg3NE4PRJfcS+@>XX|8F9~8mmf8piv&Xtp2C%JcO;3iIb
zRadgzv%+zXSBV3_%N+#v~Eqao@T0Z%F)Z`Tu2q?<YOkO&GOOVr1y#NldXTmd1ow>QY$sX<zGMcgYi{PdN<9rVpC7!>dzBTjrPLj
e?2&U-l`7H@5M#;Sn$8gNqND(oN`)+BG(T|!S%oYh{+-&apex3_;}Telde~Er&LB8*Z*JXQD%#A`LDk5o!^C%uGwgHeDro)|9rX;
Y0>j<<%iGdB^E9;n$*&3PaGJWU+uP@?JjzmQ}6q}V|<po;=Z#f^=!pW&U@45@aPHBxc+zU^041&9KTaGxtR>-y#Jat=F#Dkocu~*
Im@b6<Lc8199b&Gd9Qu&?5yrg>iN0r7uzy1>5K|D-Jo3?)HC`l#L+3!xnipX=RKx$@2>+|xMFIS<8PnG(djbG++ZB%U1V?ng+7(I
{C%a5ui1@jceG4pE-t_Jmn|DUHsSK0`{Q({H?G~=-Hv{`Ks`TNzXRu8(*0c%Z7y$rJI+tGQOD6)>-hL*LOza;lCrg%v^eRFDXIg~
%5c@J*B#R(8aE!2N7?J)<U@^;`e2<UxcZJ3bie)?Hy&oCd~w=`lZ$e9>SyNS=Bw_5ksnV|&(B>yvgKFmJVQL)e^mEa(f;y-AkQL3
9nQhcliG|_Z!>3He+Bw>>e@tJgJiFMd){2<lrLSr_2*YnPWq5Z50`bG*jgL@3%bF)(D`Yi8p&yQyyeEn+UA`1BAw|K4tL4RTPN=r
{wt01u9|y6?v4X)UCZtCu4w$fN4LtbiL=78IqfXIdbpyiHz$3tl}#__{jHRDT_*PxH_j6i;xfY5;OcvF<Lnf@RvJM6d}2`?jV7@m
wy@v|=VygA_m>Bj<LZfi@pvpwPblqMu5(wJ^ZxnW-KSP^obqNa-dd_Sc~N(?q;QG>CtV{*Ue{wfC;i8%)I{f0PP)w4joK!Xob*3C
S0sH4pqih%e!!=(L#w^%+;jtdW=ZF2Q=I%`L|CLxIEQQZ?T?3}cW~0J^yk&qg>cgA4~a<iE5gms0PO)w7U0&?(?_3N!tq5^&7pp2
9;bZOH?=H{`8Ymq33zrh1~+aeR*kPRp_-q&e$cN@Uc-kM@%A@k=9{{QFLCp0ccc0;bsWF9T)op7w>~zEHITI{=Tu`p&|~G4jhuI*
u~+&wZosws><Ui_Q=I%wihr}VGv~d)?dGXX#W;C<)<(AzPEM(AUh&3Kmui0Q`oZ|!X(3%4jH6pzH(2u`)Y=-Ow$$Q&KS-+&y@Xo_
e*L)@F$wq13_I9}ThC1<XN;WP1t*`2RZN0>@q)~8nmJBykh*-{Xx=N_x-{hZyu)AddgR?}5&4|=+nYST-}^u{KX?5!nq2w%*@KI@
>4pmK?ywST-0xcY4?p7dls!M1N8t2xner6-m3MICC}m8D3~pTYe3G!!&;vJqX6IKw!KKrq%ssrv;M(alu&Td3j!h>XpD=Lbl&=Ul
U)yIk)%@J`Bgnl$!#zEG3FzM6eMi3|IR4dlI%wDl_x@RZ@wRuIV!gb?FS;SPah#<T{c!?r{@MClZ^P-OcNw}3x(2xVb{D(k;>Kn3
N+i)2Czqtw`n*;>fE&lR6c2TFq?(_*elSl)H!Q)=LmDk%GyOHMn70i+>8kl1{3F@A&<^OqR`stEj)VCurs=5^^11zbOR2$21+N&;
z9esZR}%y&>o(<!@@O!A1O2z?4HxpFNhkV|h;E=qq(y9ea}WG8WXQnnKLH<nCQRFX4e-6{$pOTv{Y_CUXmnDX2I$VvjwxCI_|VI7
zp*i(J9nLR;i<nt_iKsJLSDLA50&z4#j&j4BQpfa+2)gf%N7dwpZg~RK1m#L*cd%Y2yK__UuqSFAh``O8<=q2@!h}DDhsU3(;ui`
KT42a{bQHsO$ZVtw|(UhxQ>`+mh=UBt9XsYHm%`gbhqL0&pWgL$ODOk<6VYF0Xb6?8$K+VM(gZ;(KS~^2=#B2%aQs9+Fh|18NUg9
$0s;{U^>84M<13Q?N89fF5{1hJ_CH2yjy=$JZR5N)9V-HX|zs1N2-5?`V@VpZ(#=Q-+aLMvKt?gnT_z57wjkY*4%D-bSic4?(I2{
x1RiP>7h%ZJeSSw?)e4G>yQKs#{tkFG3bxNk@m~AYxC&|vT*%1{gxqD0zUKQVAque;Qi-G@0v4zgQvuFH*MGWlKlhxvtH>&a467^
jH`Ra1N<VIX@6nKtoGAg8T?WCU=rY`xBrp;83+=tfBwRN^FY5H)^&mZx4%L6r|e;y+fPT$_Rv#>nn2wd9_{>UIiTx_*y0_J5G3Yn
&QC=l;PnRN<(0-EK<}FPFz*A9OA?)9on9>l`taMbu7`AaONedLI_~C<Amz?ZXC8rdqkc~h<pT#1B<q?~WS<7%(Otf$`NvZQFux`|
&*>SDASF(rv9dM*$L%r9N_TF5{dKckESB{E?anjElK^;A`g4M@CD1!%99Ng<O(qck^KW$@3FeW}!3+7F4}g9#>ThRNiXhcb)TR4`
Lj|vo`iMP(w}a`Y_j`CD(92$|5xLPQe0xl7Anj&}K7u@rJv;kKnXvOix}9>ieWKAkVvlz!@$b0lBrfAHxaX*UXsr<YvEpcF!TTdk
?XZb1zy%KPGev6e3BOsQF4OuxXa@6gRM3)pUxc5ZCa%$E>dp3#OXQhf&u<WKADCocz7EQbfVvoY1bMS%^kQFO%!37cj~%H8-%-A4
wxR<5Feyhn5X{>N!6W516SSw&eA5%C&*)w}etaj~3|ln+>^7k1>~|C0X(lYXK{a!iZ(gzn&{<}9?=;XSkq=k<jX4GWE;-V-U_|@*
TJ6@bxCqFhap}e;VnDtjwR5vys)4`RIk#3f6D(8C!DT%G&Z$|XK49D-@WY5dnzNvNy}pNmjSCcfEB5zF0pp|UPU8DV9XFjiT7C%r
u<)3O#=PMNHk0%F>X!KM?qPgz3tv5wYC8C*{?!E)Zsav;28Ra8sc@BN3Q9LOT?G1D!Kufqw*S4}Xh|2r^Ud{y+|~AcfeIeu?Jtp2
rSD(bfaRd`j%$M#60|%2+rR^NXf$Oln<HP0K>mpulVx83xqD|?;F?$hJ4g8GZ(G6qH5(BTGr0|Vl++-mX0RO4=hW>V?Mo$qrMU}M
rF8+g|9qL}L}fv7D0@7C{#PHkMh4*8&U;Sl+iW7xYo2PIuu%qb<7<Mw;v0~E;f!IY3}`eR#cA}K%LL=;b)Q>O7ZBvnc+2pcg5q^L
kb6u-p%>84oRnt9Kh`2>&u5V-F)x6=J5BoKGSmMWhYElj+xU>;ST-J$T&l40HF^8;7c7r8@uXmP5!Rzyb9|^(D{^*an(a9DK0c$Z
IFySnqVZiD^ygsTzc&tA&_&dqA5sfr68|<11@kt#Wcc!5p!m>zzte(w(?4i0(9i{X)u6D+N?`z(HbuFs%gqBx*LL(cOkfYwbnc#-
5R4$-wx@J^r7k!bA{W=(^aOGT89DlzK`d{33JVW?&6on@(Sie$h9tHfhuRNbHNQ|CsDG0Jsz-d~{Z6CL)?5AW0{QKyr#hnw;K2ZK
G1^QZUyfc(SnWpukIv_GT`~#OH)r9bgc`y7;lst_hR-4aIS0h|AMVYY-W<|*N%m5>ANE_XP^7Iml>GZuH>Euul~B+Bw9llY2Rm@S
kk*gk(0^U86grM=6Ao=f54SO>h&)BTKWdS^PCczVuD?m^ZxbFvkWbwUm;(j_wz+<^7`ujG7%7}^9&JmbX*l^yp9OmMu;r&Tt2IG8
G)#51-w{-~?0Z@EeIO4$2i!Q`275s5ZDv*^z}<A6FByvr2=t;uw)>;{B1mRe*|l-5ZO5VNDUTJ-13j$aZeAzEn>Srz{F~E(KwmK4
8LdBX3iuxL<#~Oe*Gj%A{N*r#U|I1`UpGk{q+5-sy!p5dc8b_eY2MjDZsyU#d~XogZ(pZH&}Jb>jK<v9z#ujb{nzb62oh?y@Tc-d
;njyQ`!JgR13C&O4NZ=TM34lFih_Q=yg4)?Vl0P_r_rol%4wwfbwnH9(Ra;5ko&7s)<zBC{3^HK{d4G%R_v)ao*CQw;KsFF=8<v6
|J{g?3a8(hQN(Fq>fql+&r0~yU9tMIk;gJlIc`31>*d^Z(kBl2^kC0_HxF9Ui6Ax3Oo#Jot(7SeH6Kf+!{XMbO2rL!0^3>s@*@ad
qWdW+RsQ!)wwXC-_~9S~iOVWc@9Ijup9@V6D~jc}g-8De-HN?34I<VdNZC*NvC3lV<=mvQlFr$;h3>)`y-tzYRoXhP5F{#ki-V`w
U!E7D<n2ipKc(p_iE9tNG)UYL$V2rv<pXi+b>BPgRsko;>#4jf-fgQN4(}wJue&*vi*HSTPp;h`-t~;jc+Pu8jY`S##jW%sMt4g(
fjlfUlTT{Jp3bm*y=y`&86W<lU535xN);;y9wXxe5dr0XKi~ZQb?1GZUo)*7p3iaEEWJU{bYbAJh7mjVLAC8mY%iRjUZupeXEI00
+kHi8WDmc|xctX2el*Ve4{@qOf1Qv%xF0@wjCy#4Ki%AP($fs>GJcU4lU+Ei`zLKOKK%XhgBXWC9JQ<!KJYL~Nz`<T@LSTmeqR38
I!vB4(*EOzy}q!OP558jW9jW3|J{O|`jMp-G@7+Y@ASGh_&aKJ7JsB9k09|)>AfYQgwQ0(a9_v09nbN>sil>-fF7nTlkUL0^Y_d1
KCFGg#y3~pzUguL=jz_6KLWl})mtd)C*1j)`K)&g>h;r2?%lfaoAa)Dc<z<>aQ<|2(<y4^dPP5n_J8JSNhesJ-i;YQu~j>KYx{y^
dKVZUlH*c_R{(u_>kh@#d0@K43}OZ=fbTz_bp2BXLH-rvf6MA3$e#}v6r{S*XzK387c4+N+bLiBR{0U=gX5|S6Q6^1{O#wg?Bk$*
$zrXX_n=(DVgJDcgn`rA;+G3pG3NHM8z~6#t2x!hUm3h74y>!R1bk4L7k`Xkf3)dn#K-H$fPB+3_?XayAhj{G_is%?kc{ZuJtcQ}
^Ve)US@L5Sf;`z4()9~i7n&u_lcwGVeDiWY9WYuLnDt-q%jL{pYJRxvw)5FfZB0+c_63ow4J&u;<+LMzf&Z?JQ~s~aZqR=JE}bq8
!O7)SU0l|^;YT-^mnSx?+kuk{E&1^8KduM9U)$B2j1NR~w{1W4`G?-N{jUMJBcf`1?*;fy%&oT@UxKA)(YBD_-Msm8vdpK_{~$=A
%lPnaaDEyU@A%OL$la5)=KchB27U9R3*t_J{;2UNaXbV2Au!FM9yE8PXhgrY!kFJ}+YhDRzd3HLC-{3;Nw+x^K}wT0o*xYK;gL&c
O_{Znpg?}A*$-$J$y@U6CXmZgNO{%`Ah$l=+N`EGgJ9g!Zu~g!2>voGWc5}8Ial=E_VQI4&G2|$-<!f1heF*C<!yh*?vJ)(Kb2%Z
l>7Pj{O$zAsoeWNLf#MM?vK#8EIFt70>A~@+Q|0_9haZOh_>yA79T#9HntnkKRm48miW?W#(Fa6&cXeMgUp?S3HH^x%&Tyk1N3eA
rPJ#VKLzbIiZJfi9q1$dPM-cOL!jSPjZ_|F0pwoa`ZZV7f!ItKE#IsO^tDB5-OhFu#sFv=-5)JpZ2z$X6we%Ox8g9+D`hXmE$mC9
DQ10ATSMR{J3=fXEHxj@_aL9udeMMh$3qHEVBU*t?;oy|#an-^pYffoK0t0R>+(BwJ&mSz+*<Tr8G__y8}E!z5C#q<-Vfz&M@ReZ
cJ$LyKK)nwp}c%8)6g1q!Wlv0DkI+=QWCrd#e%$t3$D{>HnL78E2x~aK=%c~pD6<`r|c!iyJKEyDeAD#$A}<E-P?+viPKuq8*A^~
P;bXM1dA{wx8LgAI2`v_r#qFmYyD;Ihu-U(SC)I74EGc8g%4d4rgEJIUus9QTBQp?UQQ{!qE^%%x^erVI67JTp90{U|Ke#+d;XJs
L7;cqq@B_PxZA_iMD1c+NAU%WOON~|n(F@w-QZEWYtRhO$xQt+FnD9f@i$b?f5v&DI4*?yq2zV}GCAWo!tc%zww>Hii2a4xA6fQz
>~{@e)Xmx#G##%Ibk3Tb?)=T!pG9%_Qmk%jl-@jUzHpwZnk{~J&D-9ruHCmRURp)Qe*}r8g_u9M(SEu$x9J%*t|QOZk}o85vE>W{
K^i13IcA5neS8wqMdyrzuOI!62FbPuhyEA)p}dcwxKWYVGXzO__%LDU*1u35+ZRMCCAZhTAm@KYzRjJURh;+B{gtloa%@E&T+uS^
{k0vip>zLw_c^U)kPo+L4=zUOrqSdy;~d`0wn9e>zVN5ZJ*9N=y4&r+ORdob@Ip?C_~rJ*1rW-9DBFLe<K{t&^+FiWU)c|((Nt5b
pAObXka(ks<E#JrzA%Cm^^>+u{0`LL&o^#K!~NjDv>$3))IUM@3cxc3dorx0{=VF7`Tc(dhqhzA<8%IueE$W*q1^V7v%zt7dr=i(
`GWfh^7G>%*YK05Gt}`11m~9+mqgs+SaFpM$~ptNGx`0p$1Bix`R-N(cB(Vah6bNv9X>pBheqpD*Ly~?4f?&~TG@YtXGC<Pbh?S6
=gCH{+q4xyqGv6!$wK{P!aYCECJ>L;dmc86h0QK=&MRc`;lVlhUT+iQ##?`yMEdzOG;ZJqXI(=UA2QH^XMVU=_ixb6!l8t?^Z)bn
kNBr@kB7v|t15jw5ad_*57)Q*_?H-{G^+cYBM9<6FLb5moBz9X$Jbn`J=+gK3JgN@2VUo&Ke@91mdQZA8H{^(^UZTAbW`!mW#d5(
9*T<gpZN6=_{VoSrCo<f>>qTzUUPPB=gA;{(cav(Z2P(xS3Z%yXxG8;828hsRB~ZgP3Ysnh<m68{iClbWFH3aHO9>YuJHP~iWIMq
(}UxSG5?!#6ToY#kr8rTU`k!$nRH$|rADVtGGpQRmDf{b3`3BIufM<7N`}06DC&6hzoT1GyV$`h7c?~?aGP-y;6sVY3%@Y%zRc}&
_IZqq1`h75Qq4Dc2;+2jeYntO0brL(Sc$_TNY@67s)Jm9G5|+DOxOOA3F8#Joo%i02aM-moBuGO{dmgI_uhX)p8q2_v}5#^R?;y%
#xuYBmd7kY&o4-vQUH2OMTxJ1KYC6@IU&G|H~;0CC8ZnC^?mF0i#x$k*ru~)`xf|aVKm->V7>1&cJ^L7I0$O3j>GhsDK?sm&_Utl
wd60bjD&7Trw@uV83F!qp1zVFdSNBn;&Eq^2&&nfyDtUxyYJP<Wf+SOdZ-_r($+Ia2>5!gf8398sIZiexX9weq2;L1czy5QU!c29
I26j~&pot~p<uV18BAec$8m&?eid9dHjj~d!TblN$X~*t?VZPI9)2ZxV4n3<^uM+;Oz;}|gl<vRDngL=WgA=$y8JyHDy&B!|2ER{
a5|alSw{T_{a3hekR!xjbssmxRe^q(C@QxAtba)9#DTlP{O+T^=6TdJI3BzE+sN{kXFj=K{t}JXuHe6I4HySE8Y@n~^D#;{l6(N(
pbr}@Z{ZFJ{Ig;6eggUOpU@4SZ}KzD(R1KqPkx2CwrIja6V!e;Rz;-%#%C%&|JoFdb3MN+0gjEm9jLV;1=R{>Si!ivsyC0n8;IsF
F4hG7I&OL1Axkv#`GiaV3f-W8o%SmChWjBu<DbdS0R5}!{^ci(lhSKt(|jAyf01iT(&2dSWId$v0znlzhc9TLdXtsB-aasX@-G{9
dJW?a9~3$H4E)VqHoZU`@*$x-o6z5_Y8CWnlz3VrUx<qjG=*uX6L}q7Pm4@v0evbZwKUflU2j(&(``T9O@CCHM&Cgv+P6$Fo@Lx3
9|aqt{des57v6LpHB+o0hH1%pZ&{u<os4dGh3qwPE}VAN4bUx|&9VbOJq6=V74~r36@;$m8Y;r@_vjp-9>Vfd8Ff+uP**Q=&6{Qa
&{|x@oz7ca=IM+R+OoL$&Q-o;IvL$CZc}B>16(}?uh!5zq4UBh%;p<{T)UQ(xF;UIFS_vaSo{0C>eS87*-zlV<zBDa0{eH_(Z1-o
6|EcY#GOtsKQpJels(6fpO)oYrW5Js>7(YsejYfc=Pum+1<Vc7dJHs<u92%Tz!!=kcQv-6aT!Dos1>xI?l{?J+Bf{+u&mfM;W*Iu
5+7*$qI#;=)^&!w={$7zy!-O?OPs#QRh~PYm~Qm2(~!YkaCj`_+r1^dz(0DFU7n;0<4)Aim4NReOwB=#?Wen8@Zgi{VI0Ok-?9p~
LOKoSd{+SPv(;@KUvQ@r)uAlC%nQ#)e0lD4a=ObVu3kCE9mmgxk6XP%(HAc<cz$4@>~3q8Jd^%HZ$I5guTzJ#6;V0#A!`u$No8Mt
Au4~F<4cSQ(z)&7mYKgAG;u$)C{K{iqo2!}92OV6-AMrn^#xPFDC}R*rN=F>j$}R>nXHW<mGuF)Er6Wtop1W1X&jI*PrCcXCjWzq
UmNNE(be|4&PupmKHM$?<fubnk8OqU{L$KskKRB&cK?#xm;!N2zAV$s<NpiYU>uDy%iaO+d$JF$%6g6<H5vhB&4U1)kDr_>j|KYD
5lI?)Pg0L3!!_3YgLF$o>jY|b{Ab2I%r|#?1LxnD#YdL4VSK&!^q-2_FQ?j`-!6FhcPp=taX1aXpX~Bd@$b<snQMN)4DQDv{$qy?
7rfokclE-wpgv9SE2Y_neQ&FUH<BKVgx?>1Jrw#kNoHHUGVOS}Ew*h;9M$hXF5ee#7atYjBSB$4XRECY69DfktBY*hl1aTkGh})e
{8H?={KyLXqo26_uK*tD#yB=<?|WR<blEJ`S-5dpQYkYDcV9;DwP&6U!P%GSB8htz;O<?O>1Lg<6=%OPGMt$oiT9U!IW9o*DX#v9
G4IrL|5kpC?u!6rDcz5X!JXen>ZB$x>p11QiAKM;z5}OUXSyYw!<`>SYUF)y;qYGXbq;~^;yCHGBTKTD)Z*(O@ckmrPs^yA&&N4?
IygU<U5O6&byKHavL41M_o>Qn<3llACgXPp@0`F7ogPydUvTyl+p|4vaQCdy%paLu!rkXeOS<*Dk1r>G=BLD?sd&G~ZoeN^JN?D{
w2;ue`3TZ%P@#GT=V#~mYwiWls#d0qvBJ01_nhxEX3i5a^Jyjj^l#T@yyN8m9y__lX$*OGdhZ>X_0638HR4_)N4KK)(anDBZVtlL
pMGS+#xAYRc}O=eos2BGqS^Dv<wQ$5!MOVLN55Y$^878^4YcU=jori<<oR3j1=N2*-{rh%EBRZ{3F?2N>%;JDjqX34Bd@|qUKeMH
$Cq-!mP?klR!($|ZFgL|YF}ucY4u(K#(*`4@OI70&DXf?Hh5f=6<OA#h<k7RWV+aoOD^H=futEYUcHOE-z@glYqPiV6zHy4k{le2
ua}DtJc`JG{MklaeCW{{n~dKc^=*YN`25DVTXvhvPjbGYk2;=@=5I_Z$oN1=_qf|;|B;UDj;E7g|4yB%9i5kNJmY~!AY8GzPa*DC
zl%pa?;N16CnUtxZ!i|%{wA&M9^WccJ1Red<i0z5A{=jzrhiRVnu#EJJ>QGJ$i&HoVSgUEwlY74WG-o1gNrvH+T-vG?W9)P`R<5E
i+gORHD8SWNZ!s*ZxEj`IDdEg<H`^9_O0Z9woRrKch73`)QUuCCnE1}7Tw%*YQ67SKcJO3kuB*&kZ0Y3MfN>t<uhFEHa4T}zPFB?
j+T4@{bJ%7N`7B3FP+9iHdiUtwT8cSbGH$li`aW&yQ&TKac8Q{c-)s8AGUJdLMqu!dj)q~4oPylqHONQ&zea!KdAr3`yki*T=V@I
0o}r&lO|xhX#(<vMwLz~_7>gZB~;?_G9({W^ScktkVEI&ODo^x@Ut)A=3|XX>C~k@t>7v6#8J)9J02WQsFfvN!zac+>Q4}l;p$SS
Zce|@uW8aTyg|3azAuFHJeoVjw4zw|kJwdLa;-b;c!hMXzf|xh<#>+qF$P7%<(UasH7bw~_mdYEL;W)1esm`MvBohH#u;R!J}kVz
r+o}Q>o>qdn!Y;2@4)le&L5rKpdS?Ned(+ba86pOzFEnqeo=H=RNV!R2ea6cqLX~Si~gS0eJ}j0Zh>Tl^I?%FMYiL<rzfNMeg}*%
!Wf=)vsoDZ)Uy5wyE@58#Zhm!PUO$T!>FHh+NzlG6u-yqSBQV|vUeus(rBG4)Ncl+anZvR!Z>~Z(Bg0kXm_Zu#gYK7`~(j447VJE
Q~rQ2dzvm)TN1Q~K6A~jtrXhxy0X9l+Kp)w|Ev~4OMCr*_j)1WyO4Irg9c6Mm*%kM2g=h|8-IXmgATiXum$>Sl+2BKD)zsn3%joh
1j1shqSpi}b~yU(fl*;(atEca<}uq|Bg8ncu0fHRkveE)--_7!ugYJHyGq|ZW7Z#%@z%(pQ`5J`?Am*H05W4<2pSJU<Yf(vcOyCZ
mF`Nx`xkvmICQ!OhS!dm0&%=Da_AWRan{1I3&1!yU){SmrE@qtZ_H@`<QUH%8BHZ#1^vsgu;1+;r`1Nb<K};*(MIK0IM=_z=n2OD
rnkTThM{i{iyWoVjJBuloy<Px!H&PAL!g#eo_yU5#?Qya{<Cs&v39(`{^p@{kIzPNvGveJ+3jrJDy-gYPJ16XT7~rXfNqJICk~pl
vwmx=eq8*99^Ebl>`WvXPwaTU%ADUntI4hif%*!g&!C(?RK{gW!hY0$DBo-}_^xQ8>(Mnfpq~?bWah}Xzdw;IdY5ILAx$?LN><Zo
+BH2juW2F3a}#UlTiy8Apj|gAXI&!5Z+vIX%Rnk?q0<RJGZ^RN$Re73M+lGr+3D6WPSE7$>EDH2H<S^%TWv)I$Y11NjNTI`mOERT
l0Ks0RF3*L1#2hYqS4$;jxTuv^fZ-0MK6k838DSX>QaBsLc88{RTD6d>iR8MaUAGj%yE~hW}5I@-(h}+f$ayF|Dc+8GZkE-G1YxS
8|5+H&eLoudlJYOvx7c*G0EKPf)Kh^^wP7L&j7AlA9%t(m_Hv7WU24>Vt~_b4j#I0DmQpT>0U9c3!GPm`)p<jY53vx8_W*O{L~EX
jSBtd_?io0T%ay=I1(aWHu>}Ox51rriCPysGPoM9zblrhd&BuRao3EFh{GoB)V$so-n+8+mC@9W&_7o9yVzF%zEuvt6;;E=p&0J`
**c$@MI9iQNc2A(P9=Y+`c=_e$Dwpp^7dU_9Jc>?4uyIdsVR4)`Fs~2FZkJ@3p1ERxDq_AoSWD5y=gk;9R=KL7AHP7nCSZ$4(0BL
!k09IDSU8`Jei$~bIvTgs;uWm_PHH7KKYpla&z6!sv27&dH>j8f(Rdeve$Vv^7iC9bsD@ZkSY%4JxAAgU)F1`F@of{WOSQOrk~4U
<!S)SB==u-wFlolLyOiSJO6Ef(<23(FIAbU8&@<V$gO_Khu)IKpO?kSMM^jnJm#{~x>35X-g%w(1L`fdb8?b1Q)z=ZOYLX*@F0JF
#NG}5P&14ihqf+9Fh14M{@TOBseIb=v%NT!A6-Bz-zqV3<vt4Yq4s)T(PjZYKSR2@uZW;@0Xe&TY-z*;{_SCYI(h2QOyS|sq4fJ%
H=cm`eLa4vM+r&0+5Rs;|2LSIX!v|8P>-rEiR~l1e`rtJ=lACnn*A2gZ%R{NpX+pkq&?f%ivb>oa_5VWIo5^G=h*vfWc!LEXf*q%
gt_VLdyv`wFq=u*m5Cr9GN*d2C%PY((QU!X3_j!j8}@fSNj5`(-+xygn!8RA9GW<y>uU;f^=@=B^Dy;(dfM0SM7EFM{flJI9Z<5I
Lj9(8pZoPB$D!Q$L+w0|A?-d-ftnvHF9;IXRawXPX)|v<^;Opy7xaZ7FjY6GB%Yv(Lt*<5A4~njKVN8^_;(2b;+sk|Zg<(-7F-|~
;qBg=O8tdMkB`E_p<teTxO&(1JdM^#Kdj)?L6Z5#)+2|4@rI14tvH7uZ{KzQH0U)SoFylCdnCTSes%UU=*CMoV^kKAWEzKkCy0$h
3EI&rF2%}6wuXPfvjm4j;j@DbCt&$=TEUgA;#jOaKRH#;i$i&afv|8XibLCrD}{w)**FyH+`XHYpP~Kb2MnjgK!Y>8Xf&I_?*ir!
$YsUB%d=*$N07Kg6R*>UJE9G5x5j~aH6~->cQ?F0(7=oL!soS8Ol7)h(pH>(E5kfp*H##Iwx)y<LC&Yeyxyz+36xt^x_u08J+uf(
TXQCYKi#yXX=9vmewsXd;IgN+q!T0+UwAuks}Q;Yr9*)H3=u2k#RPO7P}+2_)p=U%G}45>-7r+P+{eZa&c7p!IroInuRswR2lp2%
p6;vpC}_Gc>{EW`i&nsSo_VDhx37RWI&V=w(~6x&{Kx%WE&MoTTubM)vn>m0G>`K5yETHu&kcT?QVI8EBR^aa!M7jrwYJ>Ik8bcc
D%`JdF0Nb)J`g>4I$_u?-O=lU+uH|hI;fAEP<iXIQnmziI`x>|RNC6Nip6KR64=89+OH=t`B}%jNrC&Cb(SH`m(ki%&!PNeEL57@
rg_1?JcHa0)kiER*$nOrHg-QQ1@%*U>F)FSP*)1C?>mr_ub<ET+lRR0DB;>sx&G#oUzRw2F~l>*mGNl@m8YBkO0{S~_)(uQ614xG
(u7F587_{HOwF0`Vy)QYFuGHBj~=(;5#D~#k`KJRZAqu>&I!TVDg5oj)aVcdmu)!sdn7NNV@hv2G2gb*9!B~0=2H|tA!g&I_#4KZ
5Lq!~Zu{l=vtd)*)$f7oXu~#U83>v#gh#A#{sI}WT$Jt3F~sZRd&<`-v~n-A$Zgk^r`B=WdD(tb3SYlIO3%TZCqV-Acg4(r{j=d-
_dewkoPH~=o$%n;9sYD9-txQtT;tTo!w0VKwWJe4n#Nr{IB&NQ#yLudAoF5n=V6`%blR;cQGVTuyb)I#YgF4N`P!<y?<4kE_Gvx%
hgO$O322-t@jFvCL0r)L!4AE)jDz-+2RJN#+(94c7y0q%j6)FDNyOcKIFr`F55V8XoiwC#z_K=Wxp7<OtL>+s1=WCFiMxTH41_VC
B*VS3JUfC`%WJaG9xqcZp3xV^nGqc}3g|&}qjI_4k%IHBz2yPt*Tg~p(h99jbI|iV@sD?|Ly)UWUS}lQ;j%7O>*8XLj^@2T#}be8
26#SUi2IVywXF9DCj9@M=I>L8^P}<fG$f}QVe9h_RKHqpl0xD~E(zl?hWym}jKwL;LG^{)4_^rO3pKYH^jgQlB@B7E?);Ff!!GFR
^6Vi|?T~JaPTcuE*I@Hr;<Mm)&J8$07AHZRO()u{$0g8?^Xzi45!pE%MvHcPPKEZQxt;P1Ye?ir4Vy14tNNQ=;Qs}+mp)G>$Pek<
jD^441n(ut$_R$?g{J+|mk^hwSzLkj)yej`9g6>5%c?uP-;Vj?+=C5-?P~U%M5A@Sp}#|26R3Z;r4E+pfnU#Dy*N6PIR9y&C+N(b
V%KXmf>gbkuX7Fhbu;qat`U!?`f<-`wDF1SG)Cxy^+IfH_W0@G*U-|%nMC){$J|P?#?Cb>!hPiC3yuDeKiZEfoA<RsH#28@bOZjo
<L(TA_+O$Z&#)_Te_V{E(L^T>E%ccR=sy^;app46rMDkszKS5uA9e|bLAkNU8sOOR-ntvC0lt(F-+O7KIB|YOApc|rC7xXm_@ZO4
QGTl&)W22wMH-R6jQ0D`NX(Cw0sZ+DU%GcL0+kGt{oRS^zB~HNV-L^K{((oa(})MGb7cDBROD3I&*;&tb7bEd+JgOd+cDyy9~k|R
HBQga+%9olX(OyZE2Nps??4-lljPmUQMth|{}ThMJ9JG|hwPjvy8rBbTK6_O>?7>Kd}q4Wj(xF(WPZbaLHg(*DV80mE)1?;k>i$a
C%{R_<L=Y{Y{lfQBalx4`XUQIqHz^0Qq9Tf&fiow`NKk7J%A5GSom8zlqCM5KERjE6)r_T99ZId+(C>FB>OD#KS8?F?ZcbKvA&G%
LqNJn;`M%=2a>N!-W}AH^=>-><J%qH{8zocH4S6!>(_<e#`u87lcLS+Ms(hW{>3H_#vy+`$b05ue1hF(`&{@}^qFG<vD|3@_{9Fs
w((1$J}p)t`5gxEyIC{s>T|;UP3cQ%G^4V4w|l|(7ENbtKR}#o`tD66aa>9fuUiQ6p*-Lo4Yo@}uk^}%Q11Oz^$X^_^*7&{_A|U2
i$Aa7J|yE{u^)QAxzEDIzsTrD=?pW$`-KcTvn&bv^^4kVb0ImOBpw6lj0wGe7?3@xVwSuTf;`wfQfm;2AHGN+Z1>)f-#{)mHEhfq
Ih020US9sRu7S9}o8b8*)5-@U0lye2cW*s1Mv%`v%R4W&BU&Q^?`pB_^aH@_Sefpq8$&PK5nG7-RT+I8S1zC+29zWt(~{BIV|0BK
6}j_FZhR`-AFX-v{t1Qr%=2GVPQd#>zgXXM6?T4T_fF3%I)SqD$nY+ZZl{w|DA<!co}6JSK>coeXjo$w6}mqR{|xOGItli3W2n$k
5HS??`_o+q>%Iv)KivOOayEzdb;$%@V@QWs?xH)>DSW3<R$7XI$xCYYO?gd=fcv8&v8$-`H-c3E7zFn(uPyC%pab$ZIz*{8VC{$g
b>bRsfx999UMA&T!q?k;q;?T2pK}_qoYIho`+ok}$I<f=d4@*2K+^Q9%EyT1zxcLj=vVvl`rxJL*Uwr&d7`pm?}cH+^Sk#u8cpg(
`rv*je(R;60p<BTSq(z@U)yWC>o#ot8wUSZYCTPy<rS<+WFJE5Mkl(b<SqO-dYM!)kELeik?iY9K);F$u7w|<KYpdrh>-V?4?DD-
i1~z6K)czg%F+TO$kxfn#XCW|(!SjHCXp!@;XaK2nzJz8z1qTHXH&?x*XM2#+6$E8FR{-X(ph|nh(P=A;CmwbtK^E+Qbqj7NqtpP
a-|H~{PFwzsHsHj;5p02?~KcLsM#^z!S>O29yg2-c7AxS;Ka~9Xj~}i+1iEZy)9}Pi4?w5>Au=P4Swy7NFKD;)_h3~N9E%;*#+4`
P*Y3aju>VP&x@Ukd;{kp^TW?E==~;*w|1FRXrEF~{qJ9(AK<hdPL$$ay<IJqfz68@<ojdyOh@#rhvz8sEGzo}eN3X)wS%%xpdahS
gOz0Q$_2U?P4klkygyl@cEdt=Pv)#aw&C!c`=w51fon+g*sJ*WqQs$9P@CF5IdBmrx_3K(@?$=3OO}%&v$J#Yg~5+5pe(-I>S}+M
Rcw9&Zr&l)yUFicC83L8f6n4m#ltJ8K1mZ@O7(u(A#l3)oO%ega}<vY+QMu9^r-myY&UEFp}A2Q<Cw@^1L>L7oSyXXKY)L9KbZ%{
1noM@=snOLV@CnS{$Y~$4?+IAQQg@5rC7h9cIi&o-?@ZzD?VE<1ol13O4G*d@7*U+q~ljB?c%Oq@_y!EOpn*pre-m<9{}_w<tx4a
5S@3T7t8xxrAQnDKTlio-*Lba`)t<wDK6_PoO!^xCkCJ@kqg!mthh)b&$6kN|9A|#Lwui3KTSk;={`SpT%|tb^`!cb9y=TANfR#l
RRjLX?x>#b4C9m+&-MJpzQ<mK`w~$>=&YSoG#5^K@2+`Z{EsPic6Nm4EBE(hW;EmNlDH=tU%uF7%LlmLdL@SprZPZFL&|pmy7m-=
K0D2a|LN4%DcK!$rAe%PBf1>hf2|+v!&5$osQTrNBu^UiNBw#Q%T6NR|18Dv1J8SlG|Xv$<C0N+WIcuRmo%9t>m3F_*|olS0<<@F
U3D!G>KBa*T$SzGKdx&Z6itj21GsYF=j=g=P^mpss|59OdW^gAehTFu%9?9yg7Skt8E>qn@JX@8nI9Lz`$}|N2dog@I(4~UhQ`ag
EV;dQAtvr&TqD(u)0oZe|AM%76MY8epSqoDTvF8kf~oqU9;JI>c`yESRFsTv^o06QUGt-@+aO(;gO)&il=j7=%T8hNN_xzMWpJ9N
J3Rah>DqVn59|k#k&ou>q_U1FuNH^#2(pguUeSXJ<CH8M3){MQ;pDCOMyb&(e|b>}q2Fr__cPBe9L18G_5MZ_=QE5yBqcXNlqfEb
MBJmyCO8N$+0osF*i@C;FJ0L2ZX#If*@>|LH%vHCKB80@`j%ytFT1_e)^o810RZ<zy3L*p@uy_Cw*+e6bep~Kw($A~sVO+?#J+!P
2=?6|^t%T)C<@~nGwYAB?GKU^=>|9|_U3Zm7j{%}C|sB>|I}sA8w-MTDMPPW?0pU@=XB^jy548wtj=xHYw832;C_i-QlFm0GkEzi
NN0W{@{A0JlGt(C=Kv={e^rC$@htlkGe(O5e`WML68MBw&Y!)1>P~(>%i`SgGxe-Ef+9OHeWaOfcNs*He0ct-PIAWAvn2By+K<II
y{tDR$D!Qi?sea6S%K|qf45}w0jrNJPKY~a+)0@DUVVW1shnO)+^%MCtiB|Gx97=?a?@qm!!{po4VOs!48GJxy%+X7<Nc)-b!;3;
6&L-j2RnB0r2}y)ibL7B^Pi%-ZrT+A`-3h3UTqT&h5LI!@@F)_WM49<QmY?@{J|9o5zy``x28*Wxqx_^0-nEqYt*968)!7cW%Ey!
)KH<j6&xzh#)E9U#a<DBx>+z{+GC)nkDVehH_ZtlewsP$mZNogn+)Wg*}yH?x?{NFAk|}k+2;;L1@8x@!u-hfa3619MBK2^l<*h_
hjPR1G^{;SAP$x4a+7twlI|AIwQd4_$oh*u48!aP4<}*eCSvJ5Is9Vd_%X#dB?4LaRdmz{j16qNcr`_GC!x4iSDVbP{RqXSkNPK&
;ZWY6`*~}4u>DYbtYGs2OAP0n&qtpkHl5gCfP*VHN+=Cn$I4akjB6ZVaRnReuy+}-ekc@9mSgSP)gQ<t8Tats9mc%fD+ImQmyTOk
o5W6wxeJ0rKioLPwzCo0v%5Y?7>mU-6FEX*{#LB%oaKVCFSKotY=suoOA4<qQzc19;|~|A?3hZ1LwSFeQ_j8mA`n}*+3}crwk|K}
o!Rphur{?<fdwl*u7p=TN&l5_-s^vfFwehX{k+AEq<-kfP_*MBU8GIx1A;(3LV{k@LxK+u?a5gmDoX6Ny;%E1i0@G%yq!8Rgtd-T
i@37+z{WmA_<6sNA9i0ttQj{SD4P4+QQSJZmc*VVYKh{~?VHtvheP%K_D5U-I4kS8yo_NZe}1RvPUyTJe1E`{0jsp?J7CEd-_%_Z
jzjSY(b81*OHdq2G^nP=GOuv0UxJLQVoAgA`>^@jlR|!GvdmWYJ=3|wc&ca$oX@M|qm|n<&Kp!e!Tqx<XRfQUaVSAP6qmL&-XRwb
r4&bqFRm23v9Db?R_w+-JPtM0e_HYPHBrOfo0~U*b+LcXL3x^AFg1tm52}P9U(&ZRwwr_b@&371z7dI>s>l1Wg89CaD;^(Pu1FJ&
FVg|bQU3s>$F^JeH2bgCXk5bP!A~lPzI!2B4aWVe*`L|-IDVf<$KoEv{c$>W9~?sojK87JvekjyZ1zt+r4oWwcL3u@8Nv7MEDkth
>q}WO=*K4mR)lzhx;EHtOoIOOv9GtpWA;YHfvwT~KwWc43x4(pXW0cLhZDw8psV*r^>Urw9&C9G<+Ie9it<Q`>k2!53dHqx?({4;
-z4Uq@MFiZVUK45|JB$iQE%_VtkTCJ&W;U}4lRdhCS>%&@z5SYUmC(%f5jI16Sbi-^)RM)F}Jl$F*m}d_c*W~FLH@2fc2i+wkw3&
FGEc5aW0cw_<imJsJktC{sz;B#5ZDm*iM|z!#A$;Bb@TY>0ETDnE-uR?8M<YA8~QHFDKZ231FRjJR*kaJLcHE9U|DiaRv0}slB+f
xexXoRIlDS`B(<UrH5^I^+u2?>(Iqmd=uq)r?}Gz3O{ZLv%u!H!gpBSEAB!VRvy~99yfn%G-juh)9r2*Yv_eLZ^7aNOKLpF;yE!F
WAw58FyFH2#D0f<r;^jwGtw!J^AwyN3Z;YfnNQmY(z(Y=yvI=li#y+x$EFi2zZs?n*i6Unfo&r4-(jSW%o#{>J_r|=LoqzZ`7*@K
`s>DjnB87!jv!ByzHHQm<Hk>QXs{(0Kk3}*B-KcA@$oqq4r$HK%1C!!z7~{mTitU5&hNg=O=+wj3r`K2+>4tJEG{j8{c51N+oA_f
-=MpMzx1Hk-$@*O-`3=%qZf)p88unYc++{Bz0q%zDK?+_1Nm*+D{8@cF;@BXBQV|D%NyfY{~6?Tqjci^XRhpj@6VE>60Z+&*%8=d
KowGd&Dr8ImTbu81J$h|4j-C#Y}x)6z4sdVVK$I#-Q_%xPpet_mYCCESbk5yo)oP76O0cUSUS<UEphq&N1$9{iuBsqQf@w#WZ~R%
Ly7#AbS_o>+7I>q>px_oFnd@qw1+VV$#dNg!Jrf;Ts&hrx}J;OR-a8_yp-e*?lBdco~Znj$@bfX8uANWpdOUH>+<^vSbt0<qZ|EK
Lub5yC4Fbu7kD2GeU#{Eg8RV-kNkKuY7>Gy>XrR;ASMq*;-E8~gSIVuUBmPpx;F)~<$ji~gYsGCxZ@s5{z;O*Mg-vIvu2NVE1^Gz
YLCp9X#7Bhbw-h`*yqIM2duc;HayE@`#<k%sW&!%hSxr(Mo1ilaSO!r#=!ZhXu2SwFM5xq=gIkP5QUV=li4G|Pvu?DP2URt-Pd3t
j0-6dE&F3SO~?<gJd#~wbhcy-kkbX?*L!9NUSH+D&$E<e!MxR|pZu<O8=Hmc&-7-LZk73?I)Ltind{5o`YvT+w+il`AH1=2^b8;l
<^+i)#tL2^TK*iX{4)!|Tcn*Wwd~zB8g1kthX!#dKP105ho0^Lz$MLC=MU{6%qyCHm!Nq^=dH;(8qGqgN>-+);MKLi{7AQ2AP+2L
^t;~1&K)tUK;KWO3%ZTF@4a~XoOrif&il6!tHw;l?T^zhJ!!7Q`LE`0OjvE#iSzzG=i)UjoLr}m8FlEBDX#u>)1YnQocHfim%r^@
{rB>tWx%>lAFn*)5bj>WZ(~*7*W>V;%JoH07UAi*Fr#2IE-v-^g6kO~xP1`KL*7eA;npv@{nE7qarwV1bYG7@AE`2E-qpmR0_Gpq
_WIE>5eV|B`Qj)u-2IJAi+3?E@Np{qk8ir^!Ff+}5btugCr<Bp7ST^L5SM>pPai#8Jn+n%$mVKXeN5X4W>>c0^6#Ff5x?ti<%dtm
$t6ZKnqyH#fcbeG9rH_8^PU^vq&L2fj*7tFAJ+B5(1Hi#`D++aA3wju@mgh<o@o(z{_hEs(kk(B`=-o|o&LL({2#2<t8j6#=*p#{
ZdR?$coyA^lgj%ear*%+`M_;ogopWh#Aw))@qr)?PFRTD1$8pIc=I!h*JZy|BjX!E{t~6eD~V)$Aky<A)Tf1$tiL#Yd{XCWm*yU#
zV74??=OFcpWP0pSCmGa9u}`by?#ph@%0Z7zaP}%{NEq_iRk{a_*6PR&P%1P;`4{C=_SqfNAPxju^q~b*R+<OIqMeg{Aq0Dr;{HU
TztmI-O{^<c;e4riHuc0${ioC2d;d!{qaYiIZ1XC>0&Oe-banmE&HQvP>X$kJRb<?XxLbCbbl*+;IT{JEnGZ@j4ob3UOOk_`Q4dh
d}AwtI6mHBHe53%=K}%V;|B%O{_?}yzb)?r<)(|kuGr$fQ4;^>?yb#%uNP*Q0T6j))}tt#pRnfBos}Lp$crhZ={H%-;(RyZoW)r4
R{V!0R#=XhkBd`gbZK>R?qhPgs_q^cd0!tVFDyTVUlnU5f7FfsPjGfuqZ``G|ETb%JKuJ_Z0ICTJt!Yq@w2v?`SR}TXfi(VKAOor
oL!s9=;Ed0^VI#8IwQ#W#*=^IuRw(oaz60dTU3TT`on)@(vR<0+g*S-IfFumHJ{I*KJL>eWj_o;Ix0Va<(>4y3i114;<`T#q1}9+
e~%ym;vt)Aojh<>fH+D~Hfz_X2(Z5|m8=txBS1W4sTaRyHg^?3#IWh+emay7g3{FnzO~>3f!-o+_|BWkIYf(m-}GbD+xaeXNQ}d6
>iMf99=hjeQ?+C8%g_5bDOH`QZV`Vc{vnefUh&nXZgOJN(RK65gsqtB!1ixi*#4DFb7%LpX)Ha&V=A`4!({LO^&;0BDLs_p8^*^p
lf(%YVdERnZ>|RpI~D`{#TbA8sudc)GAGst>Pw>QYqj^arU$oTpJVR}z6R^bwwr6$!h4cDe3!h2aV+TP1~<TS(9agtZBgM<KlCqQ
-d6h#`DH$=(YBN;KVdwBG@A`$z#p~PKi$=->brc#BM#4I*PT-t0Qct@6Au=(J8nDgJt{Z7>(>-r;FG_e^PW3?>$p*<ohogT%!c-l
A9~{XpkMwpTIaGS1?ukw9jE-q3H@ShfHYWdb<UX=PZJ}fi}Q${atzJ^_<w?D(L!5K0>05_uIY4)Lc88Lk2{arF~uj}Vx6Dwl>+@1
>BA*2rnJ8wnU?CuW}@fUZB#Bpe=EuRZ>J`se)XUInH1VrJG#hr4bWfjxg=9@$AkB_ES*j!cUW$PKO4CGDwyq;Ypy|8DjGu3+R9x5
+2?O@@lQMYq3@niQ_E*wFyOr{W+#@yI5-l+PV7hJAj3%t+9f2CloRUOI8WL8QsVF)mj3?zAwJWpoMbx(CLWKD8UR>)ahFQwVk&jI
q=iTTatzCD4X06|`-}MqpZ1T_2eUSd)=mLyzyqV=Y_=aX+g_s7{`x=bXiTaD_=;Y8*TuS=jlWv@^|XNIQl5A8<A7-S<~`&F`};C%
r3R&Y_(>S|g}zSmVsks?Y$=yNHROjwb=6@QSBtUA)nZ3G>#xE4RbccPWGHqei(4bji_<@=On9aS<r1UMkSu8`vV2}dDthmCu*1F}
F#Z(nt@088%X6;HIzB-N^R1h%i8qX=SU)Wy@g*QlF66OBHG;$$Sq%@n%AYUQvTKK%$b$TxPd?E5Oobk&6O$godlQyvR`wFM@PK?;
@lZtv#zDEba^Ch1sJ~2Y<cMto<o})a#R1yC#d4QWi+}Or?&xK3K0HIN0C_%XwZr7HQ3&$IDP;4tA|bTDVQqXj=wDD7(DQkJfdB9I
w=BE|<b_SrcH6G}%h%n_T0b)!=HGNamCF4%;u<rzeij1j8PP+ZFNODq?iDxWJ})341imz`zW03=jMsA{`|JoRdSu|T!4fbYQ28wf
DK0rtjnci=4xZ~StseMiijan%1m`<%R_T3R3~`LY?ln5rLef*Kad!2IRdZ|j-2;K+i{s9s3-$26L&+7M$){nQE)Rw8avd=Ls@+zf
ih=TD$%;RJI-q{0Kdtjp0gA|$EQ)@~!J#bui4UKP|DL@yfBnb3efZrIA=aL6;BcsFD|+S8+4HRnDBujy4b#W#aE&i|EBt&mcf+Vu
F5JW5cdsziAGc0a*+bzw=Jqq2E)eCza47dfgi9G*f8F@7R33*z;lnSki%~1MvIUMM!EgNT=aXwA4#j;>eEG4JzheRJ9A7y?A%`R%
cD@MSw=PzB(sK%!S30sTcQ5WB$=?Ng?IZZ8ReW%<Gt^g{UTq6{HI1bHTR6R$5)K8AS@`YLQ&i;4<63tc>U@m7_5DEKIKk<pCl`9Y
-^xFq-I!~yRTq-sP>OOy^zX?v)V{~>-Ytc8d;*U{TcJzS_wD++z7+bqZeVflDFHq|ZC&H)2*K%c4SYS>;2!_>Fu%y(X2uB%hayN)
!uYR=CN!GK_FLO6v`DgHenUtAg8Z;^AN3o2Ut@o;`2|Cg`N!U$9wvDAbs4DEz3DQ7<ZXGOKV}t4rs3Fk;&C{XXP)k=ohCw2ZzAy<
V8*~W!qPI!bhzv&WaAg$qYqiV%DxiZXM!{zxcYJvKb;%<&KZ*Sx_~94_~ww`Lj=L0%ktt+^B)IQ_tKkOD8v<FKTrFKxmdTwU$WaR
nYY0d>Njy1D!rEshw}dH5qmga_PsD<)S*$ug4|!M`1?`x7J{ynnRf8hW+603t&icI4+7v&dda0rzWn<!^y$w*W#Ixqm`10!*KP|g
UyzEK?|muUODEBA^vZ}pVc}31q_-)>*NjFp^{O5JDv4yARdVb-iXT#D+~0*DcP1~0{7Dl3`hWFbhT!dK{&he;U_8K`tDi+pCW{-a
j=OIY#i0awl%$gs!uiQHKJn!?!1%e@U5_5;=xwdy04<1@WkRI76MXNF&%WFQKJ8(W;Roz@3y9xUr;GRI;85QABn({2#-Z)Sl^BjK
7sC8Tap-?_e<;u&6<^#m4FyZvT-o`4mkIROvH=s`g7r=;r1InzkB(@;+qKpQ!Bm{Qs`u|JobTQrw$$=fA98#rp{#Ccjq_)uTg_24
krqO89_<-2O_2MCx@`3b%|(#ZUTY_w8j7>S)EP9a%jQpa3p(L&xPBmA&7BPQfnkzxy6jyIIUm|QFTVSRdguzyCn<?6v0Ys_^|a&z
(NpXY^OXO7q(`OvI8&$()1@QJ-wI`*^{|5bW95HFE*{#Z^!7b;Kl7RBdBS@+U9aGNj~c3a7Q62U$s)oZU#6~O>y2n!hq~~BYwc@_
vIsnfr4-vN$hnW{PNo5{zsB`aC{xASi^@MIBM}Bay5T*kF-5al*!8*iz_TuJ(J5hgY1fW+_JJ~v4vO<4RIb#H@ravF(7f9je-vA@
2hxjv`!e~ghX{ZBEO+^+_y_jitl)gDaT>#lqZ;+S6RdN>i}#(|#1;PKMabHPAZhiUM}1)2hGJFS&G7s#y)@7p;AMJdpu9fLk0dql
jYrIWa=K-=z0!zD!|`c<YOVseomiv|@tlqGH&{#*WW7Ih=sA$DV{#V{4?V(}cg?Ps_BC+ZSs1wXV08CeZWcNee@>+Z9|*qJf=;jw
Zthz!)LaPi9HWDB{!g0zFK=?wi6HlMjz0ES)*8Mn-?4y#or<Q=BPbN&0NJchuZ7^(@nLRcW(m+^&84K)-RL1`x)2_*#^r;T0XEl7
P!hx0ljWpLI+eAuUb*jxdbhli)6TjQtDDnosLub^aMqEfD$4{}j}-Pkzk(q3zk@_d@%zym72K+)aLX%Rx+`kl{Zur==_Ooz;BH?_
IuYdZMn{uCVeB)ZbO?}N&NHa^2sfPoU#Kl@Qo7ZeZANLz<+h%;WRUYEt=`A;GxUo#wEi_O3w2i57Wf%rQ_u0A(%LW%+EpIjPd&iI
4Bk(Z_~1nil;;w0cSGNFyj}SD-aSspQ5sF>M~vB*OM=%hXsvf7Z3%+p>JEKF$!~|>BN@KhCAkAgWo()j1J5zZ7#fr;q0wv-{FwV>
fhxt!xH!vO@ao!E9-eP$QVWBAQWcvf-9Y`Q;vXyAhJI94<B#L~mYF*(&U=Ny@%4U;S{1Qg(+uqzx;oKaS#eOyQ_=f6H=lTOhd6&D
^!FQZW8YL(+zroY=$|E~zGM7X;{17`V7i;;Rn6CA-MaSy-8cJV<w_7gK-1Uqw+1WTEJGgN>$CXQq#J0w9hpk4l|;N?(GBQ4D~Yq8
xdzJU>p{OXsl45vr?h5A-hARM>R%!<_5zGI_#=0utSL$UVphA|P<dluFxv-w_pO%P?tGH`M_7DuWBExsM8JEZUQAqr5XE0yd~5Pl
EPjP#Hry{w9>N@hhFPkdLm0m+txqYu_fM%X=YTx^_n%$+q4p9LbxY#=CKx9!B1n$3lJ;n@UeTA{y&ehey1HS}VKa#HFMI*!=hUcN
Jww2y$UcL5!hDXJ31I=m5;yKGg52D@i*Y~<o>%rk>S0`hPOAzA5!q)emYleb>1(RfAk#GNU4Z8YW%QCR)|1f<ZGScWV(@rRWvW(h
h;Ni{U$B!U?vETGU+A8{^DV)A>HH;X$Ev-6xE<4I$0rfz&%FxrPduu$Y$=U4!F=q8{$l}gdv|)>ze}9|)-1rEJCidU!FbTwFOm4j
57h6hHAr>=LH?=_@!h4daiR#v*4P(spuSUn+Vl#M{g6I07<o_o7oP9yFJkAyM5wH5NSB?{v2$l+cEr|j0e$zdSh!E!xB2K<6HdAO
%@Zg3K)W-;LEe!}Pag{9WU~(|{=C5znXfRm*c`vBWal<v+-GLkjFi2wO<x?R#er9!IHlR#dI}wPPlre!5jixjyTbIYa2#D4usLWl
0e$xjPZnWvSz#Q!S9ADY1vrl+`!qFeBBxt(+l^!<emw(xK<|M^8VBFIOiYFzz=h0!)0-Z!{4?(t%Ch*d+n+?Wf_BWQFZ^z^^r&%e
mMprYb`$s4cLmryn?F<DqOaLfVJyC-O7Yh18u0j&6iY9b@R-WtgPs!VJX*b-XdjCHrQ0J^?@E`o!k_od-Er##jCa)cu-%;>#O?YG
)@3@K-g#s_g2e3_e|nKVf_zOcr>z@FoWBany<L@FdO)A;`XWg5+(saSj0d?4CDB7<XTa4i`C~v8f_$s$I<MO<1Sy%jRR21WpMu1(
%}3bxT7db&tS(E90QivpX^E*(S2DVx{#Jc2@esb9C-N)NIPrH!ttGbOii@p7kOz+L^ZUW^+eOLC9QLPQPNF5Tzo$s=#R&3Q`St{T
sAp~+v8xA+t1x=V#uVcHlcoT`pB_qnwqMqOw>|p?ndgJQPsZp6G!pEW<fO0ume1nvTOU|@)aW1>XGr|?yh~$=R+l~w1r8M8f~3fR
5L7SFunza7B6sMgy+HrUjJ4b_j>>(b4ReNs71C(7Y5mS=N((zbT%TkedZ2m_J;EH?YZy)^S5UD3dc?>}PJ{bkCb8SyDc$cPw;~Ik
Q~3FG(`;ud`KM+$4+8l|zIfg<T=@CLWwc){gZrS2hSJec&WYvD(WYYW5*uy4SCpl0maL@G-;caLO2PX>C7HgCROk>l*0}=rN1vaH
IMo69#gaE(XPw(>+za>p#Wh^Q(D>G+E~fbSk@R~LZabo2{mLW~f8g#;AhnC;8y)D!Zy0oUEA-3V@of9}KE!hEaW1^xxZBRz(0@qc
)Eh~lpG#e@4RhE_0+}F=2r;|45XSqCS39!K5J95$be$J_g{b~pUsuZG&WA{ZzdM5B-}>6yME;>{x|w5cB%0#uDRt?~(g)>oiR~^T
1ziy2&Bor^=V3f(=FT&h;GZs9^Eb~Tq`Q6#z%7p6RR^A+=OiNiqL!m{y&j=SOn16CK;4tYTtCBer;Ihrv@Iatj1G>iB(mo__mr)`
=$^{r!*167K{i%I{yUN@yqbUUAGh^Y&qwFPqqW{iIYecgBS;L4Cok5o$Kp9ON{@0nWSs9Y-+1BY_lP~AO-J*IuFToVy0_)tObT>V
4jW*Cp7W_5`wYE5)X{r78o#tQ^U{4G*in<K#@2<wxDHL#FX4F(<|5DgbJ2Nr&4-FVu%+yYg7YvAa7EPqS5&_F*2{M<?|B%W`$K&+
1K%zH{k}Z!w>1-Pk2w3NKZQEN$g<vl1hqpEJx{{qA44|YF+3iFATNWAGjkJw5Skb~_xV5){ksDHzBFJ4yuU?!%Y=uN?#Ft&|F=85
r{$*T9DesasdCxhTRA@`(W~098|JrrvJYPGuFU8`)n8nmeE;L++&i0^d|2{1D4$||touW6d!uoviXB5liT0iJ_cgH2!>M~3w$(1o
$0QH!6*K2nCVdigA4(W@TR&M%B3y7TM0Q|z@^h!eOR7L$mIza6!C(H5r~vW;y>9{|aRedVir4+y&u@BERM{ykzQ<^)`+jPzw2Qlb
k%n0lF+Z7J`jqJY^V<f<@sfai8d1C~da-(+=Tzw=!}CC&c(GsawKXfAsO?-Kk4Yd;(wZdiX3b#DXVXG{b_G`ID|oK5VR^0dI3l`B
5BRa=acA;+QuolqhQ>hcP0P6K9l(g&_e|*m<C#s)GIU+ey&ogs{6Ncn6ETPOCNbr4u0T&3^DDO?>JeyOnT?d#d2YUAPX_+?sH0Ud
F0f31=ng9Tcl6TZ_fNumTIT%d%1_Vj%w-R$Cz}^QYHwJw!ej%B3l;2k!1%Pyi36PbQXE$q<m2m};=m=RSoe0-r!1maAG9lpGCFO8
@r@bfM~-VyC|6Z;+ZNiDn0K-sLHpfT#)lj59^1wjeWqu%e<(|A+O_ewKY~2fdueqC`k~4`5BLUgIo)^S&GS^sFDNkp`svdyIb!#y
$XBt(**ov>&nBllEY<+V-N?1=3+=z|FPDBg0ONHJ-Y~5;puOu3dby95FZ9<gt_&|c2Jdl6)lYzSP&v<edU90eb5zx0Xm|KpzhAF}
65Vs-JzxxXlll912ul#bdtAQxJLhBfrefoe4&w(DM_aD=*8VSucX}K-4~wg_eKN&y4*i_PrJr<zb_#K&{)s=^(myTv-$(qOl@x1V
Rb+XNu$2txFOz5*wTR`tzu`E=V&|aVJ2>eV(fI?3xJU8O9?IO{Z2nA$O;uhY6M)5Aq_gamVhf%^+%PX<ceoJhr`zmqX5SyyiBdl`
oLCBR&#6d9G+u7FH%%GZ;l|qCA1u87L29+)GlpWrVkq`qFZ8=BSI!j1H`W#2VxKdVrbxFvytnnV{|8m7I26j)C$A>6<LmAwNSBHV
P|(Ndq~b?UKX&BPel9<C!RA>r(+cjd6gy8R_IGB`Uqd<#MXn{2;ZTz5=Wy2PG4I}t-oT0{PLJ))+m5=7dBtBZv9b?d%oT5fK+ap7
w>=reI!7uN#<stW;&(2TOTNH;6iMgts$_A@@4&WiRC-A#!=VIv0g6j8Sk6A@%C?(GkhG(QBk%AyG=wZ(9oxPv))H6lB#S>ND30ZR
Y<O{~N5!`_Vv@9f>X8&-<HC-@p&eL%J5;!ft^(pz0q+kb#i6Y|N5u!{N<;C~yyn#s3i;h1F7$wUc@<sHzEU9hMJcXX*wyQ5m%M2-
z1b(9&pJ$nZX6EfQBFzhNr10unls1Q032o&x3pm67?Sql;*sSX{nNi&e;UoG`^@bp!btF2Nn7l4Sd(@YCiff-{@TS(-c7}>h{vJa
?Pl8<_W-=M(JwQdg{wq$9`Ig~TDfuh?FkE5)K=ti<P~c}mpA`Cm2*G6v{*%R+4q*S&r@1aB=$XAl}m=EknGRXe?dI8s?Oj%IS%E1
THw+JTy{lvd;#|UL<QIVuiv?FDEmGQDfWFs*x#RQI$Pq(WHSE?$~ab-I5c;fKihAh7eV@$_~)lFx|*rP&yoH5CygCPA-7F(Pjnd_
>b+UJw-N74h<cVny{3AQeL7Vfit&f-pCbiv=$sj^uzL?5xe$o0)RF2lS@KQnx+K>9E;#!wmp#7z*OM7e9;{zav%fQu-+hKH>!Dkq
xOH>J021?*C5lT2%pFRGLwW0G;ZpXwVm2SJza;V68eQ1ut6SnwFEabxM2?-b1+FByr;mP?1jq8j{S4vZ(DbPyBCCDizOs__*Hn`4
<KD-eRd!pu6R32f#lrPFL=VyS?+xw7lDB8>c}+z-fH;((|M0j}ybbNZ<4`*RaV2qFPtobBZN;&y;doJ=8;26)Lvd*v<F<0+(18Nt
N*Q7tIlX&ZaV)F+v_?D*HPtiT`?pn41Sz+5FX{{W*XH=qyl7WUePN#uaRN)^)61%_04|DKxL9k%H9mSNCI{&!u=gk~IVwsto=per
M&nY9l<e2?9FO}1P3&6lB*L%iE@j<!rJ9W0_ldxGNitV8je{tXFM`w0CimMBhTaD~J?auWZf7(3{-d2!{)l-jJB!%D0FdYU%f5Q(
ePI{IXAOeum$v<0RqUS48Dw;$>6dS|I3F@n;wCG8=z3Q||0VUu)qPPq=?z`+{Qpy=b(_+-Ll6xA(l<joJb$0u1Ag0fz^k6!PuRN2
+)hyb`pYayD@+Y4fOH03901RUZ(hB57PK2p?(f+fTc0He{V6J6$xg@W4{q76x(^uJuK}hUS9`w%`U_m!e`}Pgfa?eW-Bp%7COn7n
g4Cx<DzMLEvh}}6?sO8qrE|UG%C}4>q&v;)EEp`Sy$9~Z`I)=hbbgK9Z=f86o$IfAfelM+|BG=I+8Xlv*t7TF(fc-6#mVfW*x$08
bzCO?bX6M5pI&4IlQ*5`xnG%LkIg@Y)v)}lfQoml@+)Dv`!!Jq9XaX5bc6nk%P|kd`A_5cKsPvu{mAw!WRL5fY&x-a!gzX8nrRQ@
DRw)1UsJ3l9sQpYq;roK>p3!gGFhJ$QEf?Q|2UZ5*GtY6ODDQNnvrgAbcHu=G)pdWvMGjFF0_UFRi)|2x4R39k9phuG-*@vQ0Qkm
v}c1Bc3y;T%+ari(s>>ouIXmXg=2ME)8W#c15SXy-j@9|=WyCp=CXOd2+K~{$4`%o57_!~CKjHNKC!~45RY4{6vlj~sA6^F=m)m_
6dWe7?!$I;4(Cnh<{Q)Y>{*o}R`O>zP~N;*Z|!SVdDkeIer4c5?B3bW?qqbgpp(^)dy-T0S#cleZhG8$Io2E}_<xx{_ptHE_{ru2
#cs#NX`(-!HLF;SrB}%==1u2*P(HEF<A^!M!SZfNNn5b;TQEMPVd-H+8%^>ScbnR#eK4^8Xb!~PXAK|l-e_+|*9QL#HJPeo3GK;B
^Ox_ego&E#iq^H^W386wwrUWhmpNHGp!arv>;3&XO1IUrRcNEj5IoLdZ0dUx)t5^QLx%CzlWi?GZ6eTHrVLabbric7Og;!=wgt<q
usF%g8yH`tDXe!2sV7sReM2nwTohTnz!vxNd{2Lvf}00=HUWxTp*|7ny$D@@pL*y&;j)LcxX%KkyV+g(v=zSI#-V3f_aRxi61CU*
!h|Oep?WpNr9ua@e-4B8&yXU!ST22REtPdG=i~WQ)I0y#;3^9F%ewBXe~$6@DExoIv<c?$Z(%|WwC8-g@@Xz+2Wsv|gvX-gbcMDr
M&3V#%ap5ExBzwylwFtDhI5kYhfAan0=+dpsdCqV3vFx<7T*qyiy#rLvhb&{35K>aedo>SeZNa4KZgG50heh5-_mGCT@o`-v?b09
C~vi$RX(Um@b)l&K3eS$^r5>?jhvRjd(tGoH(&120d!X%kQ#x?^<zfIGU4sir;auNec8hE%5AMSoDXe(`3Q}e5>S3wmb=Q&{{h{<
0eJ
""", "8bba781283595cabf2f9efb1d8a8aa7888ad27d6eb3788c8c66ecf2ba22652eb")
COV = unpack_data("""
c-p*ucOcf^_xSTXW+WtOOO#b8R5X-!(x6gOX%7`?FRQ7cMN>-?rDQa$NCOoqAtX}DitPP+omX8>kL!8Y=l6bppMPG@>%8tg_l!Hv
J@?#uIULc$AEJGxbDDnq@8riDBezoQ3-dj0!X42YEx)%})hkQi58?U4bWOin%f<CUEy3JpucBADb2uXEfv=w>xBM=e{7hm}c1yU(
qNg`aZ=rX~&@LV`Dfyk>tlY4Ml0PV8`!QJxJ)`?7A55UY6;F-7xR(O2%yC$K{C_B4^rO_2tN%>bU(2O6ynOQdU-{*{?>I%~x&S$}
IjE^dp-a?2b4kDUE#bns4|a6drNB=`JLTk2`1q!hUtx~k|F*nV@U}(=e|b&6%*N0vLy8>qCf!=6MM+<@GMzi_&*9wek!}jcOuKxq
Y9G24wNt+Lru2i4cMgeXp6|zvwytUUU1-9(usv&0`aew9T(Hr_t92Ck$?_BlO$MKh+{*NGlx$u6`+DS4=)K)PxosnQKXr1V4y}DX
UgW<{fr9tcs^WgR6nZR+((g!9;Nxem_MSt*uQWz+?}5KBpSw(Q_E_0}rt7ce(h6RFdHt{aa>S#bsXh=OhnVM6{eDos2lTPDlB2+<
ofX^Gfl^N1;JtJAQ20Lb$-KA(<^Rj_TEp8K9sK1r{W=@gU)@B38;pt8r_jSu^~*jU`WNsK5qk!9Vak`v(BT;%didU(ekr?lq(m}L
JLB~QwEp0QlWy{H1o+c*<ku}u-j*^ha3*%za<x12oEMuIAWFf<i=Mr38ch!eA3Y32@7p~4&7Vj~_j%>Rw^FqFoYlFr5heYEl80SJ
QsCOE6<bUwcsAsAFgN`B@;SHddZd2%1G@fJF0J5gA+P_5-^RwqpkSVDoB%nbyPY_wN5N-$WvJl=T0haFXWo4Z+~T5G0j1yKx((aA
l8XR;TV5-8Tce{zdF0n?PDVV%uHv-ge4MIF>-YNmPci=sc)u;tF--r%n|yEf8e~WCzc>9}#p}hl<+S?ajyrw$@_x=g{{A#w)6Z!A
rBr1B-@_zz7j>e*AMW?-p!^5;_l)Uo!lTeRbLF+vl)s>}yG{JbeiV2~-9oX2e_uXlM{3^fivJI~T9ZpFc>h>l0{LayZ^I79D;@&m
uy00LQAf^y_T#!earZJtfdA|An%bRi?Yw9IUAdf|H_lphW$bseT@H(1q4qoDrm4I;(#Mc)1N5gh!-bz+(Ky;bnNJKn(<Lhk@g?+q
aY}C{zhZco9>EA6nxGbCjPU>Z{xdy-ug=oD)w?;pP;BY>6pCFV>}7Mo`WwYge=(<Xm=Y>ibL4;#l?>h~D=zIsb`7`3t_~N)8Tf+b
V>d-2Idm=U@Np!f=U2X;co6(ozMpsye9Wwv>#@yvgkF9e`QsXeexsm(wHqk(FR}b~gECJNHWONR!x{IhW0g<FG36~>nOh-@`0BFc
L)>i!e#D~ButbzTHL2b{je)z2?V5E5`yU?d7JZ25pPXoHm&D-dpIXpH7s0K(ua$=}aH)Y3ZbAq?UuD~xxy;|^<91D+j^GDUOu`m3
=@W9IMh*G*<iPv(Qly*9Kg;JQ{muL|!CCs7`DyyG^do-AFFNwWpneQ|#>F7{M+na^zMA+YdSLZ};J@_nQ!fZk^uX!`!M!R5x9v*G
Z7ENpFP`IZJ^8LkF1j5S&l-->e;qX6k?A+N&JP;h4l_@a0htSyQsn72Jh<o-0@#+Euf4+L-`Z|@*L#THDKpyG;r`+Hgi}kPefN~T
E@O+}A8*gh+Q|GpUb1oI2<F)k`8=F5o^a296dJIY0$=3EJ&o;-`|6vnu43@|Z7}MK?Zkiw3(QP_&r_Rjl%f2^CHXo!h@Q7r^EZzI
dv$5a#ZCxbqaJ<6hxt3EQaxf4f`7N_evGkixMPaMl9};{+iBG52l5m;t+O?zgizp;wLRv^P~e5RbI#y?efgYT3#yp%?*F(UgU5jf
+aw*Ko#ur*Wn+8FW1an2Wd>gPUh^IvCj;l5-pxhyPjfwy3H8ju$5?p{u2%~~fnCnR&e~CU+`SvW^pq#_SMvVj&Fe6HhvT?%hVC<I
3lE%So^7X0eNLMnk5-8;^r4J1jl+*OzM;UwwY*Jf{>~Ihdp|U9<Mv*V_A-f~<I%@1JH)VG<zs=Z8v}nhFK6gc1YcvfaZ@w{uYIxf
)FcGo7;`c>fq|<{7ky!m@Ruzd_Tw1h_hp&&7lvO>pDrHzwGlkO-Tmt@-!}AknVF2>X}$6dz`v$)K=tf)1kat(RR`+X5PKh)7z9u0
c0^SJ>f4Bs&zb&(r=~Tp$6M46_11s)TY~8+w?7uZ(7E7Vk--xNwBGr{eQ%1~=C$eY4g0;upGdsY9r_D%J9X6Ga(k)e4%&zC-|H9N
7v_KMt{ijuf#5%4wjYA_vtYHPGRSeZ<2)al-4}ECVY@aIc;wQoxMP@}&%1kiGI&emu4=!+_4&;8jr$pRm3Ni(J4EM^p||E;#qGD|
s{#0*bRDZ#EJg4fZs)4e%wN5!*Ls>Fcw)u)ua_7++Tu}hP;ZuI4qi_4E9{XTl1-ccZuB0siq>DP4t*(w+ufk2ecD1heI@U!i0zQW
I~+Y>{QVK8=B9${r({pj90r~pX?Y#{pZ04`ia3D#)$#`ix-oyP4@7h|K=3D}PgAEbe@E_~e!L99%N3-|xy-Zr0Qa&Ng2zXS8Qo&&
KIgJ_5BMj~JS{&=v(uNHe_N|cn}3&bYll<d#`<4*Ln-oEdbHg#)DLs6xOBZ&z|axXuiczk2yV7=?+B=$=>>H`=?LB_wKfFc)w8vd
ViA1E8EF$c=+_SC&qZ?Mt{b~zuMFZh@8A)3cvjfvyLSMB*NgRt0y{|F{IZ7;f>+P%a~bf-gbcm748y~R`$BtGuoZsX7Qsv9{F9*m
s`t`5&-81&{<FsnM|KN0YucGdb+qwdz2Z>=0rP<Cj%y~Irp$-jo=2qEV!wB<ZQmr(ci;Sh#UTRh{Fy^Nwu=e)o;Ul>>Wvh5#<@YU
$0_uD`}Rp_Ag;GZ-Ir4QW?biaV*_WSd>?Fw`0Nothw8Blx!ovurjOa8ds{%hf~;Uqnja-PAV`riZ|2tdJb&*_;p>H)=HlIWeCa-A
8)cm1Y+j?|Li1ysJ{$ht2jO#Fko6@~0NpxwWab-D=y3Oy7N*VHL!#|_z<R`x$yV}x|HJv{z);08+PEM58W@w%T54#&7JIseQQ$TG
mp9y_z-Jt4KV||d&t%HtLH#MHJ6toJXM*un@9S<s!B?KvvCS9?ydpw6ZN30Tm4g=+u3*}4w`*ZR$nN4+Uu!@ABEob1Wn}$G1b@8o
`yF+P+zx5Q<zYTX&RKnX9?WCADcuc6a6jXL7qNX#zO(5Oyg;k{m0Fbk#*ufi$0&S!d;K-njRMa(zt+?g+w;li&0$^>K8)+Q48fP>
Kh-|Xz%yTVy)23NIWX!#;$%b*$;aYBaFUP3gWy?STc@TVJny5XwxRfCIcGI$ss5Fn?r}S!C~`hkBd5F$0rc+LnuIXrMe0>N!|Rsg
=U924W#DCso9l`YeE7MmBZ5G_g?$vyBlt8k?c<SnULP~W9PF@^yphFt{&n@zlw#-?wr$!Hy9L2Fg)bF4$^4yhXh#a3$At}f70B3s
yrJjc%SZfsa^Q>+w?A_E59GtrkN9a?j{y1+Kjg>KkN6?K$r3$A)-*OYTr<l_Y=`Vs!WZF}=z-M>f)hQkdcpPlmmXNXVE7x0xE-Y2
mhvR};<eG+cNmRF+*ikRO62i)og16)!ocUZuUh&Y?5WEpw>negHmOnNlQ;rMN>ADWcIi>cAxrlm_yzOgv~CFht=(&%fL$YULM0y8
KhgF%6QJLmJ94@ajQdkYkMyGWJvjH5yy!fP0{8Fx$QzH#{i0WI-3sk+g+`tvUf-Nq7g_{<(`$MgN)bQn=kE@|?KE%Vwhh3)vV+VW
+)qgx5B(1E)9sfwFaeMAoqEMvGI$K`lsUczJHqMw>je}#XT*KYR;R6RoI5d})_ynVhZV&jfb2v^g9@g+jN3XocpcI}yH6eXcX;c%
Y&?tLnj4bs?gFAOOCRF-^{9kd>-4doM7(}TD$wz?VJX&EPSTf)K<~&8H>Y6#Ox1^oO)!p$u6@GogW!dqxfAOdGW4ywife-ZAVD)i
lEUvuJ=ZXr9CQwCD;J``+Z$I;@}$V8U!};Du?XN3pWwNkp(CpLYYes*RGbg3g!UVo?R6B(xs80~<X$jdPTU&x9IyM>*KPaCRFjQK
*5kUM_G{od?(+oPPIp?2yTbgHy1!~Y9#@3Np4|%LkL;<*Lws@i+z$I;eM>rJ<3l`NRM~yL1a^$v#3wfg;dy1flpc(?eZ5b#W9(WU
Z^DabGY~y;PMgi`DRSx7-g@3U0d~vK`Jb=9q1XYpmG#zrL?E{}huUPK?<XECkL)eLPFPfOB0N{X_W;i$N*XkH%_FWog`P)wcIzf1
kd@ssWeb`e_IZD(G|Cr|xj95q03GVfx5UxbyTv`H8&?a+xAEZN<D)6?6^lJ&D=GN4^y@I=6os!c-QvVUcw9bq&W{q8#nH8@i26=j
-#k)y6!%w)w%+R2O90&#TjmAP_>$Ta%b7><Z(cn2P7C}L){;Ml^ZrBod3yM*SnS9C*!#rutpe=lpf5egKBL*SrqP$)wuCpxo({%#
E$=Mn_E4HU+fP=$8;bDN%{SVUKq;q6<?Lixn*Dyrk#|ne`jPyP8%#as`S&PNK<nGwJHn$^X<$FhD#I`R5xj$J>~V_TxFXxyox$r7
(&=?&226gZ(Ctg``u4hXp&D#wlJ9JK1g~vBsBSk(FSq?^^b-mnTVs=gY5t!BqXw_ojO$hHsj!6%-a8XE<zhQ+fO+pbpTPgTarq!L
U*;N~zL0VU(L?gFc(8x|S3VXGg2(hzAF~eOF?SlMIFLf;;6ZL05)^pfOOa0~@jhI|`RXF8v7HkpEA;^U-G?`MV0*aZ=M5vlPt{m?
%@p?o!mIUOX+r&Mb9k~7f@=tEPqsw#&orIW0QPaX#KP=t2=2YdZYJ1sbFXJhg=0Tz<?StC&$de_af-)w%YmNlRGDHe8ieXK|2;Wy
IvUJ1k^BSsu=FE-$d9ET@zXTU0{w`ert<E5&vsy%q5i%Ohpmt}313a?4!`uk>IK1x9$3BLe&UxNSiRtOoqmP)oRr&Ao<v`~2}Q$t
?85Wd36Gx_P~_sVF=tUb0sTRBK&7P}r5`z8oh}=XKy&6#dUPIrzi?^)ht&e`F7!}NNfz*ZvvprpiXFvqnJen_m_pCHYi+t=|7343
p8#<RzcTtkLQyE6f58yXDgktixWh}J#k(F`&5OP!AfM>L>uR*`GUGg4V`=jgV~^-k3SX6uS(1xzJ=7a@`!H>Md{{Jp2?efMxOXMS
=V`F0<3Is)Pdv7H^#}?b4~q{)Q2JTXSiMEB!4A`LNP7D4KOBF1-kZ}I$0r`_zwT|GfbrKq`;5#=$|t>Ds-ht+(^uz>owEUrm!c_J
+g1*u<QJDPSb^JJ!&O(~;gs^LwU&!W)5iZeS%r&&{8v7a7nERLGVb+GWZ!bFQq9j&;)q&<H~k(SPW`@?LdTJaQL?ySwVqyiFGaw2
{@-uuDL*sar6E={yVPL5M;8h`#U~bB!to4!W(;UYi?<*C#J|S|0r~iUe}v~>sGp{NC+`;h4=TQrrpeh0|6RN4HFK<&$a2nq{`=45
^Q#_w(5b4F8TMcE1^(ynk-}U4Szo-lZND$t4E+N~!gC$}J3k!!&!P)|$TIMAvxR%4ktZX!oulF&S2Vx3NSB~|`+hcmI!byr9e;Y}
`(>SKjt$tQY7S=8$&-QS-+yr#?DQ;ydN&*LWZ>}|AHN4VTv_FN3)UNJ9EGm9fWP><bZ0df_viVIgY}>n$CQuD!2B^o+#c5X?_~tJ
L!5o=*UFnaNPdzJ;bHTWd<f64{2ZYH(O*XqJSZPOK9Y|g-vzbD4>KSRC^@vKE36Mi`i@CMbP@jf<wE%9m&;e-#kDsO-iky=jy$55
$cxB_Uv5M`{Bk3Be$mHquCm%7PWb1SCq)mW9DY5JatOUFej*Q2PRsI}<ioEoB6og$5xKK?5MELq;p;bj@avaSFNt3G>m|_(s}EEz
zh3zD#mbRiU*P|~&ao(mIE}CG<QviZ$Bk!(MUp2&XXcA7mm!|e;ZmJ$G6TQ#?3Awu^IXf(o_>h=ZksggU?&1c>DceAeK#)J7Nxso
lpT^to?y=}*yRWG6$PBUr9hsrj#+r1Gt>vWhd&BnzVfKNx-Jm-P$+&2>zMIf3`Vf^Xyb`a(EiIO97{A~;12?Pm%_Z~!H^!qAinEn
gxK(j%=@!V2S52S&*VF6f*?NYuF-~NM?kNVv-Kgq=KZcC2cI!?M%gT#o(2B3C0QeT!1{0frP1I=KM*k{+K73-==*8-a`4Yr40izk
togkCZ-M?`kKv<W-M;Ocu#_tdo;~_=b6%nHS$YT^sC<?lLI(psEMqAHaR&!_4XxV=`P9FHKctB+Rt`umtUQPukX%@K0G+V|=k`Z<
D^J%p?rP?@NnR|Ugm1(z%O~L*@k{XhqK_k^6e*QV_-~d+lN>Uhf6$7B{@Gda6U;M%XWLDJeU;~RWry8?dMjUNzZUAF+rIfA*DaQQ
iLkzx%-yg9>f@}>XYFBK)_mhP(b?eVH~Vfi75p^m3P%__ha0xqD&ZW#kIG}qA^1^wY&irE!pq_#<sv%R^1-j(DLDT-Dlh$IZpsMq
1bfV(xY7{ju@+-Pmyjp;`3E+v*$(oQeLB<${K+c<r-A=gxBb$#W5_%Cj^J6>wn`5qPX=!CKr51&FY$yD*X{>-^v~%0aR+&4(nZgG
F=+*PGITm*4?ha~LygO{u0b41>5SnARiS=u6n2DqsxkLw<1GS5>3)6ZNF=TAT8+}ZQjGFjM4m8T*wpn9#I02+tg$K~PX@j~r1T7|
1L<WrFZcm*EVm~vf%g5_LI2(=27V@S&kpeai4;FD0ld}k&Z&Wa`9$AqKVE@9K~cFU*oBM4DkV}uFPA({>4Sg5cDXF9!}tVvx@kkb
cc}gh{;dx;Ixp@E`;KkwY@mOP+0UB`@Q>&3se_+vaC%nEVdnjlzl9>$CzUZ5yMteKn5<s8DD(d1i03L_s1K?ur!(_FuIKS5Yn)N}
EIot{R6a`&p@V_%n0f6C$lrB-TMrmFioRsHo<?-BazJt+@?hma<U-^D{*ysljT8{x?_D>zylCdPNnR|Ugm1(z%O~L*@k{Wq^g($W
0(K4{{1bT~Ijl*j^?>%%Rw6$99rOM9L8CRW9%0ovbSI2k^0L()P~KMwjwkfnV`gf;o&oeLoLvRu*tEW4`Y=9>d#Z9B;<9D4=5B{}
Q$1zuY%ivqqX%~{97gby@=!S}eo`JPhs8ti5`3gwL<cEf=0)wTC{iBuli^*bZzoUi^InVzf%ad2OUx&kJi!keWT6h@Y4v_Ri9S%z
hrf1&_+KgY{2E8{PQGJ!kxp3ClYy&=h$T*A+H3crNtqD8CE|GV`yBMnKd%^cH$suNKD5j1R-iibUARlxwCdKsa|{P2+}K9aLI0Tk
M&deo3R<UVxSceKf;V#dlnt<6<5Z{<27apEQZqi{b(QUhp1QuE<a-c&bu-v;8kw?lfv(LGMrk<Cql2e>Z)4b3dtJd4`qiU@dUXN6
yW|1OMfC#c9Av4X>qU{<Z41jBdjWKi@(Ddn>(T?&tikRph_Fvvf$*_(36KYo1CdM9I&qDYUMGULCBIGbV);aT{}sPXzPN5lUReU<
@UpYmw6QRL*?gUMRKWc2o0|JEivOsw-{Vicg(+Fu&6T*tjBnhBC)O|Bj_|YP{cSnT_*yMrW&FqM4@r5H{0dW#-AIRZl+@+dqsSAl
4^{1Y?h5U_LC+h<N3!qay8!uj53SqJ*fYFAjyH6^Li;jXe#{K)<abj3>&QEU=gm@$Q%?}wY@eka*v*eccnKlo331}XFIh|gdpKe0
B=E=evG3Li=D9oHrSZUyDDQ4>4R+ndg^4K_NjmZ!r6=h)C+~g{BI%jug#M9H(;%*U-0mS`$diG4MW#K0IFZt{k*kHslYw7)(5H9^
*qOJ=+d&+)<(B<xVIG-iJ*pDy&6v-@YL6KBEZ>T1h-0s_DiDQu;pA7R*ItKtx8pUhJd&T}LwMNyBp<@_D?dkMa=o%F!2{!)(Y?v1
puV`xT?z9i$t@kyzz%XKmpuI(@TcAHH5~k8FMM~yI@Qw5gLO5``>M3)=m;2}FHK({1?zY^r{xuy_tYCv-Z0*Fy`y=^8RCosrpUv5
v$p@UEzoX9rgyjs>#!o-0zF~AQEu7kD(Gd9LR>z~kIJK0d4N1W#^q!^1^JHC-pIxg7A3rc`P_zc``ln%@ydj)=b`@;u}WF-jDd$*
=H@}X@Z3&Y&A|Sv<N6xHyyLY?VH>ckyRXkof_=wAgGyh+ydc3Y<vvqydBeJYH+W6tK=?=UAaY>&C-OjYVEHHVfc3iKv2~X~-#eu5
fSxPcT>qg%<U{x%^do*)J`nvZKZFlLKjEhtFK6%^`9x;k*Wf-@WrG6YkMKqGLG*z1LiEAvf#`+kgXjV2h452%qsG6cx!j+6YL+L_
7f&qjm=UbMYJQK@w_^AYI<QE;0ml2NxBcA#kJHCJ&_0iEUcLJbYmZO32YkKsQ4a!rdL=6C1ASChb_$1i)2m?1H{j>$sIW%|zVD6P
ZVU59Y0Y-kP%kgnzj6cn;OWDHS8HIt?5DT~#swM8X_lAS1-yw}r$GPnsZ1U0pj8XbnSlMP`gP+InE&Kwj=Y}_@|~Mf2L1o$HM<L8
+>%^sv>o_wSUTo;F~r?1cRvi{yuaRTZHQ~o)A2D<f%T&Y!SdiYscHxx4*i5_@1xtmZWG$&H5mK`UuNIvz_fqvwy(lH`!er0tM!G!
u1~k*_5TcU4n0ar*!Fh7dkgdfWjo#uhW%|Lw(tA&64E`2$%Od#hD(!l8U1n(n=HEm{4ZG%^9krl7r%8D#?_3V6{jGsd*yd-i3aF-
rOPw0*XjpUIl%g$nd{Zu1<bqiv^0(n)Zar^4%Q65lL|^|U{4oUT%HPXaB@YNx1gS+9>`k`@)P%+X9(l@@Y0oX-hkI@W+=3i#(*V<
*!7!1x5}X3Es4LO1omB3cuofR2PWhsC_;OC_jTkEu;c9xT`-0D;1-vSdSFjh)Y#hrJmjLb0;Hc<k*oR;^fa_>NKdF&UIj<NE|!Q7
R06q5O|j>~IQS~Ivb=$*XR~XC{9&BfbSgR=;s_OzzCUjV{-IKX7?`Jy$hV#Xa+DlwHxKOYT%9(@AF}IB_u4~y`eCr`MF8`(hzgd5
{W|R*<OhjByLjCGEznnZTDwvU<UKYe0_G20if28Ac<!4swnZz!I&Wl}1hgZeyiglhHy*Ds;XA}%MIOuR0d$EK_sE8Q9^LPZoMXYj
KkK|UWyit5=Rr{KwG#^r=R^EeeX%UqKeEX}ot`s%Y28{k6yj8?_Dy^M<494y^4gbBpU>Y;h4^P-^AV0<2Xl`aU59b1<H6S_z@Jik
T*HeUmuCwpfjm3Aw)KZ~`8xMYJ)ys<`j(pocD<aT(tA0mXLqW4oPhejDP=J1pVt^VR5}gHmni0eJvCrMPkGpHn|i?F2Q9wYCAqhF
0L7lTaQj;Y?2D=>&wjp+@_qN5%Uxl;SEB7>nE!H42ab6O{b+n2ugefOapH{OqRoQVkKC_*l%n8$eZ(RX?4z}#-*f=Gme=KCM;uqX
c1_z%ZA!lE7kZPypYYZ#bu;V_9&7tRcNhBpw#L@dh~ald^+9d$Z+P!g-30oKPMtJG&^`;D>op(dQsm}noSWf9p`$3(d^E&MST2};
7TQgoPrzIpM?dbX?M9d<xlH<8HUQ!Cxgha+G6i3XaK;H(*A`9Qza8Q&27WmA)e+lkd+(Y+`_?>CxF5$S7mc1R4DnE-3(wm@zZP{Y
BIzp3^IR4i2#R|%>2zDhm_kQgW~}g3O8k|{uu}yv&vp(P8wP%^L0U^Klmytd@AJjPY3qL`T6RgadYE$Nj6os9r(HRk0P7WP#`e|)
I?kyo`PK?3CtlUC+?E1QR9ZLg5+(l1WuU18^b6fp%11EcGEY4~<hluMoqhHA%JtBGqei*|9o$tB`K}0m{gwnJu(#^sW~?f}aT_P>
yTdqM^XTc5O@h{sra8BjV9++|7dZgGeI8`ZXZlI5*Ua@-c+Kye_Vcxq$02yf&Qc@7pkKW|K3bbRVf<Y;X>};rLkAPBZ$f{aEMvJE
{4eIkYmdOV&~4c;=*QMI%6}6@>DcciJxK@slKS_N14(-DN8Elt0Q$pEUo|`4Ay4>jx%3Xq+r++niitx{r;GZpV4NxHnqUq7o5C})
Z(-d2lp3Q9?YA^;QJp`uJ2`_ah;wPvZHO}1&n4FbN?^b9!rPVo_o4hGAHhTNv-t>~=KP!<M~=&!A$XW~qkh^P@XHjNRn7yvWp8(R
LR{I%kd=ur-z*=IQU~iDoLd{5!B4AQU6BL(lI=r|CV)N0%e!X>=Z|giv~Gm)uKw%5g={?DNrigWe<Zu265`jy(zD$m9#gJikrvyI
YIMcGU)3=0%xS<Qd2i7J=*Js2A20^LSLG}p3BaSVrTrxEH~t9Dp9=n%(dO!>Ag<ui<bdU{4~sj}GzG@1fL=wxu&yy%eb+wlkJT?L
odx}O_xgQ<VLp+T9J2uY+a>Z_v?1=eC^UKulV4=k@dkEd9gzdeKamHK1K}UZgOvl}AIU>x^HDpfA3{4*KYj*&r24*GhvdWZLFh;P
uzVo;S$+r~gnq=&FT5OS)4t-nnQCd5Wqe7W@JIL}`apVM^@8-l>VfEm=!58i=mqgp9o>Gy(dKf0>Zw_tKlR0krT5A3a<EfmB)*z4
_6YYxWYIgyemCyqxs{DHze)BCk9dfG^6Tin{SM{(jjI|r217sdWb}LR|IM%L=mz#i)~XC+ki&(zrR#19=x3HGZq?gN!CUIq{RQBg
=;(3_)*nPV`mM&}!D536FH<S`zO34q4}QFi=SIHJuV}67Qg8`<FEC%&fw6PAt}oxVhxzo|1RG13XFa-b)%v>tI)~03%Ns$F+mUYF
JI$b^m)>gLCmP}dH^$e&dO`Vv;JH_DTv)-V%V2M>>A$ZQo!7}-eAlDmBW=Cks>>wsr*qY^CV?KLbq2S)i{tmE*1d!{5?&t*{Ueyb
@4nk0KDc*ZZFTSmM{kX_zQ#OtL!A}|3*dM8qJXL^6gnbatm=2AWpc5N3)FSaK!2NCZUu7cZayKBC&;gK_6R$F<%e5W%AGn(f!7C@
<}rA=yI$xV|H6Q}trzD){NmewCnYKclyiB}xiVV(pJsZ+&QX;3s~sMx=fVF{r5q`@j4^j!Sic#ufP%Mim5~L+I|&Qz7{K;R4^A0d
;drdgJ*wf{l)7zw_xyGq#DJ@*fWKDuN^PY8`KvgGwT*%K!kby|(f&j3%B1IBwDS>Kfj9kbythtBrtop?q^Amw4_x?Y*=tn+-&@2_
;`Ef?*z5bMohWdd6nTBxe&j|o>BVN)|El%U_&kMQjeC8yBn0H+|NRjjgzxkE*_(c|kLFdJ+(t=vD%bQ2@^5lgG%ke+vg5_hbMLOE
#l!C&*`<e|c)U)x$2)+XVOjm7-@hNZBsXC5wB6Z)_~-xqnLJv^o0ZRh#Rp@4t!X=%Grl#x{w;k#`xP6NH~63Q#qb;W#V>Lv*sXdS
IYlksTfpVUYdpLQ<7(m9IXB6Zf$zV3Ca)WM|1BMikJ*zWjrr5@r$_02OAq78h^I;5N6kK7W?@90Fwa|P9}V+7UP{^XOXxZF?JJHt
>@PX{W<T`vcJ`;rGhsZfD|Lc#=8a0e9`u{jO6A?bzAQVortSmSPq&uOPGQh+a|1qwk^Ced!o%h#`4FC8`8m9X1sALc9+ZzCAIZm$
PuH?+SUJ;8XPAlyLw(F_b8n{|qKokVn_Lk8zsUvagNtIUOf%lbs-X|V-y(X6yoh}G<woSgFE@hc7kwPrZ{?H65&rq*Nznr-hhGn*
96~RPpU8uh)3W>~`S9zD$emwbMD8peg!fl@O?>^P4}Sep>LsfeO1)(DLiB;k<<|?pzF0Z(>kHQ9bYe4LUA@<AKh=lmy-T*slIzV+
?jqxL?cn@Oam&Cv;0H|eFBu5>@eYda2mO(oQdH0J1dh^??_y_HFL{a5-G8XLC6YXWKV7{YrC?VCzc5cDPZ&p2>$tFfB(BqaBKQ$Y
8Y^zW{O#kD^^alSPya5{mqPr9=*2b~5ZBKO(KCVhoU!S;S)i}i2@$iw{_I!pJrCxsIXwf~16`kUFXn=Oel#~o2=;GsBNl5xJVxFI
{n!%b^|^*|EW}Hl(|h#<;_C{p_TCM8ANXSbk~zTVS;zMv4~erEg<wC~@YSv{;P?MldH6BxJLu)|YL^?tvvue<W-%(CrH9Z#%189D
bTCi#^8@;W-&sP_=!z})g>|iTUm?0!IUu<Zc@Q}exv=s8`!eL(leq*hq)VMq=ibb3le}0y3EzZY!YAUJ<rm@kMIWcV>XMy)g#TuF
G|6E}tanl|jE~0yvm{|1;&`<Lj6+&Mp7UVdUHfL1BlzP#eJY#_=M*VCD3}N7<30{^OJu5ro96wYpf4S#I1QLzRG$4L!p2WU$M0w6
OT4ywhxm;p_)&RmIRrl{k1dDbL3mkwq}*mYn#xz`m}cva%Bwa%=B!PgFrO_h7J>bjys3BO6VOw3OvwwV|22{C-0Y#AYdw4m=Ml+R
-79=W-pO|aFDu?T$DKSOe&hM)E8t%VNgcjP0@f{c`V5RB?-aY_@SC8=-js3PchKD<FhAcLwXWYI0pCSV4v@4W>0mxNb?}NB@)Tev
%q{WRLz@SEIqviNDyxTg%T9uQYiHFDpN~E~cGRPGlza(?^CZBZoV9z+Snyj7OYOU8Ci<QkUsUoA?h80tQUUASyV`X)59<Qip}Obp
37~UyRHhc?9Co3$&ys8PTcd-NkLV#kb>E&(nSQ$A#nk8;f20SNuGZv%<iN@W?@!uc5wM@&ZOQLXc@aJd-+#+5<lk1i$6J6Lj;vSS
4Cg3hb5b>D2(TX$`kIgSX$h}?b7FkJD@qpCFfXZ4rkOnWc0KPb!q1lXx8*eBqn8islFIKYib;8t{KDz$w*kMR{!zAv(X(m3uC#II
XlSQxicEit>wtIiUC@RQ;raT>5SMD~FdNRx>$U%wDXdo>n)%X8nY@EP=bngb34(JkSS7%DhiNH;!i2~Z;_@u~)<8YaT=sAryI$=y
(-PLFL&{`B;hZrM>*t<8&thY-D~2Q;{toF;I-#-A(oQ5jyk|-zgWtBicirb+<O%ihwA*LcA1b_7I%h6=8lQh+eILdb8LLcK?^nux
mI3RzB@a~QgMa>$g>_emi|e`Fy(g?UR*V%<f%xCAh09Wz@^~Fgg?FqZ`AI&6hs{s&Av|n;XirZ+-5E^qz<U0zk)jX}Q!k=55B$ER
uU_s4|8OUV(uyz8uXelr75q!0JSj(rTj;1eU}Z<9{hqRT*8}`}ZK^t^Zh-U3CgfX>gnrs4zy{X&MApc3fq0V2kKKAfIl{%tD$u^=
qCdB1?f4H#fovSm3-`e=E=zF};~;*%*4L=EfTdq675v9)RuXOXz`uE0X&C4&VCJbAFrJ&;J}5s6#+7GA9O!2vHkqY?KW1X^=sU3Q
xVGK&%`hL83c64UaRymmtuI6UYlthG4{^~2*X-sq^F!gF%bnf4ksMh5i9CoL2>(bPtQ-jcL>|Czzy2z)Uf&pN;sobwc3k_dd>@hz
%Lk&L<%jTr=x6yMd=UBxKh1bK9oASR#xco?oG;AuB>WM+h(3@WSiK;9uzDbRA^ISCKzd>M0l${Ha<yl3xj*&PEYF|%Vwz*}4u@EX
ztJ}}H)6&)?!~;N!L;)zrvDgbPFqj?c$bq2<Ky}@BBHc-v*@hlu~7eO8_%<DGV7@tt`MjH{9Vrx&=33jb^K~Bpr5fk^XYj5ZT>&|
iVoOa>Iokj!Cv4_>Hgp;N@67LQ9;Z1?Zvx2ux{}oO6VBqSHq0+b`k#03to^3ap`$FM$j&9d5g4#{Q}-+Ew-E%G#+VOH?XCwdmi+D
BD$SI$5&P3?y#QLH^X5`8LXqke;$I*<x&y7I;JO6Exx-x&qe+bZn5>%HzR24t}ABMv+>Wn_U?prRcQ&4_80K?ZWp$K{UciBwcZb}
H!gWF5$2hFY*m7w{RL;9>Ir(;Ke9M1NdUhi;%p*l>%Wb)ieD(>w&>K2Jq{ja{ffOVK|G_foksat0pntdq^-CwW&L%NZP*6deImlU
%z85RFHiM=KL`4)!LBv^V7&9%%sKc#KsnFaP44@i0<Y?^AZ1QVc+Cj=Z#TeB5?2^wRmkwQCi>*GR2n^2N{tYA#~ZQJL4%#g49Udj
d)D^9F&ymV28}B}@Ht!DD+6b50)3?q+b~g(|Em2{%}-475sxZfpnD#;3g2vpQO?hA4c_#d?;9eqj1~`j;FD_x-mm*f*=neO?=ANC
;`EeXw>CE%X>qhh2Jf<GQs{YSS$h-Tt2Qt%+M051B+p9iaHyMreEh#Z!h`Gi*WFipq4y8msy3#S`Z`+4PXfi$@CIByG)_bS9U>v4
=NzMySE<$|LC}8EUR6n47+>r6Y>5i|_x;c9(zGY`uW5~c3cY_Qj~4P~<?~<h!I)v;GiE%lYK^adOCLc0q#05!|D-Qy?sGQnfbmb`
aNpf2E#H5KgWW2B!5sEyK095o{~&q7JT-Tbc@BdAmJa$Ol{WoUDCvGnkJ9m{Z;+F`S_kX$RR-bL$P@eljz(dy|B7oc<#8wURNH2A
5bU%lO~pX4W5##Assj5*($8<03wC>s$pJ@b--h<r?t_1$MmJ^)#FH1jDM%g06u)2D|FH|nPx2u=Y<`jt;bHT`xnEyb*%=c&C?7vQ
l8+x>$K)v!+cMp-^l-;{5Fe%<>~f$M(M9C&n_Lk8zsUvgrd$nLN$^4i(4D8`-^_25yoh}G<woT5o7@N<LLaQFAL>|MMfm5JCq)mW
9DY5JatOV@@c)ztDTlv&Bp-f#5xMj0i<Cp;LGb><*Yx~NAN=~|ua`tGlzPeP1?hv(&##x?^o8oxZ~B7szzw(M!+fkHCjFoTd8drO
?suf^)o9~chE@{TLuR3#W}Mc(gS{{=XK4~i$Gj&Ev}t%io&x%rDc+GEXy<y=_v*6;;+iELB3xNJ?q=7t?%4lRHq|MMlCNOM;O7uW
l{GnP66_=C*YC1>NAx}GUix%<MlVBdS&WALjeA0jKf^xd2XgPGbr3-3q{|aNPN8(abBwmy#I;5TDId{8eqB0SNip-Jx>bhby-^(B
Pr3xigUF#tF2o+J4_!K%;BCq8Pk9kO3EzLuFDGQ9<n=`Y<lveq;|*~)a&f_PHVYVk9uKyePl;cw9dzTF^kPc-VY_71qM35mb?7s*
9N{PB{be}>U#sPZ%?`72K;^agNsPX?o}Kp&4A4VQg1<Uu$Q@Qcogd_X#`)kKe{aox{-`$w?n5z)5j}v~57&C7>2-?Vt2KDjZ<^1}
2HL#rO`dQiuJ?1Qiu4W&_|E_PEj=xcDJ!R>m;%=*dmp%yLQj7FJ1ab|Q_y{D^MX>}ZdA>%9wQ(h|L>3RAbgK1Oe*j>Z-tu-q$%>N
Z9k};HHw20ad~<9;z>a^UPF;dIL%(`viZsw0ol~_mCe}m+6<>C#sB;Evy6GqUct*-<DWwBAIhVJyqo0nU+~e`SUmp2-ZHb+`1-f>
0qs|+=hhqltS@dq!*K`EJste-{{(OP87$wn_D{~$|I>8;YkKnQ5ihnsog$Ya|A<Xd|D0X2(?NsO+kc-=FrL4~$4o1>=l57W?w|1e
GoHp8eIcW~f0Eb#&gcJ)JX^|xUe15T$N!Z+{#0Kaj=0}b%WvpjE&lhW_WNmt&H1Gqj#x;9e+k9^*CurI*d?gH`_ptyzvt@vEh8!A
4!pH%J7eF8{J5LEi(+qy_1Muyo6?VooRvMRfzFi__3M)xM7bwLY>4~9c9i>K#JU+TtfAbq$oclHe+OC|WkP}fN(y~k?=4qv>HU5A
B0dXZC+_@by8c=&t>ERC*Z;~d=eXCn(r^KCm?e67MH<CFozwl3y9$La)4sOfDCawhEa@B9i_)))+DhiOy@}rcw!BvGwnhhkc}>4F
J&TVFpvi53s5xz3;<xq5w^M%sPkLjJ%(P!#_)VST=ssuu_a^zz@pzMR0`Bi!|5AE3#qSp!Xs3_P<@?igO+RgphDIR;zV48UES&o!
^!}^i2nt>C&wBgQ&N<&1uX7Te+ribpW8Eu)k}jy=(-TVkI&YR;d>>l-weK~;)0qMvVqDybaxWuyvHY4$&A%_7J7JSw;O>8>>#ya~
3SNGB{crq&pQGCC);$4oP@UgCm{Kpe2D^NvY4^~TcP+g^ksBx8?E6wm90&KiT=-)YH~iP-wSu=bI{3?L`sw!jGJpoxQrsX#xxa*?
x^9$c)L+0yl=|v8LHt+amSLzI{`aQe)42TOFc0+$7~)QeJLjI;o^c7E>-(qanjG<ygFGqmOPt9OeQ$xBw-)vszMk^^yM8B+=d^xK
NwPnV^MArQ9O^(xm$C7NBIUkvZs@kI(v<lur~B?x4zzU-Rk4(dH2c9pdhcZazb~J2%jb5r$sf@5w{mF(Zwq<-PyB+PAbn<Hpa3}}
uRSo5);?DFpXp3HuX=iTUWb<yxXEFoddm6=cW+F%Grr&LZ_8^1Z)<e4D3AQ)8a_YVO@r$@zLTcae<^F8?O(uE#S&NVgl)x-2Ib@X
2l?KceyMBwc?wvE<sM2Yv;Kqo+y69O({EOs!3RP9fn3=}RZ9QLN&G1E$o3ELpM0mahIVhDgTnKqlYc>HpQu0uCknjC^N{1Zzb~KT
8opw-#s3Fgt;wYoynie&f&4=JOU4u#R{?Su)S=7P|L~k??%w;$4&Ft8|LgL|uPfK1i^YFeE=N&QKkOEVBOGn5^%U7bJd>Pl3HTlm
$0gTio@<5+_ji@3qMWBL5-2g)7RMjg<&T;Habk1!jpB_&{Kg#DTaNFkC*Rrh2=3xMHGWESdZA&<-^U+sS+20^v1Kxp^(UdlBh~Mq
c^Fr3k*;4QocFWN*9wgfT*)ta_aVOS<Sn14C=Q3$d(MdW&k;Sp^8Lhv;J@<y#Dn0$N0Qp>G~*H4Hz9h&eG2`;yz-KZ6#CW9jO|I`
OW0tDcSmd&$E?-80OzBgQjCl`gZS#=DYXI4<GDTcm<HaroTyf71o6$6>h7!H^DQd9-e%x^sI!xo_E&`ck6PQb@qMqG9N*V32mD`U
9^?Cx_J-Ym3gc6x{0*nx2!285Z0{wE9J)qHP0s)K<iIOj>^-~spXKwD{$_rf<pcCL^V9TW=|}uD$<6PK5$sP<-Wj}aI-=tjUrqcH
J+OK~@LziPsTTw%dSLZ}{qt)dEqy@BZ7ENpFJ8_q$JLmg`ML`hdZ6@A<jhpy9QD(yYz*N(y#w+RDxWCwjJ?@#7{|js;?3F*=fGaC
$UTA9VY$=PC#ZQN{61BkPl8-~J~Ao7_uLhau6zOOY)3nF-p{l{?tt(+#<X*NG9I=oqugi9J@cwc1JzG1XW7U;uur96=3QGHCw9M2
M^|fz$2M<YgzjnLK7U^8itnEab<k)F>-@_H<VFre@ba0XGC@yMM7MdoMDWB|6ZbC+9(xPJ@NaM)&r3N&+I{i4p|3tXqQG}QjT}6g
B4@9!V(;)e{3Y42-4J)4=(;xx`(47H)Q^OHJl};5#bJG&%9=L__Qw^fuRm&u;6bzOU#lVd_Z_+_4)Ng!UQL~W*DYUN_Adj!{-Pht
585Mm&L_9Na88PJq`E1-hyBe8eG$fP;|9kEDMP%jS#6_j3~gTC*vst;ZTTg_XZQh{Uu{p}(WewVMSHe7;drMqk?opr{#U@LZ-?=^
^hw_p1w$de*SY%$jAzc&XR{&xIM%3(2tI#vbJ&MEIM-ubWMW@yJpVQA#rcf*eQ$n459&$3JF6e!dR`ZDBLm{vjculvdLnqCi+>&L
C(#<GI%70~m%g{DgLgw&p$R7t{KLwDd%#~Z;hX4ZZKnKMlYj|m{gl_IGHn^|hYJ$=xx%=k(L>H3;s9Mk=j42%`4?3aw&VNn`oy@d
hj^lc{Zoda_Qh3>kVtSs_@fm!r$RjXkNyW<<N2@D@j=gFy>+pV$_sc}eQXy<yC<da7H{_&n!TUg!x8T*F)ZxXAI7OyGt<vteI5JQ
cM0r+tUbK|Uth#En_JcMHMR>wYC6NbLheY%=l%%Z@K~q}{DZ?fOdEv91K#No1Ny+ZyJzfffnRQI>H^hL3Z41f25CDA++Vj~A>|%F
ZdJU`FnsT)^1;L7U|(6(JJ%rWH}bH1zZv=!;qIj+I3C&NUYBdIPvJ-EiL3Zr)k7CYHrgS+E?=IZ1aU~iJTE8Vdt~CasR@Dp`^_6V
VJ(6`J(d^+`#s*6PV2oH!Bcn7H7R50-r+FeEcj#H)|*VH`MI};eQ=`PbG1k*J%e@*#rUM;YqWI|n_E}9;r(-g9ED8w96gOLq4->`
apm6Wu<x$m(4@Iv5xk%GCTZA@C7&a1i|-2@v~aF0oSQnY)_LbAT<_cNQN{PZRhw$AgMM7fC$|)zA0}+-lLB_8g7T6u3zWWW#^OrY
CnbAd-|;GfS5@eT!~RW~G<|Puua-rh^n&vZ)l{Bc2K%(iVZi~UM{e?h$SbsY*Zx%tD=rI|2dsSEVSYJfK4e)qU<}$P##L{B)+q*k
e_6dxQBeHoSgVfS(E`3F*}0se-D?^*QS5vl3OyN06L+Kg7CE~O?}wbB@U!*GwDowsyX}t3d4kS!>zFn;mU3S@cSusZhie4n^9(c`
Kx@BFT1x33DfkXdm|3Pv;miM_=WIOhJUFE+mgcXp%o!+4i+9^oFsRRZgwJ>7>YPUc=+?-4>;8a3$EgUlew6hW?wYW^N5DRFb!a?!
@jsl8DxE7@hy7B!vwK}`HU0<oiFxd-q{U|`Tl99J-8XjnsbmhCZ*om`g>Rzy3A-ijEF6p5_1sspY5w}s>$B${rohWetPcr_zfuV-
i4<naFW~K~i^2BC1<$v;5uQ7T^}Qq!Jjy?F2W?!a*qbsG_lKrl_fJ7Tzr0)W2E2Y1Ds+A#o?nyiY<dJwcr6#O0i}1Z^a`ciYsWP*
*tBps1>SR6SOs2ZTYGp(J)D2`cJ9<hOsC~%i#`yqmgXuvK@zVo)W*kFBYH?a77v1xd@LSZFN)`z-9dQHA35Yk^V=m)6waot@7<T4
TTNR>^{hH1jN9el+Tsj24>~HM^fbO7(QLp_U6`*GEL^q#`#}di%K8HF(0QDL_Ooz$iG`zWuwL35c7pbK+ipn0cHBOdF7AT;Zu^9~
s+A%5P0h|vVSF(haC|^Ho_BbN^q2|fjK@9gyXN1M1IO7kuG6$XkPk~g;)ncL`Vl`(b{f!+_#wZklI!PwWX!E2y{qq{`>LDxBK#6P
uzJCE>@PjAdO>ia2UaiGuFiiGwt<w}Ql3O#+%gewZ?wOh`{ZWHCOi*%y?S+TW*q0vG8_>K^ON}#tjsCv(%fkY)de`NO|4hzMK}k<
>7LhV9ItVsXN7MA!hcaC*BQ?F=r-<MycnKW-rbT4>sU)_H#~&(cVm_HgK6VbV4EwWDCebd0(8Hgd5y>MCE~RZ*ZW-2waavDhpo?1
fc>98dh9Gl_atzqcz3*w?<tN5-&O$gX3d9^PVaF4SsL*L?rj~U^vGcgg2%>(J%;<Oc7&Jr0DIS>USCF!Lg#+Jv%<7}@^-;Bd9-uL
oFaeR!0Syt?H5VF{P*2;o*HhCLl4_kz&X7&&vp#lh~U~H_U&N*d0}i16KqdSSm<ANAJM<%fnGKAM;B`4Cl1Er^3<vdXy+!kBZsA8
KgpCC8gRaLWu@v?IRuZHS)Ulm)bq%Yxk12>eYeTmDE=#s(Hog(wD>;#(o8Ly-KXU~xie*7K6k*hJPW+8b>r>@7uYXuqhPfguWv8@
I>#H%ReUCFdkxR8)t6e$g?${~4<+Q_`Ng2(lL;f4_RCWb{D#i2<sJN%$F0EaF)Nt^=LdFL^tn$@1aB1EtpoegI}Ts(5rFHtqvI7A
XFAOOG77iT^6;6<V7{n$W66GezU-GN2N%J-ysvPC&O@erj>Yjr<e%i0+_=|Uj3SrGd6lcR1=uaCUiOrvolCrSN8pVK*uPgFeW)IN
cfK1K^hto7U^6OjqL+a0kG$INSxkZZ?V2Uqi9*lgz$@HF1X}VqRf%%XEqBYDBa^pcf3n%-HF^T*81bZY1jWz7o#_#yH$p(ZD`)pk
psg?MH(J$k8wKBs<+A(RQ22V!YcLQ(pwVG--Du}K4%B*@Nh{AJCqNJ1<1y&sss4i2KbB0nmP^|YZ6;UH&yV7F+w1Oo58?qkDv#M~
^B=CO)X6MV#`lN*(3kqHzvh?QwUxsU52C<b-(6m;)e>G`qp>y&-8aq4lu}oiMM2#@N_#opA6h$nQd$Q}IW;q<8#_|qRYPYiJS%`t
r4?bH)0z5k{xfeTI`@@(>GOwu_<s5OKZXxcL-4Ns;wvfVy>i>_QmDcH8To5+_OOr4W8vLZxc;uzo8UeX;V0kO^q79J3E8nIy~32W
wzRlQhl4G*MZxb#r$t>bJ?);=y?}GIa`cyu--G+{u!vYV2coWxZ8;hTxjNNH_AbNz)nEBoJlL=JD<6vo;gvW!)~*5J8Pq{k=n#cY
gCQr^(#{v}{p^h8V~U)0ECO%i_#MgM9rbWdO6h^@Ie5R7e8uLSFuv5E@_CNq;AJLCZ-VnNN?+_bg8M!7d&45IU)|wt+eA38cxSd)
8*JCTjJf&}#*blsQpa8(c!fv59Pk5{xn@7ac1U57dY=L~Ms<-myPxr2kpq-B{Nl5(e;^;0e#8&?vGgN;n&zEAKj8<Zm(BJcI*d`b
-*ktL$Pd!QSCc*VOAoAG5S-|N)eBDlOAoAGaQ&BgP$xsmZ7ENpFP<~+a~)c@=V>OYpQXj|8ai0ocNNed)YuGM+M6Qh+r~o^@I1v@
baZEY4$#gG87V^q;9cOxky|g|`zqJCTu%zz<^9>HPZWA?jR`KrcJ-L0W{s;T{7$)b?TS3gmo@utp&)-k$IU^5$5Zeq=Xiz-vLE`I
eKe=-<JNgUE@UGG-+Z}-M}`!>>f1UW!2O%tsL6e4=Sy|e<Wl{-z4vGYqVuvEjHFVp_Ypw1-!SgNcnTeh2I|kB*)q9!@CYAIn5Xqg
9o5t5KlESi+HwJ(8_j)tbj0=|0pstCcgG4S>w26`n$kZg_s&(;J=rw?#nFkMb=O#$L&+~Lxy2<3_w!GZj4LSRSKjfzNAvquRTy0p
bgpvu4{jceT`SZ>$l3|nW8BwEoIX+Fy<3AfeQ*0Ad>~Ce&WaU|_&hWFGn?lK`p*CREj{Juq1DNNR{yV=%MCn8q36ceAL>|M12%-1
QRdHFp+{fUP7BD#|NA36|H7|8=h&An|3Sr9I{UtT_<z@~I?vF$al?u8-~awA`TVK}x$BequblK>^9A$Yz^Su?{#jo<oBE~xo8f%i
<c$fF_}}^AOumoHj@*ZPx=xC38aIhNA+9fIz!L4|_ZI1V0*v5XfZx+m(zEIK(}O>%!?K%j&qYY!73XO3WZ)k}rrYL%9dydTa42~)
@R!2d7sI_*N3Wgj3HP#b{PK4|{+u(0UEsc}3rEHMV12k)TO<<vIkA_v-h=b#9%cu)!F_FMZ$E0;ko+Vc!o%h#`4Ap9Kgj>w5LF|B
2j%0#*OZSR-`(zqYvDekP3s?N!M%mgJ1ZCGBDx6w{Bj}u^UEd8Z*-&{!kf84dV)_gzfJNY^5K^okq^Jz2%cZ`aZWgDp06VO^UIT>
hhOEi&;u!l(97Z{@<8SAmER;Eeti+S^XrSqoyCLjlJW>&{QCG!zm$4O^uk{+iC$QJpmO>3!mlq<uYS`P(=KH<RE-C}aToDJ_xF=`
@Q1javsyx)44rwKecD6Z!e(*b)v)dzD<$(C&INbsF0BveLz{$lPQF0kDBZ8`98rg5hcBXZH)o$(l1-jq&+Eoc1%AKf_YHVUp0GYz
aoq^)y+!3FV!%i4&WSJJe8hWSo;-zn8SaI=O=a&rcy@O;oReG<AhQzeKA&aox1k?Mm{heJ=BEM1UgNcZpSv+L;a;#LGo2!cGxKs;
76)-+wS5;&g8Pe7?$*v+1ncsdqrM!1IJN}`hJA!{`ZBU^!8m$$=f&%APV~u<5B9@(f%&~8@54OMR7)+5rEA==ArL20tGoUx+^2P}
LYOOr%4g{zbfEHCdI%k`K62$u2%Mk1&(g93$SYyDnqn!Ui<JYC3y}va2O<|D55OC>!+93M`?d2WY2jvmo8-mvN%%(mvV0Q05x)e_
FZwv@pN*m(5&nrhkQ{>bzRAM=3E4?6RG>b(cltaP?DnfMyTV}In3r648t$ch(nohO(6!k=Z44Lux(_`k!}&Z@uD#j^^~JQ0=y#Y0
@wk)PLtIpt?g}YJ&)oF40bDzRpOlBnVeymlP&q6ff|uYU<sv#r`CWSc;0`3^L7YmmLJu|a1bZy=Of}qJQ2y4;;Wl}~d~Hw3Nw|-;
v}D11h=Z#Oc>DzBr3Sqk&O9UU<U4{VN%+nfLY_cp)lsnp4B5geyWYZjNKfy55u3<6#A!uj-IgFv*k5LGw;b$*NpB42v-e<5E_8=`
>77@9cAf@tov-?~2`6xr?$>vYO3vM*TTr^_sfwz7$P?lt<~24z`>P(D>ReBrF#o+2XAk~xoq!YRaGrKilKc?pUm}lhn-Bg{_YrB~
z-OB*r8^+Mx=-VL!4H0zx7C?FXT9d}a@c<|P3rM+XrHe_oVURFZ#*IG&EQwsv&>cq&MmK6FWe&t{1!vK#zVZ{8TE@-KyHtF3=@NU
BI3Ow(;eCQ_{(MB-+0tuZhrvk_3FZW@c$26_2!2qq)XJYg8oqa%!N3nK5}nL8R&OM<+Jo4I@t0FJ%kSM6G&#6!9ApRH^^DRdEf8k
53ZSu=wju7<U-`Z%7Ms*$OE222?ORLyww#$>b^Jg+axcRPr^6im*tc2jrb*aSo&c67-7l!0a*T<<<TUEi(aK^u>VG={=Fl_vp&>~
Tm$pGCHg1CVO^}v#?ZqMubk-@RtR#LG}87UoSXV>T*zhMXNdSKb67tayZh2$IFGH$PWvp(N9CgW)xf=Tp2Gw8r4jt3JX8*gpOi<+
L3mia1Rp6E(ZQAv<NKm&IA{20dF;B`%Lpa%1pl*>WFV}kHM&_lRg)*+owm>XE_=R4#8#;9RfB!TLtKNb@A)S;$vgRu;APcQXTBm&
@FQ&P(S18pZ8~qfxCO>X-Jz9w(deCj9w#Pbc4t4uPQSbI`^~j5&pVvb|3mBFIl?y`1D=y~U}t=~?RSwp1=#r$U$3sG`Q3Bc%7#EZ
^o}E&PQ$&lb&0#pus_lvB)OLAw=lmq0nTs#n5sM+_UCMPHO{>Uj>o82wq-1wS8v>VD8zeQeK@)R;y^#_bx<e~6c1C8ZBN_x>Q=n2
=6h>&kn#~d<TqdGVF--ZE{|^eqPWtZbhRcABnMV5IR0m<scRa++mhd(@*;c^zW<hACg1T3MGZp*$l-i<!*O8$wi}*Z;UQrDm;R#h
`+5p|OqR7IrG9cWyZ7#s#FTR|KEAg(!cWTkt8$w0wOT&!i0>X}R386NRy^kC^=EFb@%QkPtS60m9m>vcJNN$Z+c|CUj=#4y|2^$)
$k<;zi`kw%AWmPhotGwqhZ`3t786U}A+F)>ba7P#w~8IV49?dM`(7C=OrEgL_OAC}=pUcPpA3M0zSqvwIOyk3j9(@P@j*Xgb2`HM
-?6e|$qFPL`Hs@F>7bt}+Z8v4q=)g#TSFbj$1HDS@qy$Cc8%uI3^=c_JY<H%V)A6*dn+Dt;e7idP8T)s|5{zTCk*{$M(mz$=OEpz
GGVZT23hr44DrL?+l1@Dxx0BOUW-S-d0*=v^h_uDNj`*!%}??nJZyewj|MwaD+nI2lP6ez1Uoc2L_ZPsy%b8z-G;c?Rp-Y1fctm8
o(UF%c%U+uwuaEI=dH8p4f98*C7-H69yMzgL7Xi&>{8AHurEJJ9%_VnQ_oos=fXXXA9MW^;GUnVMwNAJ{LjkmgP=Xu$<_yey;D){
Y6<g@URKvM*!zq|+sj`EI=WPreuMR5vF`WbKJQvNYX>+d|B22%U8p}>rxe++_qzr<2g7~!FJD_+2K(8hL{_^ElxLA|0p~bYZ@a6_
o_D-mAxj+YgOThl4)-#pEl^Ba193uHqtzUc99aH|Jdhk%{)s%099aH|JYYQRw<-wc5kGczcIpE3bqbcMLh@nxK=iZx5Izw7EI)(~
L_f<<GhWVs0lxCb8yg$ad+7v?A^Z`(h(3rOkX~4Q5IrEhu=*f+KzbqkR9$P6;@w>CPdzou^QXQTa(m6N>UN%ue_55@9p<^N)(LQ~
eQ^)tDj2WdSj_c?dHQ+9xt(BNiQ+MLThQ-YAG6)6FurQb-U7Ocq+hKO1A8QA)F)W?=%BSA8s?b?{Z;n>ed3N=*>&2(@849xd@|H!
ur{>ABb&R~Lp+7N-Arp32Zg+S(%^ohO7+gyV7_hJNy!M#J?Pd;YTXVPX9_=lf_Yf3t85mGuePs>uYp~_8=W!@;=hHoo(93VykUOK
NSMDzglKLDyG=c6lq0m~FIr>YEr)nEtp_8aJ{b>r-xcl=uPX0x4(2^Mt1n#ve~az9uwhW2?#XP8hI*JXBTpRS(nm?{iiQ1m#epgf
u&&q;JLd(=e+~Dkb_ahzX@@`yn0MB^Jre-?@3!sAI|lWAUPIAIxZmW{5TkFvcc$YKRq&Ip*y3=Sy+141r5oJ)(UA7Y2khXP)Amk;
_O*T3$nS8^eXZ$A^}TS7`#$YNm<JVKk*$LLnz99JJsMbl2PX#Rzud;Bh0uTM&XH{o_c1r_cbzf-@^5zuhWVZH<!S7FHo~cUC18G3
qW41!&XFH&akU%F@1A94jez@TmKka<1id-UP+1H1`;T$v=U`rc`)d0%*r#P0taA<G*(zcZvYde*?ZwbdG-ipX?1y<ksknL~oCE*L
qul)&qn<<aR9{28IdD;_0^;4JtDWA!{Nvq+?A6e(=<%wKz`nhT3xm6YefsU9EEnS1H01Anf%~V@SG+O-I#y2WbrbARHO?LfICr>u
^Y${R4;4cUCSHO2L}d3XLVTv;ErUt0uRgS<XCKhlX|Wyb{TV{p)sAqk^n@*S*>I0k=!xT{tUcngt1HNpmyvD+_H=31qg^mxmR*!o
5A#zs-n2o?e7(Wc_iR__ceUP1$S~tO&$9RHRbV$4eOj9h^O~==t6#!`NxPMwy;%EV&&*QjXL-{;n8LiWgXiV<(5~wf@<xCiU2hty
3-wmIjc<2o7ZuL63j5jhqs%7|-zJy1cLVrED*Mh^1NM0Shu~ch=dNz_cnHjY?L;<ZLj3R$&FCGy;e3D96;hPA5AO0yMz_CF?1??w
NA+deA6Hn~#fElHo5#!05E!32@7a4A<h0Lh_$rtOzOWl+1Ae(v+Y-(Rx_@C-)zOrd6ugOzrETEcsO<)qZo|5)bX4Ord@hfZ@2bcQ
T0Z@|lVH5aupQnN_EC-t+P*;-eNUOT{R7jkxXa#(gur-{aD4R=xR2vafXspd0d#7aUG7NP-@u)*r(QFKLdWN6Gg6?R-a2$^E%Xl!
ib8X6ywBos$84U$K2*1xW%wMRlLy9_j-cTC&~<-b@Ef*u9ri<(d8$?y%j5VA?vA(mFrQVb{H(tK$NwxUGK4sRkzFPR1E0k|cG$sq
ayQ>*eU$)yjXNxgy-uN{q}yp7%K00-)oTrALj0}kHlGu)zpt~_sqxzc*tJFVp_;Vw2OUFpDY{Xz^h`Xy71lv)#!L$Y|CPk<_oYxD
m+s4`6?9JA+o3iiQ)u7BTnzWNOy96wyZ278$MW-5mX<Soi4MH<y*DMh=%r2R(2jXw9z&s?ikut!V?16DPEQR1KNRoA;gL8FwJ}H{
!;|%c$m$Ea@3rUWcWrsFf6$k=u$=YR@jAnK9Km|Y8FJ*EwI4>m*?{2fs<;_2PWY8dX{3@T15f{ub_K?jf;Uq;K|AkUdv*u(FDJYz
`oKM6;sf)?z|*GJ&f0M#9s16uC+Wbh*yyltEJ+Xc{1k6*@Z)_FZ`kNVp5R}(rqsyBzopzhiJ!JVY84@UX4h9qu)eL?+1(Jvx%UIb
&V!x&L1y1jIKNm=KP7-&M}KrV7wYfF`#lCR;{$htxRrzs$xrejJZyfF58?ThpVOr-DsLXa1MRz$?{cu~zDK=z2L7ameQngh4>V}o
VRevG@r<saa8A2K?$IQ$`}8t9et|gLWvQ!zz+OnN-Ke1e@z3tzh9Kv<3QsGDOKKbZFb~eD&O3SjHhbUEQi+{lC&;~CI~MG`h5}a=
h{vy&p1Ka^*U~2YbYT8d9eBwZ{D2j&rWQgwQd>L83g!ic$^p(`Uropm_JDouvF)_F!hEMXR(B!Xcjc2--vRhp(7ALE_{AG)6C-_L
9KC(8H^eD-{hSmI<8pqdJ7wU9$><&f{fTg)a-Tj?NDeIjL>@#AgnuLtA_ta#A`ggHeH9iB{-wrSK2p$+^mbIZ_6W&`<pa^r@<aGQ
^t1dBJ`nwcpI>-6y|x>7VCs8qqCt*W1L2SGMf8F6!0LtQgXjV2h1Cbq1JVo25A>^DcXpf8T<%XjHOup-z8HS%Hr@_^dZ2ac(J@ij
zp($a2PJNY>wICHJ@q{0jcsedzZ~d4X7qH*clU`scSC!xn;%pQ@nfr18cRTbMY=Wbpxz$Oj(#*&P<)l4R3PnMrQ*j53ecX$RC&H)
_aD{`)WrU?ISKCT6Dj##@2ndK^QOw$M}r_9NJm8W6y9%DtbO-5toxXqSoZM>)Ptn`<}gor`+2g;GXZq=E}dT1pCUK2Gb?0hc1y0`
=V{<iQu5sXO_`OCm?2IlKdNZUMh0&GEiB6h$AuNg96CY4S6!H4(vgkBGPw!kR(pMC5qu6qMW9PO>~9p0eR5X^_xCAAB48hC4m-UR
?A?gAhP&r6)$L1-(A*CK_&uOE`oc2`9pRxKLX`c3;#<b)*-3%lblZVlFz-m}mT}Wm0DiGO!i#8eW+$BAc+=vIrzy@$hyCnRMjsmp
^8sDWi1G)_d+#&v-rp23{_eUQB=1Z4B%fd6PpLmuyV`a#k%eK>dE+2vek2xZG-f94o)(F*-)&(&E#w+M5A5Iin+Kjxz;ahzbqLm3
8WPKvj70E;&a!H7pIv3RxXVWY^67Q)S%4qJmlfHGqWwhNojoegQO@;h4c_$oD&2TUlOiAA+)*lcf8^xs09$7P-}!&PrKkLyrAsf<
?uXphuU`2Hg`N~$F&i8osw!UDRhYuBOU@$iMgjTwe}9Ar;rn)eO9H+}tijAAk8)pDqf=n-WypWZZQs4Th$ny!(c&4>G(S0a`WN*>
g6J<#k^}prN;Tai<lm26>ag?UQ@3`l@lWCV59QH<O;$et6(5Y*D7UY0lU8ed{ag9~|EP<u(&2y77lY<ek)#6b>l&gKIx)57`|ofV
CpuIp!2MAELfL^&$P@fhmDT(F5&XAw(4W4uYo|&{_gi|D?zi;dzY<YP27I5pN*%HwPv~cdOwE9CjCXq0vE}GFnlq}NUC(rhvWD}C
Mlamw4SvWHn=5z0Z~U!dsUF<tq4&MZIN(?6(1vT^7y9hyoMQ)e$dM?qERvt(LwHDjHXp&$oS!3OyzY4qf(PZ}$4Bz<<5P<;&4+r}
-X^pg_<^~{zpI5Kx(NTj$p!KMn_OUguD|g$h2Vv8LB?%VDx#Oji^%6Uxgq)R%Z<fD=!1KA_wEVQB>eNslcEPw4!<5qIfPz<pOptH
=eP2aeE9W6%Hh`+DTl~|;QfWK>B+B;-}FnVm#khW^^(;K(g&fRUoXGui^!2*UrhN?gCD&Cf0l9gw)xx9dzWEO+11TYZa~{Mr@(L0
hPS#A{GqA)0%O6?=y^(M4V)|Be&%}Y5&}o*$akslm3^g9x<JJ{V{W2nRZiY%@Z;CquerI2Jel;%W?N^2oz`w=WnZ{gw`!HSImD@D
)M&EH(F3NJW<#8o*vhrD;ry2R>dOP*96Dnc5wrDRr(U^v4(!Fz1MZ&-gL&%#B~Mr{&Nn;s3g%ryiu;{|b?ExVFBic%SjEFTKR65X
{b$ccfnPOZ#w06K*oReB@EqoeqfcGSfpwlV<J{L!AH~0<*n|I2Z(eN&pgYUU`8~uT79ELO6Ab4y#~cl@K;^Ua5IRu#EIot{@Dp1d
-<H6<YpzRd+aKopAxn3bAi7vNAh{5EuyP=BA@TrwExEII5W?GF`);jzGrvvpV)-O|6MhMwh;PC#!NbxAc3<cyBPqf^kq45)8q3(r
urEM<#)cQL&K6#8l?wH-Uv~M7+wA?L*DgXmc<)%k+J!yshsm<%{W!#mo?(icw)r^gx9=9LngDh*uQbjF@>N{5laXOw*A|a@J(l1n
<&km-epDVQhs8ti5`3iGW;&Y6mzPlyS0d$szealE`fcP1^WOlQuk3y_yRlCq&{O{Tr`0fCRc*8TcofJPda?@QyE-Tst0a?m@*Tm8
mUKLRmONp;bM>B19E_`GqelRJiVGSJ#iMur;XZ!e5-DHWegLnv1rW#P@?gutn*zRz_0dxcA?YBFr$_yB7xENfC(Jw&cD0m(H+#ph
sW9)=l3Ljn{OS!)%Rk`#?jy2>x{RmfE8IEx6v*et#ev$8-cV(4vwg#!Cl<(sefLRjg_qbkv@-2O0k96j)2_KHfKENt?N2HDJ9t5g
!<Xc?Mh7V$(bK#iXs=Kt!`3IADm4^G@RP3A<bmYC$_4wGPY2}=A$VKz`%_+oPr~=#^UIm;{$j`f>+R~JqNt+yegc9mVh1Hmk-#ER
RuB*p1&>0TM?#2A5kXMe{6G|m5K)v(1^fs_Ej=lcNth&t5}d-6JSrj}9PlF{Nx*~yCq))k1a@ie;9K4fZwKgT^Us`_dH3FTe|P46
+;`s{6$=jUWfjWw;Ja@233|>leynvf{5go={~cdiYL`YRpJG-b-%81m`>ty@!}!zkhA#*4(<y(o(_EDgl1G|9TNXP5J=Zy9w+K6H
{1wq3RY7~HvXFD|d|~u8dd?QVq1Ysc{~Gw(XUqjZf!&uAt$(1dzY;HN3_;h>4jjDLnu+d1`;fZk1jNby>DiQLiq2H|9s9P_fM4x?
Lb)fz$8k^lF9!N7z4}Ga9tsq5K7e*^rC-{_t*9LKoGy>bK|48N<MA?79{lg4gJ(fM)M_1*wHlqN`}W+p3$U&z$Tyxc9y`AucGUfM
=ysmf`a#@<*i2co48{jxsV$J#w(j>OUSQYh3zG6^oOYal1I7~#-dULthvpf)pnf@`M|2n;L{HNpKK=9@3%*TM4&nprn0#+{_^)J>
X~&aVI?kia3*zjiuK&<85xyhoDgpRQ1R0NJfM5KrTG0%uA5(|BwLF7${iZ7(2O!?YBju0>#J?*S+HQn?K(IV!H~1}E7o2_!{iWVH
12gcuz8*hr3)GM6YuXF_N%vppav%=Q#7CG-k5jI$b%cJh<DDhmu&yxKB~&j3+V_;t>tH?gOnlrmm}f3tdb$Dp{CaZ!QlKk;z}o|U
8J8=Tk6=8?n>4!w_M==_eeGKq2RRF4)1m#aDD6yxID{uvcaKs12><W65bseK4z&IV4}=5KAH(AX4t@F~JV3Ag;lIJYaNfh4<}kjv
*QR(k8^edz1JxhXht>ntAJd1{1Jxht)6bV<Y-8+7&HH*vuDaD2ApMYD$R3y-XuDwcpzVO{g6x6pfb4?l)7h+Ul=jQ*vr|8wefFZ*
9u8C`ga3J+<CI8C$Va^~V^kHP|NZ2~Nv(XE8h>s;>K>32xyVkui157V=)=3<pVo8AnF4;MCEI3Hg1#m1zm^B<8rkwh^$wPHCb-S4
Jchuxz41f??9Z@zC^LaLEPeg>Gx)yVIl_}+?F4>8`>%G={@Y0xnxJ2E8GSJEd%Rto6A?gtZ#>b2J4*O&w^zA_Lj3RPxQ603wm8r3
4k_WkTD;?aH|DjI)*T%x>HkoQw(0){e&)s~`B;3Pz2NYe3hKL1UmfGN6Z<bJ_g-P{Skiv>jyVN>FptvDA72LgjrztnZZsaR7hS#%
@|YW&*4B)}?zf54+@SrlRp(lR|LS0|(j4Y->*i;jb7Ilg-&OGgA-@1eT=Be-uy0v-Yp2C}m{&%P^oxf5vPK(ZQ;b>q#p<m`Wd#3~
+BzWN8w*1D2E{nYE6rOq+WrWPPp0R&2g3Yw%}L%Kw*Q0|ZQ0m#gcOhZ@aqOb|Jzk@KQaO0K+U`=qrxe@vgOG(83cOOUb`zWKjOBm
uY-JX{IsMo2e9Xz_b(rYb!mROy;>_jWBLja9XEGsL_!@4{#IWWFNXaS_b;xIVDAlgf=5^MJB067$Nm0&x|dpKR}=IolM1Kd2{L>p
8-^ybJZBzS<q3yPwQmq1uRF)pA*GzO@7Bmc_8Fd6;q6k-U5143PPxlMSja-hJci0g6L*}LzXs1!QGLoFV(-9ms-A{Tp;#Vq-kIwu
&D|{Z5N!GRHPSrhc}a5Pk1TYPrTNn#9=2qwrAy(<_dgr&_dgXfNtgbl?{{c;48WVl=T+&^+xyfYG{EbTF1=osJ>dBte?R39W-rJq
eq{3qIzGO>v%G!awf23ON6qzcfOXO8f?uqDLT9R2kaIxr2JAkwoVtG6ui1oh%<^<OW_iG&GQ<)3!FFCnZY4UyxZ}v#nRMO=Rd|3a
cD9|ma(61kOFq8k0(hHW+$9EoMbk;iGdR~>ni>lBeU~RW2<3SZncE<4MEQM5H#M*0XG9-2U5n@u9mWUI({zYWKRqW@a`%lo#0R5e
@<Vh?eulX%`>s&$>xkB8@4>jWNWT4!8mkx5UkevZe=S_#eVAqB?$pn>S9Rkb+Xq;E5nc!%E!;4Cv~a`tyr>^X6sGvg9O=)*lVArV
hiL~S2i2G6kMKZp2Flmq!?YKY!?YJI2l2u9zL2NUOUoWi`x4$u+Af6mlC}%72PT(k7pA>v9GUil|FebE7*xUdD(F*14!S1vzhP7L
lX6M(f0OjH@c(*Wudbq4UC&`Y``o0;5|x8ErR>ZzC(xOtosrz$XJJEXpEjjPAkKN@cO5a1mr9VB-iGHTwQ;VB=^@Z5_BQfh-qB&X
KM(qKv-Y|ot-RU1*n$z1T?&tuje&Sz^|5=dfM?xWpM@;#KF8j_Ig*fHNZ6VX9AT%c9!Ne`A9Re|WZJTj8b;Nu{TR<b)K@PSJP-~D
7tQ$j&>!o*Kzs-4+lLp@6X`vCeL2gU0+ppKIEaje3W%>#ssk^5!qWd#PB3pK#1nL7Hi%3}@uT^vqLuNKoci3yyKiCqX?eq!gZSx`
KXZPpw>OeUir+YUIS<C!eCH=&*Riw49?eQ0@E7&w?>vnAPw8v)oXvmb7}^N=>$rE~12BIc*C_4n4TO9?y6$TZ_k2ajG19z5cu_JB
yXEPy*Wa4uIrGpePr|7}I-B&LavRxt!DT{yo{Y1V;&{&-yG)Ws820$Ngg14v&@qo8@xl1r+#I;08TTX1^S$(7V7VTt+Uh(uE*E^L
?{wCXZHy;#zg<9(*V*$~Y%*Ist=dq$g5Gat`{tpSKYlif`Z!W1)}=qmuQD_|2H;KO^Q!cqnpvwPiBFd<y<V0*U_4qQzSl9By{PXp
`NC3L%<say9_)VqI?uV_%=1HlV5sH(Yk5t4N-_88O#&{3-GS1XgOiJr;$#sghEK=NXSn>R*O0qiHPUe~euMMrZO<t%SUebB|6R}j
2hV|ckmbB8J^n9y4Aox$0s<oiiU
""", "ff524b5ab5c7bb3e41417679b75ace614e0d58a105bc0a2e53f7f542ed851cfa")
REF = unpack_data("""
c-rk*`9Ia&_ubb;io(6FSyCY)LzyY_&_ISLbB3anWJ)3pQm8a*G^Ej^q?CjRJv2yzM}subOdh3?^j)XV=dbv_K7LuRd++;w&OUpu
we~(mL>Yrq^tFiSX6=!rG$M}LxVnmGzzmaz=N15mj=PU*A`(hF8E<idh|BLj>8TE^2)bIcm`Hd<YWto%A`z>~a2a_b(Q&F3Zyyki
kc$v92_h0xchYE?NHo%IS%BGiqEUH!J+x*LNvP@lGR!9${j_q5BacY((TTHa!bCjYEu-79L^5d_bELNt$?>A*|2u+6p?u9jmr+E@
o?BmXvCi1XOWnp46RFu~>UEqUnvi9<HuNBo`t_B`ye&kNgiG&l&L-0K3_K)jK%{e_E_7N4k)BeF^LQU3gT?*|H6MtkhMj+sGMZ>w
>-dvj-H43B%%(i+$LGGolkOkK?@>XI#@FNd(emFyWQnGjbouVady}Jo<gC;q(lS;UKE0Mm^WE8X$(Mm;Gj7d(gZ<;b2kei*@6R9h
E*!w~DYM$mx)I02qt!;YiFA+W9`3~Vx(}W@)?yvqO|J)c_Tl&8g&xuCfT;@OdanYFd~{R31I-$_lcoZ*k9)s-hvz4h_d2}*_EqgW
i#$wuR@dwK9_Q;)D{*{6q~CK{dneX6_<CaAnVUEVH^fl57Uz<`Q6TaX=QLVX5t2$|>?j%2j`N#Ls4I2BIZO%_&MZv<o=iR(dIRWk
`?QY^p1YBD+^+_>&GhZwZ@__}GxiZgre^i29}%y4$l1<F)YHo8wDxS&%lddudgpv1d!y!iYYK>*ip^AyTql}Yc|vL9Yoa;wuNR%P
By!#Q`QW1xA~&h6X=NJt{Lcd`CDhB+MOkn~3C}&8b@Sz9;GH)LtCH}&_28H1IH#Mm+=CwEd+u1bH;*cb+yf-M>rh{hPKhsHb`g19
O?4isCi0P=+m<(uXu-SZ2SRQU1t{DZ)m};z9HY`Dg7-r6w_OtYi)hgtk03ShCPKaF*bzJz@#Wg&BE%6<_RptFzljznPBh;E{)fk{
P%q0R3V9RnIsxYh=I=SNy$kEwA1o?@PJC}KKD@PzX#P;hrIe$<5ocF;N+OQIfVoFd_xTsP2dm={&%d7>#@#3KTYP3(H2CG;Q#r87
ohUF}F5(;V8ob!S=+PwX^WsiPaVO%_8`KwRAX?(uzx`Gb(ek&I<FsZF#fFFs&YVk>I3gtd6!?(jwBX}B=s2lMC`@-RP;^$XuN8i`
`{o_{i6}lnEM6b_i`&?2_Y!%GR~Z~r48AAEZEUPUeUi0G=h))&+Sn)Gy-kTW#80kTK8I-2o-4;{1Bo`5evO;>mMD``|4|)$%zWWB
UilYM)<*w;uQ|XD_kB+gSJttHodeKsX3nv(e}M;^!?Qk*d`y%so2qme&!<(*_0bQ-ep#IkEyobY%~+4ZpG48kXEz6`5=FL6y;g~H
hM7pDWg^c(hW3dQlaVjc>?zw&XP>^PzI&UAycO>*>j0nU<>quf27kS0bq)CS;P?0I8kT@RzC5Av@z}>dcEgxp)G=tJQ{I&<<aPRn
_(loj^`mNX7xcG$Qi+bq0isnmukU<^^JehoB)>sDa@{X^Rc#_F7F{K=1;1Bo_OE=0y57qD&;(gg`{n~DlQM`pE{eU@hyOe&`1+}M
J<)^maJ`08M9oeE+3{nEt}J>tuvdYoWPanL@`XeNA{nODhl%#B+jAz$mni3rsl#35FMD0Vle|krTPAxt>oy}_m#$RkOB1bg&bTs!
b0w!(oQ{z~{Z^&huC*bGs(Zqb3<ocHKfFxfUx5?S^tSvBo~2&%P5A*Ggm)U9S`K|woe=SbZ_E`fJkf;wxu!KYOGEdw0|i>^!5bIZ
iBala&}+WvGh>{4M*M|_BO9S>-=4ZQ>}M=m>+A#_8g}|=OT*XnpLI@)1F!X}V%9$c-}J;Tt=Bez4=vV>J-r{kbm+hjPt;py+xPZ<
@O`qGtxF2>s+D(me<I@2Z2o>n1iVmhI6Ub+d~ZVGdiiu~_<72~;UIk?)i|qN?a-e}(WlHG(515WN>4HPnv%SsM($T4#l)EIVe~CU
2L-+L=D?WrF%r9hT{Bu<As<R>EQf88XJys=g^j3}a(VfD{cTuJXQ=8P>aLQcbY%+oqq1X_xFL9=vZ8Ib0r;#UE8kELJu0WCY^_0E
l$sZ>e(aBRKZ$SmNBtD}(N(Hk^dp<6-xhr#lHdBJ&dC)hWby6PUG%G?F+*z?0b^Ch{@4zTc}1cjz`Ts8Y~)w&yWbpFT|B??jpQNZ
MS&75BcV5i9Y(FsPGfzANspGpuM~GGiHAVfir+8YIs)D*Iqs@|90gpKvDpefq%=S3_vj%OS4eRg{6f*-m29aK))~LJJ|F!;?#-z1
_zOg`=WnJh!e_x%uFM?xw?O~F%H!}|fn3%v6Vyi#ej)11An>P#-y-lwwxq?eFdFX%R|bzof0yS>Dbq#0<g>=9XkZ>t5DHv$AN5dJ
TJ3ZR{8VUq@?g(r>@T<f-*qf*&x;LC0l-x%CV}9+VruGZ7t~QPP{MYI<xf0&V>NiBux8`O)#&%~f88(q+{yCx^0t*4_D`6U<%WC-
Z2Wl>dNBt~O!7PbFA?AP_Mtn$m=D%H+z^kt@o2}BaP(*CBL0cljX=Lq1#uogdCNnM@DZuDB91)#M{2itbUpYYHUD~G5%eiFnSZej
^^=k=t*C+SrKFB!UqoM*(!BpA0`E(C&I%p`pQN_dhQ3-2ygyJ8g7u^|8sie7SLsZJD>c*E{>?2Jm`8XStK^ly6TUP*(j4pXGnAh-
A)ovf*S*^+8OA2AgCFo$pIvMRe)0Zklbvsib-sBiFkMRx<{M{2mr^3hv-J><q<+ndG~k$R>-1e5fD_~TIq8^_`ZkVKfnSe))2Lfz
gztrU%YU{4E$!BKKrdsqd}%w0bB%eszTXu5ko4-`?84S-(a$Uw!}{|K`gy3IRF6gd_7&KFkK^H87ZH!!Pgfr5&6gjwwvOew+a@a)
{w{M|rgzgm)WPM!3@!9gL4^tLEOaDzY}cGw0nA$#@!Af^ZP_dff0W_7D$Hhid2?K|4ReEZp^EB3ZR{5&QkaA1Bwct)6{y>ourt0(
QSZ@p)nQrS#puw@qk{1KXeR~jQ1&_OPOBYsJi1JwAQF9a%mkg8y~Du2R<}7MU>&=Q$K26JC7(yqb@VH#HA`)$bFiOG$~UVP;K^4N
2k{)wD)#7ioR{}dMl=NdgP*d%yLu(!oP23;4)`V0-kj_K{}V**xAH`P6x>Y?MLQ<J=aMk1=fFENtR)1%m6!80p$nP8bMgg<M`r80
c>gw_^F>=L%sDdCm-s8Y09PCv_5Kd<-bJNTkMN%R)CWAwLxLyU)|P~U*GtvDN<&9-!WPTj(0}Ag|60s+DW52veg^)d;90ofEBch8
vDmvG;FXea(9fUfe@glLdvxHdO1+Dkq|j%S?uj1hVK_a{BXAa;H>8SML#$J?fB6UIJEQa;okJc34o{aXMc(-Ne}~q9Z#+v|(-rU+
X-(0&?KqcIa7txnHp`<`bUfyE$wR4+S~1s1W_PyE{s=rR9~}e#knA1jeTMPVZRV8Q@FA(20g>_WUFpD3o;CEq8zFxn5#RIb>(wTr
{`_s<<HpM&5B@c8r<oxR#SwQ+kv~DHdH*l?g{;KJm2&7evYNZQKck<^iVeIPV87Royei3f6<KoG3%nMLG!gY-bvl~;YY2T*W?EWb
>np5(dH*KWcA&{k%fp!4cvTW^Gca%Sd`=9US^`vZ9~+Ew@%VZ@O|1U*T1vlgpW&U#{~(5j&7WG7a1{3y{`Ja=vB-za4BLlk*iR-Y
^l2=g#jWLc3Hs-E?TIU4yqV}7W>bgv9W~aupx)969hKc!U#cVQcMtR<mGvt-5&kE&Wv0G!B+HMFmlNhoX}dzh+@-*-kIxrj9bSQH
<~H~df8}u7{2kcGP33`)CeAt0)IJ=(DEOx>*&g>8S%;a$uITHs9#1Nan7+QqN<D<X2`rA5-9i3j=44fF!@YnXV7~K(3fA3!qxmuF
$(tDLZ~^lPPol^oQ5@*e)%XwA<$Y)u&xfz_ujNS#W6qYTSl+aM3f3#CXx2r%vc5v4`@m<}(&3#7iNL*U6po=U%L;^_b|9Yu&##AH
;(Rh$(R;h0bN;6oinszi^KN$o{Fi_0Wt<z{ld;MZIqL}QXfu&wePy*v5f6SXc>QVNg-oo+t#Fn@odmZvrg>sLK|ptWJmzJY?o%^n
qK+~-B|)b!x67ntc<ltgWKNn2v-_INC%gWU@DYLDkcJxaC@>2a-GezvX5dWdGYD43yVD}wjpf6AWiYF^nEG(hL)5|dSla+}HfEvj
QTs!<ZyFzI+l4%i;?CPzkGzZ+Sp0Q1{8ChJ^^9uNRk%4R`#AbDx4|Tj55MQ~j=ZkNydji7^_)C-Dm35Z#XHnfNZWDtztEkKgpiIp
yC;9oFwTa*b3X3gq{8mc9~Y#Ap>J@$9q{7g{v{-q_ZJuI3yqcQoQidYrrz+h#{F5yp{ctW`WJFP{dO$+rjU=%%Ae4Y&;rrQ=v6@9
=(e}0mrziAx(ntnp(W2=?uIW3r4;V?fW9EKx5HpR`oGWx-=e+j{rk2FHthR<_j%34y_-Aobk=e3i>rKu+l2X;t0lF1*cqtb&`^eY
aZTRz6rule?N7dX4c>DDd6h#lz|5d`KXLEi-Zrq#!97n{LtmB)J`3j*HieYqo-b_gT_*%gwCYv^Peq;|s@j0LTh!d!a4+;Px}NuT
2Ku3BMTTxE`i|(c>nkThx1v8{$7o@m7$H*bw+8o!5!|F#yTMb@{u;>v^e@r7;vL_?3(+D~$6bg=G}@qj@>!s<jbtS1A~HDLH3{p8
R4ej7Vtx`?HKAY^&L^U|Ki38RB>eZyL)wT#*r)GGA#}ri{5BSLLR{~%5Ha|p(7pCfPt4Ck-sk&2fTx_dMhY17h?6z%vKa2g99!w7
BjJM_iOnvC#`xi#p}h`tPHoeM3a~HT>MP)^XIL^z9{rN;x^jK}fDg;&&BmNYFK%5g0H3HQc!Cn@Lf^OZhQVu&=#u-JaKGUQ3T16D
?{U=qtXnbvaHg52&V&9q)*IW}+3(JoQa;E7XBLN-0RQDUCA4Is-*cuXeD{Yha}2^<YnB1WO9$j2j~w2t2gfjfa=2S8#4%^l*T&lY
d)fY547JfmsQcHw1>ikBm&kq$ebdvV1EsORj$iy0&<l0Cw@vM2ahuk5T?4*~t>29MHNCI4;jr`nTkW4C$<`g_A7#%Cbq`)(dE;Dd
-HiJIN4Qtuw2hrlJ~b6{3`b=75x46sp5xPYvvYG=WzEqSIW)Zf$1e8y!=rHayzupJ&d@Js<g_3GbjlgC>O~yO2fw_sik(+}T!uah
!%@=ui;MholrwuCsWF^>MFqOyC`KF%K)f6|iyt>1usrlyd|}UxE(<WhoX#21>cSOe`<?nH%N}tL)(YzHvUB9t*~3rh(+;Jr=(p5Y
9-jw3Q17M5MlvjKVqWK$u=7g<cS9fa#^!PbcuHM!?`=|M`J!dMtJsB4wR0HvS87=ky2%1q-{a>7{n4c*^4Yh5r*x*I;JmcISi1@R
kGAY6uEKmnNd=<8@IzXXyD<^INdX!+PQXXVy~}1fBchA5wJPJ2-N`dI;WK2T_NtfF)h5Tuip6WcZNPRUdoF{Y3*M01jZt2hN67os
-z5jwdK<>r;2uSxm-m$7-a!%PBYNRKwDe`jWVV0Q(~;@&?DHzoShoM-mJ33dPbtLslr{25ep+pL&^>t??=ggr(9FSLS(Z0DP5Vcf
H^?%!KMZ;#lU)vms5cq$cezewXus<-bWWy|BwH9?tYWLR)mgmxIzcS%**{(>v2)HVG3md@;=Fs=5%UOzZHNtv2S!Te+VNOix*D=9
Z%aqtC}9}sVet_Cl@?tq-_GI={hctM?Z42u>IUw&6qtC=tNc&gz1uPOkk3dPRi;l5SzR`V)9m}R-Oz`~+4|LJ^aXM_y7(H?v!j~Y
rWkfUkMc(>4)@-CcgA<Wa}V>`d*Njt^4NKn_1U+wx~v?keNqgJTXVpiVXSItAk){1>B|jS9Lr`TZwz2@%P%pX!RjkZ>6$G54+%qT
y~rMe!A%V3Mb-JRydUhbwqxfnce7)9Tj=;QM3tRq?*>aRhU&KhSUwhtSM>R^=e<X_!>1{_HSjn3C9PVd=ECxsIz09RbVTce?3240
7Ix{eI;IVl{)%G1|1zD&_?L3mER69t<=U=;BiQ#&Cx0;gr>>Z)EyTW$y+Q1~<Z)WQ8f<;KpM$xd;!Vvbd|>BR>}(&;KA%l$hkj|b
{k-4MH?4EgS+auhdxOA)@ngq&n?BrwDOd4O66QZTR3Mwh{$2S<hkum;!#k7RTG;pdT$>oLa#LTIvw?e;wu2r!&(>0MV0_t<;2+4&
nei}3>?QkL5#Go2xLtd=0{0o(7pfP`>XP4eVZ<1wx3|y#!8}5x-7c0)uNOMJ!_YsdJS!}p>EOJPdIXFA%xpUch9{K08riuI7n_RD
WN~-(b+SBd=v~EpiQ-~<+?k(;6^$`AXS^Mpd!6ydr8#ZE1fX@t+Zf!B$im|mNig0QI&Dp3y0}-?@kbv`Q`=85%u)Ep@@Jf@I=c%v
t?on^?oVXsrY4Q~gY+)@#NwVvy6aEa90BUcU*F4kHTm!6Jq7G@c~s3D;FQN9sVpxB-yVHqd^Oq`Zk5UQ{r#nt>BnMw$(35B&ufk!
8E-6;bzkgZ-%Gtchq;B!44qa#W$_f({#(LOBW^o8hspQnpBcZ*1vV$y`K$!XH2<70psR=R#LjJr_*$l$<f3_XOgFa&)!6z@2i}XY
e&D?Q@Qn9NM;S}v(6`9d+eU|d?{&a#GxN!S!ty@$d}K`44Cb?m_d2p!AKIMyT!QiQpqcGsw*T1|``g(%*CSrPW<J(=H2As`@Y_&H
Bm4gcX?^ca$RlTxl@;?fj(K%-0`kjo+;d_n<|od~G9#xt)-PjpAG)!Axi&!&eUD>kTqq6wb0#(iyG~;L;^^9b)QuzVC^2s%*8iP<
UZ2%{;LwVpPt5nD=ib=D`r(F%;)B4)^5H&MpYH#5)M5N;IakGH{B16kjmJDe4fm2>Gasp)snLgfGgU3P63z5|d1Tl(%wKd-e)SFJ
<L3>Ye`0kkoichC%S(x7@kLh8)AQ2ApEEwT9EoRjJQgW-V*{|TQN)}1MP8iNM1}{|`UWr`(4Mkdml~!6-?NW*vpgQRdMeIzzp!XK
^SKm{+#06Oq{r2n=UBcgZGU4vqlAfTb<`NIHMrAQ9b(2$FivH@rChK!ob`#59;=z}gl*$q`Qxu)rpio@L355BVE!BM_1Ju-Z~vxZ
;jPRkjeOWWf#wgiYcap|R?bRey!0GVc7^%c-0?ROM1XTH{tRsZ&T82g&-&I(3xjmVcjpV!EPENBhNz4Afc;OS_bku0bq1%HA6ln2
J!AEmzHsparX$O>Pc0b#%<l}GX78KnC3`U+FiCQ@Wce{Vpl-%^H1$AYBl8=Bef<GU*Lvs2HnKQ$2RD3bWqMj<Y02g`?KYY1>^xdp
$NezhlBUnEbk@h!qiW1>-=ql}R$TW0s$DRi$?82$WO@VZ+hZf%Z(}-FZrYN9`x`0oV|U&LDmZKEv--=ew2oo@O^_e?f%R4X<BW?|
K;GEfb!&i9i)PiGC-x5+lM`_7B#BSDDa=2`t<89te`sWW;SbC$B&NJTn)$2fWf?!_$0A9`^)UaFaL|Mc%vZUQSJT-XBa}PX!1@N~
!`5BQuQ@^9pP4UFe@0_E!y~nQzZr&V-e!G>%+tR6GaR@4b`e9V)<1oo#8kS@Fyt2giH|tza@iaMXLi5(2d6e#|3Rs99e+^xqr@NN
c;){=^6dH#^6vi!xexz?bm_mS`d<|JFLLOAfB*aYfAsf%kaPJq
""", "4c72e52c596505221233c3345d658d74b52693d80f1797ff269aab4a6110cfe9")


S = 10**36
K, A = range(15), range(3)
POS = [(1,1,1),(0,0,0),(1,0,0),(0,1,0),(0,0,1)]
Q = list(combinations_with_replacement(range(5), 3))[1:]
CORNERS = list(product((0,4), repeat=3))
P = list(permutations(A))
MASS = [132905452,207200000]+[126904470]*3
Z = [137817]*3+[484271]*3+[-467850 if i==j else -77119 for i in A for j in A]
NAC = 17890167953492337*S//10**14
EPS = 5964064*S//10**6
DECAY = 13351413868608546*S//10**16
AREA = 2187691262642702 * 4135667**2*S//(10**11*6276**3*4*10**9)


def mat():
    return [[0]*15 for _ in K]


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def mv(M,v):
    return [dot(row,v)//S for row in M]


def mode_data():
    check(len(MODES)==3*8*15*31 and len(COV)==2*34*120,'data size')
    raw = {}
    for q in CORNERS:
        m = sum((v//4)<<d for d,v in enumerate(q))
        H,B = mat(),mat()
        for field in range(3):
            for k in K:
                ix = ((field*8+m)*15+k)*31
                f = MODES[ix]
                x = MODES[ix+1:ix+31:2]
                y = MODES[ix+2:ix+31:2]
                check(abs(dot(x,x)+dot(y,y)-10**28)<10**16,'normalization')
                c = f*abs(f)
                for i in K:
                    for j in K:
                        if field==0:
                            H[i][j]+=c*(x[i]*x[j]+y[i]*y[j])
                        else:
                            B[i][j]+=c*(y[i]*x[j]-x[i]*y[j])*(200 if field==1 else -200)
        raw[q]=(H,B)
    return raw


def perm(i,p):
    return 3*([0,1,2+p[0],2+p[1],2+p[2]][i//3])+p[i%3]


def project(raw,q,field):
    # field=-1 for the even harmonic matrix, 0,1,2 for the odd derivatives
    M = mat()
    pp = [p for p in P if field<0 or p[field]==2]
    for p in pp:
        g=tuple(q[p.index(i)] for i in A)
        R=raw[g][int(field>=0)]
        for i in K:
            for j in K:
                if all(((i%3==d)+(j%3==d)+(field==d))%2 ==
                       ((POS[i//3][d]^POS[j//3][d])*(q[d]//4)) for d in A):
                    M[i][j]+=R[perm(i,p)][perm(j,p)]
    return [[rounddiv(x,len(pp)*10**12) for x in row] for row in M]


def rounddiv(a,b):
    return (1 if a>=0 else -1)*((2*abs(a)+b)//(2*b))


@lru_cache(None)
def damping(r):
    # rational Gaussian approximation with a fixed order, argument r/64
    x = -DECAY*r//(64*64)
    a=S
    for k in range(40,0,-1):
        a=S+a*x//(S*k)
    for _ in range(6):
        a=a*a//S
    return a


def long_range(q):
    # c-gauge, gamma macroscopic term omitted
    V=[[[0]*3 for _ in A] for _ in range(8)]
    for g in product(range(-5,6),repeat=3):
        u=[q[d]+8*g[d] for d in A]
        r=dot(u,u)
        if not 0<r<=1600:
            continue
        M=V[sum((x%2)<<d for d,x in enumerate(g))]
        for i in A:
            for j in A:
                M[i][j]+=rounddiv(damping(r)*u[i]*u[j],r)
    L=mat()
    for i in K:
        for j in K:
            v=sum((-1)**sum(((s>>d)&1)*(POS[i//3][d]^POS[j//3][d]) for d in A)
                  *M[i%3][j%3] for s,M in enumerate(V))
            L[i][j]=rounddiv(v*NAC*Z[i]*Z[j]*S,
                10000*EPS*isqrt(MASS[i//3]*MASS[j//3]*S*S))
    return L


r2=isqrt(2*S*S)
COS=[S,isqrt((2*S+r2)*S)//2,r2//2,isqrt((2*S-r2)*S)//2,0]


def interpolate(q,corner):
    M=mat()
    for i in K:
        for j in K:
            s=0
            for g,R in corner.items():
                c=R[i][j]
                if not c:
                    continue
                for d in A:
                    u=COS[abs(q[d]-g[d])]
                    c*=u if POS[i//3][d]!=POS[j//3][d] else rounddiv(u*u,S)
                s+=c
            M[i][j]=rounddiv(s,S**3)
    return M


def exact_inverse(N,num):
    # round(S*num*N^-1) entrywise; the rational inverse is checked exactly.
    n=len(N)
    a=[[Fraction(x) for x in row]+[Fraction(int(i==j)) for j in range(n)]
       for i,row in enumerate(N)]
    for c in range(n):
        p=next(r for r in range(c,n) if a[r][c])
        a[c],a[p]=a[p],a[c]
        piv=a[c][c]
        a[c]=[x/piv for x in a[c]]
        for r in range(n):
            if r!=c and a[r][c]:
                f=a[r][c]
                a[r]=[x-f*y for x,y in zip(a[r],a[c])]
    X=[row[n:] for row in a]
    check(all(sum(N[i][k]*X[k][j] for k in range(n))==(i==j)
              for i in range(n) for j in range(n)),'exact inverse')
    return [[rounddiv(x.numerator*num*S,x.denominator) for x in row] for row in X]


def inputs():
    raw=mode_data()
    H,LC={},{}
    B=[{} for _ in A]
    for q in CORNERS:
        h=project(raw,q,-1)
        LC[q]=long_range(q)
        H[q]=[[h[i][j]-LC[q][i][j] for j in K] for i in K]
        for d in A:
            B[d][q]=project(raw,q,d)
    # J reproduces corner values exactly, so L-J(L) vanishes on the 2^3 corners.
    check(all(interpolate(g,LC)==LC[g] for g in CORNERS),'corner identity')
    gamma=project(raw,(0,0,0),-1)
    out=[]
    for n,q in enumerate(Q):
        h=interpolate(q,H)
        L=long_range(q)
        JL=interpolate(q,LC)
        h=[[h[i][j]+L[i][j] for j in K] for i in K]
        dL=[[L[i][j]-JL[i][j] for j in K] for i in K]
        b=[interpolate(q,c) for c in B]
        check(all(t[i][j]==-t[j][i] for t in b for i in K for j in K),'skew')
        C,N=[],[]
        for k in (0,1):
            v,w=mat(),mat()
            ix=(k*len(Q)+n)*120
            for i in K:
                for j in range(i+1):
                    w[i][j]=w[j][i]=COV[ix]
                    v[i][j]=v[j][i]=COV[ix]*10**24
                    ix+=1
            C.append(v)
            N.append(w)
        # scales used in the projected-stiffness error estimate (proof.md section 6)
        check(sum(merged(C)[i][i] for i in K)<200*S,'covariance trace')
        check(sum(x*x for row in dL for x in row)<10**4*S*S,'dipole scale')
        # inverse covariances in THz^2: halves, then the merged average
        inv=[exact_inverse(N[0],10**12),exact_inverse(N[1],10**12),
             exact_inverse([[x+y for x,y in zip(r,t)] for r,t in zip(*N)],2*10**12)]
        size=len({tuple(s[d]*q[p[d]]%8 for d in A) for p in P
                  for s in product((-1,1),repeat=3)})
        out.append((q,size,h,b,C,{'L':L,'dL':dL,'inv':inv}))
    check(sum(row[1] for row in out)==511,'orbit')
    return gamma,out

def eig(M):
    # Jacobi witnesses, checked a posteriori.
    n=len(M)
    R=range(n)
    check(all(M[i][j]==M[j][i] for i in R for j in R),'symmetric')
    a=[row[:] for row in M]
    V=[[S*int(i==j) for i in R] for j in R]
    for _ in range(30):
        done=True
        for i in R:
            for j in range(i):
                v=a[i][j]
                if abs(v)<=100:
                    continue
                done=False
                u=a[j][j]-a[i][i]
                t=2*v*S//(u+(1 if u>=0 else -1)*isqrt(u*u+4*v*v))
                c=S*S//isqrt(S*S+t*t)
                s=c*t//S
                a[i][i]-=t*v//S
                a[j][j]+=t*v//S
                a[i][j]=a[j][i]=0
                for k in R:
                    x,y=V[i][k],V[j][k]
                    V[i][k],V[j][k]=(c*x-s*y)//S,(s*x+c*y)//S
                    if k!=i and k!=j:
                        x,y=a[i][k],a[j][k]
                        a[k][i]=a[i][k]=(c*x-s*y)//S
                        a[k][j]=a[j][k]=(s*x+c*y)//S
        if done:
            break
    for i in R:
        check(abs(a[i][i])<10000*S,'norm scale')
        check(max(abs(dot(V[i],V[j])-(i==j)*S*S) for j in R)<=10**5*S,'Gram')
        check(max(abs(dot(row,V[i])-x*a[i][i]) for row,x in zip(M,V[i]))<=10**7*S,'residual')
    groups=[]
    for i in sorted(R,key=lambda j:a[j][j]):
        e=a[i][i]
        if not groups or e-groups[-1][0][0]>10**28:
            groups.append([])
        check(e-(groups[-1][0][0] if groups[-1] else e)<10**25,'cluster gap')
        groups[-1].append((e,V[i]))
    ans=[(sum(e for e,v in g)//len(g),[v for e,v in g]) for g in groups]
    for (e,V),(f,W) in zip(ans,ans[1:]):
        check(f-e>10**28,'separation')
    return ans


def mean_cov(V,C):
    return sum(dot(v,mv(C,v)) for v in V)//(len(V)*S)


def oscillator(H):
    # longitudinal Gamma submatrix in the z direction
    zz=list(range(2,15,3))
    u=[rounddiv(Z[i]*S*S,100*isqrt(MASS[i//3]*S*S)) for i in zz]
    L=[[H[i][j]+rounddiv(NAC*x*y,EPS*S) for y,j in zip(u,zz)] for x,i in zip(u,zz)]
    modes=[]
    for e,V in eig(L):
        p=sum(dot(v,u)**2 for v in V)//S**3
        if e<10**30:
            check(abs(e)<10**30 and p<10**26,'translation')
            continue
        f=isqrt(e*S)
        a=NAC*p//(2*f)
        if a>10**25:
            modes.append((f,a))
        else:
            check(a<10**19,'dark')
    check(len(modes)==3,'LO count')
    return modes


def merged(C):
    return [[(x+y)//2 for x,y in zip(a,b)] for a,b in zip(*C)]


# Scale lam=(numerator,denominator) of the dipole term L-J(L) in each thermal fit.
DIPOLE={'insert':(1,1),'diag':(1,1),'full':(1,1),'0':(1,1),'1':(1,1),'half':(1,2)}


def stiffness(x,label,lam=None):
    # Thermal stiffness in THz^2: inverse covariance plus lam*(L-J(L)).
    # 'plusL' is the diagnostic that adds L itself without corner subtraction.
    q,size,h,b,C,X=x
    inv=X['inv'][{'0':0,'1':1}.get(label,2)]
    if label=='plusL':
        return [[a+c for a,c in zip(r,t)] for r,t in zip(inv,X['L'])]
    num,den=lam or DIPOLE[label]
    return [[a+rounddiv(num*c,den) for a,c in zip(r,t)] for r,t in zip(inv,X['dL'])]


def groups(x,label,C=None):
    # Rows of V span one cluster. Locations closer than 1e-10 in the
    # diagonalized variable are coalesced, with separation checked in eig.
    q,size,h,b,C0,X=x
    C=C0 if C is None else C
    if label in ('cut','insert','diag','c05','c20'):
        gs=eig(h)
        out=[]
        for e,V in gs:
            threshold={'c05':S//400,'c20':S//25}.get(label,S//100)
            check(abs(e-threshold)>10**27,'cutoff ambiguity')
            if e<threshold or label=='diag':
                if label in ('insert','diag'):
                    # projected thermal stiffness 1/c_a + tr(P_a(L-JL))/rank
                    c=mean_cov(V,merged(C))
                    check(c>S//20,'projection')
                    k=S*S//c+mean_cov(V,X['dL'])
                    check(k>S//1000,'projected stiffness')
                    out.append((isqrt(S*k),V,True))
            else:
                out.append((isqrt(S*e),V,False))
        return out
    if label=='nodip':
        # revision 1 prescription: projectors and inverse square roots of C
        return [(isqrt(S**3//e),V,False) for e,V in eig(merged(C)) if positive(e)]
    return [(isqrt(S*e),V,False) for e,V in eig(stiffness(x,label)) if stable(e)]


def positive(e):
    check(e>S//1000,'positive covariance')
    return True


def stable(e):
    check(e>S//1000,'positive stiffness')
    return True


def check_basis(gs,n):
    check(sum(len(v) for f,v,s in gs)==n,'rank')
    check(all(S//50<f<15*S for f,v,s in gs),'frequency range')


def pairs(data,label):
    # Keep both newly inserted and surviving blocks, without band matching.
    pairs_out=[]
    count=0
    for x in data:
        q,size,h,b,C,X=x
        gs=groups(x,label)
        if label not in ('cut','c05','c20'):
            check_basis(gs,15)
        count+=size*sum(len(V) for f,V,soft in gs if soft)
        check(all(sum(dot(r,r) for r in B)<10000*S*S for B in b),'vertex scale')
        blocks=[[mv(B,v) for B in b for v in V] for f,V,soft in gs]
        for i,(f,U,s) in enumerate(gs):
            for j,(g,V,t) in enumerate(gs[:i+1]):
                w=sum(dot(u,bv)**2 for u in U for bv in blocks[j])//S**3
                # w is summed over three field directions, before pair multiplicity
                a=size*(1+(j!=i))
                pairs_out.append((q,f,g,w,a,i==j,s or t))
    return pairs_out,count


def ceil(a,b):
    return -(-a//b)


@lru_cache(None)
def exp_bounds(x):
    # Nonnegative x in scaled units. Taylor followed by five squarings.
    check(0<=x<=32*S,'exp domain')
    l=u=S
    for k in range(40,0,-1):
        l=S+l*x//(32*k*S)
        u=S+ceil(u*x,32*k*S)
    u+=1  # 2/41! < 1/S
    for _ in range(5):
        l=l*l//S
        u=ceil(u*u,S)
    return l,u


@lru_cache(None)
def bose(lo,hi):
    check(hi>=lo>0,'Bose domain')
    return S*S//(exp_bounds(hi)[1]-S),ceil(S*S,exp_bounds(lo)[0]-S)


def scaled(f,g,T):
    # frequency interval to dimensionless energy
    return f*662607015//(13806490*T),ceil(g*662607015,13806490*T)


FERR=S//10**11
WERR=S//10**11


def spectrum(pairs_in,T,mesh=8):
    lines=[]
    ini=0
    upper=0
    for q,f,g,w,a,same,soft in pairs_in:
        if any(k%(8//mesh) for k in q):
            continue
        if f>g:
            f,g=g,f
        l,h=f-FERR,f+FERR
        m,n=g-FERR,g+FERR
        u,U=bose(*scaled(l,h,T))
        v,V=bose(*scaled(m,n,T))
        c=3*mesh**3
        x=AREA*max(0,w-WERR)*a*S//(c*h*n)
        y=ceil((AREA+1)*(w+WERR)*a*S,c*l*m)
        ini+=x*(S+2*u)//S
        upper+=ceil(y*(S+2*U),S)
        lines.append((l+m,h+n,x*(S+u+v)//S,ceil(y*(S+U+V),S),0))
        if not same:
            check(m>h,'resolved difference')
            lines.append((m-h,n-l,x*max(0,u-V)//S,ceil(y*(U-v),S),1))
    area=mass(lines)
    check(area[0]<=upper and ini<=area[1],'Bose identity')
    return lines


def mass(lines,upper=None):
    return (sum(a for l,h,a,b,d in lines if upper is None or h<upper),
            sum(b for l,h,a,b,d in lines if upper is None or l<upper))


# The electronic integration is bounded by positivity and monotonicity.
# Tabulate the inverse of asinh(sqrt(r)) on a uniform grid of values.
STEP=2048
R=10**15


def table():
    l,u=exp_bounds(2*S//STEP)
    a=b=S
    small=[]
    large=[]
    for j in range(16*STEP+1):
        # sinh^2(j/STEP) = (z+1/z-2)/4 for z=exp(2j/STEP)
        small.append((a+S*S//b-2*S)*R//(4*S))
        large.append(ceil((b+ceil(S*S,a)-2*S)*R,4*S))
        a=a*l//S
        b=ceil(b*u,S)
    check(all(x<=y for x,y in zip(small,small[1:])) and
          all(x<=y for x,y in zip(large,large[1:])),'lookup order')
    return small,large


SMALL,LARGE=table()


def coefficients(lines,T):
    low=[]
    high=[]
    for l,h,a,b,d in lines:
        m,n=scaled(l,h,T)
        u,v=bose(m,n)
        low.append((n,a*u//S,a*(S+u)//S))
        high.append((m,ceil(b*v,S),ceil(b*(S+v),S)))
    check(min(z for z,p,r in high)*SMALL[-1]>24*S*R,'lookup range')
    return low,high


def rate_at(x,coeff):
    # H(x) = sqrt(x) Gamma(x) / rate_unit
    l=u=0
    z=x*R
    for y,a,b in coeff[0]:
        t=z//y
        l+=a*(bisect_right(LARGE,t)-1)
        if t>R:
            l+=b*(bisect_right(LARGE,t-R)-1)
    for y,a,b in coeff[1]:
        t=(z+y-1)//y
        u+=a*bisect_right(SMALL,t)
        if t>=R:
            u+=b*bisect_right(SMALL,t-R)
    return l//STEP,ceil(u,STEP)


def tail(x):
    l,h=exp_bounds(x)
    a=x*x+2*x*S+2*S*S
    return a//h,ceil(a,l)


GRID=[S//10000]
while GRID[-1]*11<10*(S//100):
    GRID.append(GRID[-1]*11//10)
while GRID[-1]*11<10*(S//10):
    GRID.append(GRID[-1]*11//10)
GRID+=[i*S//100 for i in range(10,101)]
GRID+=[i*S//40 for i in range(41,241)]
GRID+=[i*S//10 for i in range(61,121)]
GRID+=[i*S//2 for i in range(25,49)]
TAIL=[tail(t) for t in GRID]


def mobility(H):
    # integral x^2 exp(-x)/H(x); small end uses the first LO line alone
    l=0
    u=S//10**8
    for i in range(1,len(GRID)):
        l+=(TAIL[i-1][0]-TAIL[i][1])*S//H[i][1]
        u+=ceil((TAIL[i-1][1]-TAIL[i][0])*S,H[i-1][0])
    u+=ceil(TAIL[-1][1]*S,H[-1][0])
    return l,u


def loss(linear,total):
    a,b=mobility(linear)
    c,d=mobility(total)
    l,u=0,S//10**8
    for i in range(1,len(GRID)):
        x,y=linear[i-1][0],linear[i][1]
        # Recover nonlinear bounds from summed endpoints.
        p=total[i-1][0]-x
        q=total[i][1]-y
        l+=(TAIL[i-1][0]-TAIL[i][1])*p*S//(y*(y+p))
        u+=ceil((TAIL[i-1][1]-TAIL[i][0])*q*S,x*(x+q))
    u+=ceil(TAIL[-1][1]*S,linear[-1][0])
    return 100*max(S-ceil(d*S,a),l*S//b),100*min(S-c*S//b,ceil(u*S,a))


def add(v,w):
    return [(a+c,b+d) for (a,b),(c,d) in zip(v,w)]


def linear_model(lo,T):
    lin=[(f-FERR,f+FERR,a-WERR,a+WERR,0) for f,a in lo]
    c=coefficients(lin,T)
    y,a,b=c[0][0]
    check(y<S//2 and a>S//2,'edge bound')
    return [rate_at(t,c) for t in GRID]


def all_x(c,h):
    # bounds on the two-phonon rate, scaled by the common unit.
    # Store H on [1e-4,24], H/sqrt(x) near zero, and 2 dH/d(log x) in the tail.
    lo,hi=c
    near=(sum(a*S//(isqrt(S*(y+GRID[0]))+1) for y,a,b in lo),
          sum(ceil((a+b*(y<=GRID[0]))*S,isqrt(S*y)) for y,a,b in hi))
    check(all(y<2*S for y,a,b in lo),'tail threshold')
    tail_slope=(sum(a*96//100+b for y,a,b in lo),
                sum(a+ceil(b*105,100) for y,a,b in hi))
    return [near]+[(t[0],u[1]) for t,u in zip(h,h[1:])]+[tail_slope]


def ratio(v,w):
    return v[0]*S//w[1],ceil(v[1]*S,w[0])


def envelope(v,w):
    r=[ratio(a,b) for a,b in zip(v,w)]
    return min(a for a,b in r),max(b for a,b in r)


def result(lines,T,lin):
    coeff=coefficients(lines,T)
    nonlin=[rate_at(t,coeff) for t in GRID]
    unit={300:6683331,600:4725829}[T]
    g=nonlin[GRID.index(3*S//2)]
    rt=isqrt(3*S*S//2)
    rate=(g[0]*unit*S//(10**6*(rt+1)),ceil(g[1]*unit*S,10**6*rt))
    mid=(mass(lines,3*S)[0]-mass(lines,2*S)[1],mass(lines,3*S)[1]-mass(lines,2*S)[0])
    return (mass(lines),mass(lines,S),mid,mass([r for r in lines if r[4]]),
            rate,loss(lin,add(lin,nonlin))),all_x(coeff,nonlin)


def dec(x,d):
    return ('-' if x<0 else '')+str(abs(x)//10**d)+'.'+str(abs(x)%10**d).zfill(d)


def show(pair,d=5):
    return '['+dec(pair[0]*10**d//S,d)+','+dec(ceil(pair[1]*10**d,S),d)+']'


def report(name,v):
    print(name,*[show(t,d) for t,d in zip(v,(6,6,6,6,4,3))])


def archived():
    # positive-frequency composite trapezoid with the first node at .008
    # independent diagnostic, not the exact quadrature in the paper
    check(len(REF)==1001 and min(REF)>=0 and REF[0]>0,'archived spectrum')
    return [(i*S//125,i*S//125,p*S//(10**15*125*(1+(i in (1,1000)))),
             p*S//(10**15*125*(1+(i in (1,1000)))),0)
            for i,p in enumerate(REF) if i]



# Eigenvalue enclosure in THz^2: certificate bound 4e-26 plus the floor of the mean.
EERR=S//10**25


def onsite(L0):
    # Sum-rule completion of L: subtract sum_k' L0[k a][k' b] sqrt(M_k'/M_k) on site.
    T=mat()
    for i in K:
        for j in K:
            if i//3==j//3:
                T[i][j]=-sum(L0[i][3*k+j%3]*isqrt(MASS[k]*S*S//MASS[i//3])
                             for k in range(5))//S
    return T


def frequency(e):
    f=isqrt(S*e)
    return show((f-FERR,f+FERR))


def squared(e):
    return show((e-EERR,e+EERR))


def dipole_checks(data):
    x=next(t for t in data if t[0]==(0,0,1))
    q,size,h,b,C,X=x
    print('q=(0,0,1)/8   lowest THz   top THz')
    ends={}
    for name,M in (('harmonic H',h),('inverse covariance',X['inv'][2]),
                   ('covariance + (L-JL)',stiffness(x,'full')),
                   ('covariance + L',stiffness(x,'plusL'))):
        e=eig(M)
        check(e[0][0]>S//1000,'positive at q1')
        ends[name]=(e[0][0],e[-1][0])
        print('  %-21s'%name,frequency(e[0][0]),frequency(e[-1][0]))
    L0=long_range((0,0,0))
    T=onsite(L0)
    tr=[[isqrt(MASS[i//3]*S*S//10**6)*(i%3==d) for i in K] for d in A]
    full=[[a+c for a,c in zip(r,t)] for r,t in zip(L0,T)]
    check(all(abs(y)<S//10**30 for v in tr for y in mv(full,v)),'on-site sum rule')
    rq=[dot(v,mv(L0,v))*S//dot(v,v) for v in tr]
    check(rq[0]==rq[1]==rq[2],'cubic quotient')
    print('Gamma translation quotient of L (THz^2)',show((rq[0]-S//10**20,rq[0]+S//10**20)))
    plus=[[a+c for a,c in zip(r,t)] for r,t in zip(stiffness(x,'plusL'),T)]
    e=eig(plus)[0][0]
    check(e<-2*S,'on-site instability')
    print('covariance + L + on-site at q=(0,0,1)/8, lowest squared THz^2',squared(e))
    low={}
    for lam in ((0,1),(1,1),(6,5),(5,4)):
        low[lam]=min((eig(stiffness(t,'full',lam))[0][0],t[0]) for t in data)
        print('lambda %d/%d lowest squared THz^2'%lam,squared(low[lam][0]),'at',low[lam][1])
    check(min(low[l][0] for l in ((0,1),(1,1),(6,5)))>S//100,'stable on [0,6/5]')
    check(low[5,4][0]<-EERR and low[5,4][1]==(1,1,2),'unstable at 5/4')
    return ends


def run_model():
    gamma,data=inputs()
    lo=oscillator(gamma)
    print('PC-11347 rev 2   8^3 grid   fixed harmonic vertex   static covariance + dipole term L-JL')
    print('LO (THz, THz)', ' '.join('('+show((x-FERR,x+FERR))+','+show((z-WERR,z+WERR))+')' for x,z in lo))
    print('L-JL vanishes at all 8 corners')
    ends=dipole_checks(data)
    for x in data:
        q=x[0]
        if q in [(0,4,4),(4,4,4)]:
            for f,V,soft in groups(x,'insert'):
                if soft:
                    print('tilt',q,'rank',len(V),'projected THz',show((f-FERR,f+FERR)))
    p={}
    for label in ('cut','insert','full','0','1','c05','c20','diag','nodip','half','plusL'):
        p[label],n=pairs(data,label)
        if label=='insert':
            print('inserted mesh modes',n)
    check([t for t in p['insert'] if not t[-1]]==p['cut'],'unchanged pairs')
    rows={}
    B={}
    print('T mesh model   area   below1   band2-3   difference   rate@1.5(ps^-1)   mobility_loss(%)')
    for T in (600,300):
        lin=linear_model(lo,T)
        for mesh in ([8,4] if T==600 else [8]):
            labels=['cut','full']
            if mesh==8:
                labels=['cut','insert','full']+(['diag','0','1','c05','c20','nodip','half','plusL']
                                                 if T==600 else ['archive'])
            for label in labels:
                lines=archived() if label=='archive' else spectrum(p[label],T,mesh)
                key=(T,32 if label=='archive' else mesh,label)
                rows[key],B[key]=result(lines,T,lin)
                v=rows[key]
                if label=='archive':
                    print('300 32 archive',show(v[0],6),show(v[1],6),show(v[2],6),'n/a',show(v[4],4),show(v[5],3))
                    print('archive T(0)',show((REF[0]*10**21,)*2,12))
                else:
                    report(str(T)+' '+str(mesh)+' '+label,v)
                if label in ('full','0','1','nodip','half','plusL'):
                    ref=(T,mesh,'cut')
                    r=envelope(B[key],B[ref])
                    print('  ratio to cut: all energies',show(r,4),'area',show(ratio(v[0],rows[ref][0]),5))
    for label in ('c05','c20'):
        print('600 full / '+label+' all energies',show(envelope(B[600,8,'full'],B[600,8,label]),4))
    for q in ((0,4,4),(4,4,4)):
        extra=[t for t in p['insert'] if t[0]==q and t[-1]]
        print('600 extra area at',q,'star',show(mass(spectrum(extra,600)),9))
    return rows,p,data,lo,B,ends


def signature(rows,B,ends):
    c=rows[600,8,'cut']
    i=rows[600,8,'insert']
    f=rows[600,8,'full']
    check(c[0][1]<i[0][0] and c[4][1]<i[4][0] and c[5][1]<i[5][0],'restoration')
    check(f[0][1]<c[0][0] and f[1][1]<c[1][0] and f[2][0]>c[2][1],'bands')
    check(rows[600,4,'cut'][0][1]<rows[600,4,'full'][0][0],'mesh dependence')
    check(rows[600,8,'c20'][0][1]<f[0][0],'cut dependence')
    for m,t in [(4,600),(8,600),(8,300)]:
        r=envelope(B[t,m,'full'],B[t,m,'cut'])
        check(r[1]<S,'all-energy order')
    for label in ('c05','c20'):
        check(envelope(B[600,8,'full'],B[600,8,label])[1]<S,'cutoff order')
    for label in ('nodip','half','plusL'):
        check(envelope(B[600,8,label],B[600,8,'cut'])[1]<S,'sensitivity order')
    for key,row in rows.items():
        check(all(0<=a<=b for a,b in row),'ordered intervals')
        check(row[-1][1]<100*S,'loss range')
    r=envelope(B[600,8,'full'],B[600,8,'cut'])
    check(37*S<100*r[0] and 100*r[1]<52*S,'size')
    r=envelope(B[600,8,'nodip'],B[600,8,'cut'])
    check(30*S<100*r[0] and 100*r[1]<42*S,'revision 1 size')
    r=envelope(B[600,8,'plusL'],B[600,8,'cut'])
    check(100*r[1]<10*S,'diagnostic size')
    check(ends['covariance + (L-JL)'][1]>12*S and ends['inverse covariance'][1]<5*S
          and ends['harmonic H'][1]>15*S,'LO restored')
    check(ends['covariance + L'][0]>S//2 and ends['covariance + (L-JL)'][0]<S//25
          and ends['harmonic H'][0]<S//25,'acoustic branch')
    check(9*S<rows[300,32,'archive'][5][0]<rows[300,32,'archive'][5][1]<10*S,'archive loss')


def controls(rows,p,data,lo,B):
    # Every invariant must first accept its unmutated input.
    count=[0]
    def contrast(name,test,original,changed):
        check(test(original),'positive '+name)
        try:
            check(test(changed),name)
        except ArithmeticError as err:
            check(str(err)==name,'unexpected exception')
            print('REJECT',name)
            count[0]+=1
        else:
            raise ArithmeticError('mutation survived '+name)

    cut=p['cut']
    ln=spectrum(cut,600)
    contrast('drop difference',lambda z:18*S<100*mass([t for t in z if t[4]])[0]<19*S,
             ln,[t for t in ln if t[4]==0])
    def calibrated(z):
        a,b=mass(spectrum(z,600))
        return 56*S<100*a<=100*b<57*S
    contrast('omit ordered partner',calibrated,cut,
             [(q,f,g,w,a if same else a//2,same,s) for q,f,g,w,a,same,s in cut])
    contrast('halve field derivative',calibrated,cut,
             [(q,f,g,w//4,a,same,s) for q,f,g,w,a,same,s in cut])
    contrast('use 300 K occupations at 600 K',lambda t:56*S<100*mass(spectrum(cut,t))[0]<57*S,
             600,300)
    contrast('omit restored modes',lambda z:sum(t[-1] for t in z)>0,p['insert'],cut)
    x=data[-1]
    q,size,h,b,C,X=x
    def is_tilt(v):
        r=[f for f,U,s in groups(x,'insert',v) if s]
        return q==(4,4,4) and len(r)==1 and 18*S<100*r[0]<20*S
    contrast('quadruple R covariance',is_tilt,C,[[[4*t for t in r] for r in M] for M in C])
    contrast('remove highest LO',lambda z:7*S<sum(a for f,a in z)<8*S,lo,lo[:-1])
    contrast('invert rate comparison',lambda z:envelope(*z)[1]<S,
             (B[600,8,'full'],B[600,8,'cut']),(B[600,8,'cut'],B[600,8,'full']))
    contrast('substitute frozen modes for archive',lambda z:9*S<z[5][0] and z[5][1]<10*S,
             rows[300,32,'archive'],rows[300,8,'full'])
    x1=next(t for t in data if t[0]==(0,0,1))
    contrast('omit dipole term in fit',lambda lab:max(f for f,V,s in groups(x1,lab))>3*S,
             'full','nodip')
    contrast('add L without corner subtraction',
             lambda lab:min(f for f,V,s in groups(x1,lab))<S//5,'full','plusL')
    x2=next(t for t in data if t[0]==(1,1,2))
    contrast('overcount dipole term',lambda lam:eig(stiffness(x2,'full',lam))[0][0]>0,
             (1,1),(5,4))
    return count[0]


if __name__=='__main__':
    rows,p,data,lo,B,ends=run_model()
    signature(rows,B,ends)
    n=controls(rows,p,data,lo,B)
    check(n==12,'control count')
    print('PASS finite-model checks and %d rejected mutations'%n)

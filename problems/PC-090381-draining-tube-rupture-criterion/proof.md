# A first-derivative obstruction to isolated middle-layer contact in PC-90381

**Partial result.** Any contact of the kind in the question forces at least logarithmic growth, along a sequence, of an integral involving only first spatial derivatives. In particular, the time integral of squared maximum curvature must diverge **even if the common motion is singular**. The proof uses a cancellation between the time derivative of the mobility and transport of the difference of the two interfacial curvatures. It does not decide whether the specified trajectory develops the required singularity.

## 1. Statement and comparison

On the circle of length $30\pi$, put $u=R_1$, $`S=(R_2+R_3)/2`$, $`H=R_3-R_2`$, $Y=(u,S)^t$, $h=SH$ and $X=(u^2/2,S^2/2+H^2/8)^t$. A prime denotes the axial derivative, and all norms without a time variable are spatial. Define

```math
 \lambda(t)=1+\|Y'\|_\infty+\|H'/\sqrt H\|_\infty,\qquad
 I(t)=\int_0^t\lambda(s)^4\,ds .
```

The last slope is twice the slope of $\sqrt H$. Consider precisely the system of [Physics Commons PC-90381](https://github.com/OpenRSI-Foundation/physics-commons/issues/3401). In detail, with $a=6.25$, $R_4=a$, $`s_i=R_i^2/2`$, radial weight $m(r)$ taking values $1/2,2,1$ on successive annuli, $`(c_1,c_2,c_3)=(25,5/2,5/2)`$ and $e_1=(1,0,0)^t$, it is

```math
 \begin{aligned}
 \psi_i(r)&=(r^2/2-s_i)_+,\qquad
 M_{ij}=\int_{R_1}^a\psi_i\psi_j\,m(r)\,\frac{dr}{r},\\
 d_i&=c_i\big(R_i'''-(1/R_i)'\big),\qquad
 Q=M(e_1-d),\qquad s_t=Q'.
 \end{aligned}
```

**Theorem.** Suppose $`0<T<\infty`$, the periodic solution is smooth and strictly ordered ($`0<R_1<R_2<R_3<a`$) on each compact time interval in $[0,T)$, and $`u,R_2-u,a-R_3\ge\delta>0`$ throughout. There is an $`\eta>0`$, depending only on the fixed parameters and the margins, such that

```math
 \liminf_{t\uparrow T}\min_z H(z,t)=0
 \quad\Longrightarrow\quad
 \limsup_{t\uparrow T}\frac{I(t)}{\log(1/(T-t))}\ \ge\ \eta .
 \tag{1}
```

Consequently $\limsup_{t\uparrow T}(T-t)^{1/4}\lambda(t)\ge\eta^{1/4}$. This follows by integrating any eventual strict upper bound with a smaller constant. In particular finite $I(T-)$ suffices for uniform separation. Section 8 weakens this integrability condition further by logarithmic factors. These conclusions apply to the exact data
$R(z,0)=(4.312,4.781,5.25)^t+0.01\cos(2z/15)(1,1,1)^t$.
Initially both liquid interface spacings are $0.469$, the core is at least $4.302$, and the wall clearance is at least $0.99$. No smallness, symmetry or single thinning site is needed.

For a curvature version, set
$`K_+=1+\max(\sup_z u'',\sup_z S'',\sup_z H'')`$.
On the periodic lift, $f\ge0$ and $f''\le K_+$ give $(f')^2\le 2K_+ f$ by the upper Taylor bound at displacement $-f'/K_+$. Apply this to $u,S,H$. Thus $\lambda^4\le C K_+^2$, so (1) applies with a changed constant to the integral of $K_+^2$ as well. In particular even $K_+=o((T-t)^{-1/2})$ excludes every contact in the question.

The [pinned analysis of Zhang and Cui, §§4–9](https://github.com/DelicateNorman/middle-film-contact/blob/e377c405b62da35831a4b26e831c823f81c16dc2/proof.md) gives the normalized mobility and a criterion combining squared curvature with either $`\Vert X_t\Vert_\infty`$ or fourth derivatives of $Y$. Its logarithmic estimate concerns prescribed algebraic thinning and includes those fourth derivatives. Here both additional hypotheses disappear, and (1) needs no prescribed thinning rate. The limsup in (1) is important. We do not obtain a bound on $I(t)$ from below at every late time. The improvement in the norms is strict already on smooth profiles. For example a perturbation $n^{-1}\cos(nz/15)$ of the constant core radius for sufficiently large $n$ with the other radii fixed has bounded $\lambda$ and unbounded curvature as $n\to\infty$. This is just a comparison of norms.

[Traore and Halpern, v1, p. 21 and §5.2.2](https://arxiv.org/pdf/2608.19417v1#page=21) classify collapse by a numerical threshold or time histories. The theorem concerns the displayed continuum system and makes no inference about the implementation. The scalar results of Hilder and Jansen on [rupture for exponents below one](https://arxiv.org/abs/2612.11577v1) and [positivity from 87/38](https://arxiv.org/abs/2612.22845v1) do not resolve this coupled quadratic case.

## 2. The flux variables

In the differential and spatial estimates, $C$ and $\lesssim$ allow constants depending on the margins, period and fixed parameters, independent of the minimum gap. The following reduction is included to fix the signs. Set

```math
 B=\begin{pmatrix}1&0&0\\0&1/2&1/2\\0&-1&1\end{pmatrix},
 \quad J=\mathrm{diag}(1,1,h),\qquad BMB^t=J N J,\qquad
 N=\begin{pmatrix}A&b\\b^t&d_0\end{pmatrix}.
```

Here $Bs=(X,h)^t$ in block notation. In particular the three integrated areas are constant by periodicity. The Gram functions for $N$ are $`\psi_1,(\psi_2+\psi_3)/2,(\psi_3-\psi_2)/h`$. On the middle annulus use $r^2/2=s_2+h x$, $`0<x<1`$. The last function is $-x$ and $dr/r=h\thinspace dx/(2(s_2+hx))$. On the other annuli the last function is zero or $-1$. This proves smooth extension of $N$ by integration on fixed or smoothly moving intervals. At $H=0$, only the first function is active between $u$ and $S$, and the second and third are independent beyond $S$. At positive $H$, the original three functions are independent by successively restricting to the three annuli. Compactness gives uniform positive definiteness of $N$, and of $A$, and a positive lower bound for $\kappa=d_0-b^tA^{-1}b$.

Write

```math
 \begin{aligned}
 (F,hg)^t&=BQ,\qquad \Phi=(F,g)^t,\qquad X_t=F',\quad h_t=(hg)',\\
 (P,p)^t&=B^{-t}(d-e_1),\qquad v=hp,\qquad \Phi=-N(P,v)^t,\\
 P&=(25u''',5S''')^t+P_0,\qquad
 p=c(H'''+D),\quad c=5/4,\quad D=R_3'/R_3^2-R_2'/R_2^2,\\
 g&=\ell F-\kappa v,\qquad \ell=b^t A^{-1}.
 \end{aligned}
 \tag{2}
```

In particular $|P_0|+|D|\lesssim 1+|Y'|+|H'|\lesssim\lambda$. All smooth coefficient functions of $(Y,H)$ used below have bounded values and first spatial derivatives bounded by $C\lambda$. In this proof $g$ is the **entire middle-layer flux** $`(Q_3-Q_2)`$ divided by $h$ in the sign convention $h_t=(hg)'$, including relative capillary motion.

Our main differential estimate is for

```math
 \mathcal E=1+\frac12\int (d-e_1)^t M(d-e_1)\,dz
 =1+\frac12\int\Phi^t N^{-1}\Phi\,dz,\qquad
 Z=\|F''\|_2+\|H g''\|_2 .
```

We will prove, with a constant $`\gamma>0`$,

```math
 \frac{d\mathcal E}{dt}+\gamma Z^2\le C\lambda^4\mathcal E .
 \tag{3}
```

The weight on $g''$ matters. A direct estimate of $(hg)''$ would involve an uncontrolled $H''g$.

## 3. Spatial estimates at one time

Use the abbreviations

```math
 \begin{aligned}
 A_0&=1+\|\Phi\|_2\asymp\sqrt{\mathcal E},&
 P_\ast&= Z+\lambda^2 A_0,&
 B_\ast&=\sqrt{A_0 P_\ast},\\
 L_4&=\|\Phi\|_4^2,&
 L_c&=\||Y''|\,|F|\|_2+
 \|\sqrt H (|Y''|+|H''|)|\Phi|\|_2 .
 \end{aligned}
```

In particular $`\lambda A_0\le B_\ast`$ and $`\lambda B_\ast\le P_\ast`$. We claim

```math
 \begin{aligned}
 \|F'\|_2+\|\sqrt H g'\|_2&\lesssim B_\ast,\\
 L_c&\lesssim\lambda B_\ast,\qquad
 L_4\lesssim\lambda P_\ast .
 \end{aligned}
 \tag{4}
```

For the first line, integrate by parts. The $g$ term squared is bounded by $`A_0 Z+\lambda A_0\Vert\sqrt H g'\Vert_2`$ since $|H'|\le\lambda\sqrt H$. For $F$ the same calculation has no weight derivative.

Here are details for the products in the second line. From (2),

```math
 |Y'''|+H|H'''|\lesssim|\Phi|+\lambda .
 \tag{5}
```

For each squared product in $L_c$ (splitting the sum of absolute values up to equivalence), write the integral as $\int \omega (f'')^2 |q|^2$ where $(\omega,f,q)$ is $(1,Y_i,F)$, $(H,Y_i,\Phi)$ or $(H,H,\Phi)$. Integrate one $f''$ by parts. The term with $f'''$ costs at most $`C\lambda A_0(L_4+\lambda A_0)`$ by (5) and Hölder. The terms with $\omega'$ and $q'$ cost at most $`C\lambda L_c(\lambda A_0+B_\ast)`$ since $|\omega'|\le\lambda\sqrt\omega$ and $`\Vert\sqrt\omega q'\Vert_2\lesssim B_\ast`$. Thus

```math
 L_c\lesssim\lambda B_\ast+\sqrt{\lambda A_0 L_4}.
 \tag{6}
```

Also

```math
 \||F|\,|F'|\|_2+\|\sqrt H|\Phi|\,|\Phi'|\|_2
 \lesssim \lambda L_4+\sqrt{L_4 Z} .
 \tag{7}
```

Indeed integrate $\int\omega |q|^2 |q'|^2$ by parts with $(\omega,q)=(1,F)$ or $(H,\Phi)$. The term $-2\int\omega(q\cdot q')^2$ is nonpositive. The others are bounded by $C L_4 Z$ and $\lambda L_4$ times the square root of the integral.

To close (6), use $v=cSH(H'''+D)$. Multiply by $v^3$ and integrate the $H'''$ term by parts. Since $v$ is a smooth linear combination of $\Phi$, we have $|v'|\lesssim|\Phi'|+\lambda|\Phi|$. The derivative on $SH$ costs at most $C\lambda\sqrt H$. The resulting estimate is

```math
 \int v^4\lesssim \lambda A_0 L_4+
 L_c\big(\lambda L_4+\sqrt{L_4 Z}\big).
```

For clarity, the term with $v'$ is bounded by $`C\Vert\sqrt H H''v\Vert_2\Vert\sqrt H vv'\Vert_2`$, controlled by (7). The lower order term uses $`\int|\Phi|^3\le A_0 L_4`$.

Now multiply $F=-AP-bv$ by $|F|^2 F$ in the dot product. Integrate the third derivatives of $Y$ once by parts, using the unweighted $Y''F$ product and the first term of (7). The terms involving $P_0$ cost $`C\lambda A_0 L_4`$. The $v$ term costs at most $\tfrac12\int |F|^4+C\int v^4$ by Young's inequality. Combining the estimates, using $g=\ell F-\kappa v$, gives

```math
 L_4^2\lesssim\lambda A_0 L_4+L_c(\lambda L_4+\sqrt{L_4 Z}).
```

If $`L_4\ge\lambda P_\ast`$ then $`\sqrt{L_4 Z}\le L_4`$ and (6) implies $`L_c\lesssim\sqrt{\lambda A_0 L_4}`$. Hence $`L_4\lesssim\lambda A_0+\lambda\sqrt{\lambda A_0 L_4}`$, so $`L_4\lesssim\lambda^3 A_0\le\lambda P_\ast`$. In the other case this bound by $\lambda P_\ast$ already holds. Substituting in (6) proves (4).

## 4. Removing the transported part of the gap velocity

Put

```math
 U=u_t,\qquad V=S_t,\qquad k=Sg,\qquad
 W=H_t-H'g=H w,\qquad w=(k'-V)/S .
```

The identity for $w$ follows from $h_t=(Hk)'$. In particular

```math
 F_1'=uU,\qquad F_2'=SV+\tfrac14 H(W+H'g),\qquad
 j=H k'=SW+HV,\qquad h_t=j+H'k .
 \tag{8}
```

The matrix relating $(V,W)$ to $(F_2'-HH'g/4,j)$ has determinant $`S^2-H^2/4=R_2R_3`$ bounded below. Using (4), $k'=S'g+Sg'$ and the bounds on the slopes, we get

```math
 \|(U,V,W,H_t,h_t)\|_2+
 \|\sqrt H(k',w,g')\|_2\lesssim B_\ast .
 \tag{9}
```

Here and below norms of tuples are equivalent to sums of component norms. Furthermore

```math
 \|H k''\|_2\lesssim Z+\lambda B_\ast,
```

by expanding $k''$, since $`\Vert H S''g\Vert_2\lesssim L_c`$. Let $`Z_0=\Vert(U',V',W')\Vert_2`$. On differentiating (8),

```math
 \begin{aligned}
 F_1''&=u U'+b_1,& b_1&=u'U,\\
 F_2''&=S V'+H W'/4+b_2,& b_2&=S'V+(H'H_t+H(H''g+H'g'))/4,\\
 j'&=S W'+H V'+b_3,& b_3&=S'W+H'V .
 \end{aligned}
 \tag{10}
```

The three errors are bounded in $L^2$ by $C\lambda B_\ast$ from (4) and (9). Since $j'=H'k'+H k''$ and $`\Vert j'-SHg''\Vert_2\lesssim\lambda B_\ast`$, (10) and the same invertibility give

```math
 Z_0\lesssim Z+\lambda B_\ast,\qquad Z\lesssim Z_0+\lambda B_\ast,
 \qquad \|H w'\|_2\lesssim P_\ast .
 \tag{11}
```

The last bound uses $H w'=W'-H'w$. In (10) the potentially large $H''g$ occurs only multiplied by $H$.

## 5. Differentiating the dissipation

Set $G=d-e_1$ and $\xi=(P,v)^t$. From $Q=-MG$,

```math
 \frac{d\mathcal E}{dt}
 =-\int Q^t d_t+\tfrac12\int G^t M_t G
 =\sum_{i=1}^3 c_i\int R_i R_{i,t}
       \big(R_{i,t}''+R_{i,t}/R_i^2\big)
   +\tfrac12\int\xi^t N_t\xi-\int p g h_t .
 \tag{12}
```

All integrals here are spatial. This follows by periodic integration and $`Q_i'=R_i R_{i,t}`$. In the mobility derivative keep $G$ fixed. Differentiating the two factors $J$ produces $`p h_t(N\xi)_3=-p g h_t`$. The sign and the full $g$ in this term are essential.

The terms containing $`R_{i,t}/R_i^2`$, $N_t$ and $-c D g h_t$ cost in absolute value at most

```math
 C(B_\ast^2+B_\ast L_4+\lambda A_0 B_\ast)
 \lesssim\lambda B_\ast P_\ast ,
```

by (4), (9) and the smooth dependence of $N$. For the remaining terms, expand the original radii $S\mp H/2$ and use the two equal tensions. The principal expression becomes

```math
 \int\left[25 F_1'U''+5 F_2'V''
       +c h_t\big(H_t''-gH'''\big)\right].
 \tag{13}
```

In particular $H_t''-gH'''=W''+2H''g'+H'g''$. The term $gH'''$ has canceled exactly.

### The integration by parts in (13)

The expression (13) equals

```math
 -\int\left[25F_1''U'+5F_2''V'+c j'W'\right]+c\int\mathcal R ,
 \tag{14}
```

where

```math
 \mathcal R=
 H H''' k w+2H H'' k'(w+g')
 +H H'(k''w+k'g'')-(H')^2 k'g'.
 \tag{15}
```

Indeed split $h_t=j+H'k$. In the $W''$ term integrate $j$ once and $H'k$ twice. The contribution from $H'k(2H''g'+H'g'')$ integrates to $-\int (H')^2k'g'$. This also follows by differentiating $(H')^2g'$. Combining with $W=Hw$ and $j=Hk'$ gives (15).

By (10) the bracket in (14) is the sum of $`25b_1U'+5b_2V'+c b_3W'`$ and

```math
 25u(U')^2+\tfrac52 R_2(V'-W'/2)^2+\tfrac52 R_3(V'+W'/2)^2 .
```

The integral of the latter is at least $`c_0 Z_0^2`$ for some $`c_0>0`$. The errors cost $`C\lambda B_\ast P_\ast`$.

### Estimating the remainder

We show $`|\int\mathcal R|\lesssim\lambda B_\ast P_\ast`$.

* The last two terms of (15) cost at most $`C(\lambda P_\ast B_\ast+\lambda^2 B_\ast^2)`$ from $|H'|\le\lambda\sqrt H$, (9) and (11).
* In the second term use $H H''=(H H')'-(H')^2$. The resulting products have either $(H')^2 k'(w+g')$ or $H H'$ times $k''(w+g')+k'(w'+g'')$. The same bounds apply, in particular to $H w'$.
* For the first term put $H H'''=v/(cS)-HD$ and $k w=g(Sg'+S'g-V)$. The part containing $HD$ is bounded in integral by $`C\lambda A_0 B_\ast`$ by (9). The parts with $v g S'g$ and $v g V$ times bounded coefficients cost $`C(\lambda A_0+B_\ast)L_4`$. This leaves $c^{-1}\int v g g'$. Write $v=\alpha F+\beta g$ with $\alpha=\ell/\kappa$ and $\beta=-1/\kappa$. Periodicity yields

```math
 \int v g g'=-\tfrac12\int(\alpha F)'g^2-\tfrac13\int\beta' g^3 .
```

This costs at most $`C(B_\ast+\lambda A_0)L_4`$ by (4). There is no need for an unweighted estimate of $g'$.

Together (11)–(15) give, for some $`c_1>0`$,

```math
 \frac{d\mathcal E}{dt}+c_1 Z^2\lesssim\lambda B_\ast P_\ast .
```

Indeed the cost of replacing $Z_0$ by $Z$ is at most $`C\lambda^2 B_\ast^2\le C\lambda B_\ast P_\ast`$. Finally
$`\lambda B_\ast P_\ast=\lambda\sqrt{A_0}(Z+\lambda^2 A_0)^{3/2}`$
is at most $`\epsilon Z^2+C_\epsilon\lambda^4 A_0^2`$ by Young's inequality. This proves (3).

## 6. Spatial regularity and inverse area

Two elementary consequences of the flux control will be useful. First,

```math
 \|Y'''\|_2+\|H H'''\|_2+\|h'\|_2+\|S''\|_\infty\lesssim A_0 .
 \tag{16}
```

To see this without using $\lambda$, let $`D_3=\Vert Y'''\Vert_2+\Vert H H'''\Vert_2`$. From (2), $`D_3\lesssim A_0+\Vert Y'\Vert_2+\Vert H'\Vert_2`$. For any positive bounded periodic $f$ among $u,S,H$,

```math
 \|f'\|_2^2=-\int f f''\le
 \left(\int f\right)^{1/2}\left(\int f(f'')^2\right)^{1/2},
 \qquad
 \int f(f'')^2=-\int f f''' f' .
```

The cross term integrates to zero since $(f')^2 f''=((f')^3)'/3$. Hence $`\Vert f'\Vert_2^3\lesssim\Vert f f'''\Vert_2`$. This closes the bound on $D_3$, and the product rule gives the estimate of $h'$. For $S''$, use its zero average and integrate $S'''$.

Second, let $N_4=\int h^{-4}$, $V_0=\ell F$ and $b_0=c\kappa$. The equation is $`h_t=(hV_0-h^2 b_0(H'''+D))'`$. We have

```math
 \frac{d}{dt}\log N_4\le C\big(\|V_0'\|_\infty+\lambda^4+A_0^2\big).
 \tag{17}
```

Indeed differentiation and integration by parts give

```math
 \frac{dN_4}{dt}=-5\int h^{-4} V_0'
 +20\int h^{-4}\left[
 b_0 h'D-\left(b_0 h''+b_0' h'-4b_0(h')^2/h\right)H''\right].
```

Here $|h'|\lesssim\lambda\sqrt H$ and $(h')^2/h\lesssim\lambda^2$. Use $h''=S H''+2S'H'+HS''$. Inside the brackets the leading term is $-b_0 S(H'')^2$ with $b_0 S$ bounded below by a positive constant. The mixed terms cost at most $C(\lambda^2+|S''|)|H''|$. Absorb their $H''$ factor by Young's inequality, use $|b_0h'D|\lesssim\lambda^2$ and apply (16). This proves (17). This use of the sign avoids bounding $H''$ in supremum norm.

The inverse moment controls $m(t)=\min_z h(z,t)$. In fact, for $m\le 1$,

```math
 N_4\ \ge\ c_2 A_0^{-2}m^{-2}.
 \tag{18}
```

From a minimum, the increase at distance $l$ is at most $C A_0\sqrt l$ by (16). Take an interval on one side of length $`c_3 m^2/A_0^2`$ on which $h\le 2m$, with $c_3$ suitably small.

## 7. A logarithmic cost without a rate assumption

Gronwall applied to (3), or its integrating factor, gives

```math
 A_0(t)^2+\int_0^t Z^2\,ds\le C_{\rm in}\exp(C_1 I(t)).
 \tag{19}
```

Here $C_{\rm in}$ may depend on the initial data. Put $\tau=T-t$, fix $\sigma=1/16$, and take $\eta$ small enough that $C_1\eta\le2\sigma$ and the coefficient of $\lambda^4$ in (17) times $\eta$ is at most $\sigma$. Suppose the limsup in (1) is less than this $\eta$. For all sufficiently late times $I(t)\le\eta\log(1/\tau)$. It follows that

```math
 A_0(t)\le C\tau^{-\sigma},\qquad
 \int_0^t Z^2\,ds\le C\tau^{-2\sigma}.
 \tag{20}
```

Constants in the rest of this section may also depend on the solution on a compact initial interval and on $T$.

We detail the time integrability needed for compression. On a shell $r\le T-t\le2r$ with $r$ small, $\int Z^2\lesssim r^{-2\sigma}$ and $\int\lambda^4\lesssim 1+|\log r|$ by (20) and the assumption. By Cauchy–Schwarz,

```math
 \int_{\rm shell} (Z+A_0^2+B_\ast^2)\,dt
 \lesssim r^{1/2-2\sigma}(1+|\log r|)^{1/2}.
```

Here $`B_\ast^2=A_0 Z+\lambda^2 A_0^2`$. Summing over successively halved $r$ shows $`Z,A_0^2,B_\ast^2`$ are time integrable. Also $\lambda\le B_\ast$. For any periodic function $f$, averaging and integration along the circle give $`\Vert f\Vert_\infty\lesssim\Vert f\Vert_2+\Vert f'\Vert_2`$. Hence

```math
 \|V_0'\|_\infty\lesssim
 \|F'\|_\infty+\lambda\|F\|_\infty
 \lesssim Z+B_\ast+\lambda B_\ast .
```

This is integrable. Thus (17) and the choice of $\eta$ imply $N_4(t)\le C\tau^{-\sigma}$, while (9) gives $`\int_0^T\Vert h_t\Vert_2^2\thinspace dt<\infty`$.

We now derive a rate that contact would have to obey. If $t\le s\le t+\tau/2$, the last bound gives $`\Vert h(s)-h(t)\Vert_2\lesssim\sqrt\tau`$, and (16), (20) give $`\Vert h'(s)-h'(t)\Vert_2\lesssim\tau^{-\sigma}`$. For periodic $f$, integrating $(f^2)'$ from a point with $f^2$ no larger than its average yields $`\Vert f\Vert_\infty^2\lesssim\Vert f\Vert_2^2+\Vert f\Vert_2\Vert f'\Vert_2`$. Consequently

```math
 \|h(s)-h(t)\|_\infty\lesssim\tau^{1/4-\sigma/2}=\tau^{7/32}.
```

Sum this estimate on the intervals starting at $T-2^{-j}\tau$ and ending at $T-2^{-j-1}\tau$, including partial intervals. This gives a uniform terminal limit and the same rate up to $T$. If the contact liminf holds, $h=SH$ implies that the minimum of this limit is zero. Then $m(t)\lesssim\tau^{7/32}$. Now (18) gives

```math
 N_4(t)\gtrsim\tau^{2\sigma-2(7/32)}=\tau^{-5/16},
```

contradicting $N_4(t)\lesssim\tau^{-1/16}$. This proves (1).

## 8. A weaker noncontact test and a bound at any attained depth

The proof also gives a necessary divergence with logarithmic denominators. Let $`x=1+\Vert Y'\Vert_\infty`$, $`y=1+\Vert H'/\sqrt H\Vert_\infty`$ and

```math
 \mathcal J(t)=\int_0^t\left(
 \frac{x^4}{1+\log x}
 +\frac{y^4}{1+\log(1+\log y)}\right)ds .
```

Then contact forces $\mathcal J(T-)=\infty$. More precisely, for constants that may depend on $T$ and the initial data as well as the margins,

```math
 \log(1+\log^+(1/m(t)))\le C(1+I(t)),\qquad
 \log(1+I(t))\le C\,\mathcal J(t).
 \tag{21}
```

Here $\log^+ s=\max(0,\log s)$. These estimates hold for every $`t<T`$ without any smallness assumption. The first bound is weaker in its dependence on depth than a single logarithm, but its right side uses only first derivatives.

To verify this, (19) bounds $`\sup_{s\le t} A_0(s)^2`$ and $\int_0^t Z^2$ by $C\exp(C I(t))$. The same bound, changing constants, holds for $`\int_0^t B_\ast^2`$ by $`B_\ast^2=A_0 Z+\lambda^2 A_0^2`$ and $\int_0^t\lambda^2\le\sqrt{T I(t)}$. Thus the estimate of $`\Vert V_0'\Vert_\infty`$ in §7 and (17) imply $\log^+ N_4(t)\le C\exp(C I(t))$. Now (18) gives the first bound in (21).

By (16) and periodicity, $x\lesssim A_0$. Also $H\ge m(t)/a$, so (16) gives $`\Vert H'''\Vert_2\lesssim A_0/m(t)`$. Integrating twice from zeros of the respective mean-zero derivatives gives $y\le 1+C A_0 m(t)^{-3/2}$. By (19) and the first bound in (21), both denominators defining $\mathcal J$ are bounded above by $C(1+I(t))$ at time $t$. Since $\lambda^4\lesssim x^4+y^4$, it follows that $`\partial_t\log(1+I)\le C\partial_t\mathcal J`$. Integration gives the second bound in (21). In particular (1) also yields

```math
 \limsup_{t\uparrow T}
 \frac{\mathcal J(t)}{\log\log(1/(T-t))}>0
```

under the contact hypothesis.

## 9. Scope and checking

The unknown is whether the three margins and the particular initial data prevent the growth in (1), or whether the solution actually reaches zero thickness. No estimate above bounds $I(T-)$ from those hypotheses. The conditional terminal limit used in the contradiction is proved only under the small logarithmic growth hypothesis.

Run the accompanying verifier with `python3 -B -IS -W error verify_all.py`. It uses only the Python standard library and expands identities over rational polynomials in formal spatial derivatives. It checks the mobility derivative, the full passage from (13) to (14)–(15) modulo an explicit total derivative, the positive quadratic form and errors in (10), two integrations by parts, and the terminal exponents. For the principal check it sets $V=k'-Sw$, so (8) is enforced while $u,S,H,U,g,w$ are free functions. It also tests deliberate mutations. The functional inequalities and the continuum argument require mathematical review.

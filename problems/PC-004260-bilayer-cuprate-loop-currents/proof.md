# PC-4260 · What a conserved CuO₅ bilayer can reproduce

**Yes for the detwinned polarization and anisotropy test.** A periodic, magnetically compensated bilayer of closed, straight Cu–O–O circuits can interpolate the eight plotted magnetic intensities at $100,010,101,011$ in the ideal single-twin interpretation. With a 6% interchanged twin and simple incoherent mixing, the construction attains the smallest possible maximum absolute discrepancy, **0.01067 in units of the observed $X_{100}$**. The optimum here concerns a specified digitization and normalization.

**The spatial current profile matters for the wider diffraction test.** Infinitely thin straight bonds give a compulsory higher harmonic. In particular the plotted $L=0$ anisotropy forces $`Y_{200}/X_{100}\ge 0.15248`$ in that model. An additional inequality forces appreciable $102$ scattering for the idealized single-twin targets. If a common orbital form factor is allowed, one explicit finite-width version retains the fit, has $`X_{200}/X_{100}<0.004`$, and gives less than 0.005 on either rod at every integer $|L|\ge2$. I give both calculations because the problem specifies bond currents but no orbital profile. An exact high- $Q$ extinction imposed on literal line currents would change the answer.

## 1. What is being fitted

[Bourges, Bounoua & Sidis, §§2.2, 2.4, 3.3–3.4](https://doi.org/10.5802/crphys.84) ([arXiv version](https://arxiv.org/abs/2103.13295)) discuss the tilted signal, the failure of simple face patterns, and the difficulty with the quantitative bilayer modulation. Their reference [24] in the arXiv version is the detwinned experiment of [Mangin-Thro, Li, Sidis & Bourges](https://doi.org/10.1103/PhysRevLett.118.097003). I use [its Fig. 3 and supplement A–E](https://arxiv.org/pdf/1701.02866). Only $L=0,1$ were investigated there on these two rods. The authors' $\cos^2(\pi dL/c)$ and $\sin^2(\pi dL/c)$ are predictions of a particular crisscrossed moment model. The observations do not specify either function at general $L$.

Write $aL=(1,0,L)$, $bL=(0,1,L)$ as reflection labels. $X,Y,Z$ denote magnetic spin-flip intensities for incident polarization along the scattering vector, perpendicular to it in the scattering plane, and normal to that plane, respectively. Here are the targets and predictions, normalized once by $X_{100}$. The $Z$ column is a prediction. The experiment displayed $X,Y$.

|Reflection|Fig. 3 $X$|Fig. 3 $Y$|94% + 6% $X$|94% + 6% $Y$|94% + 6% $Z$|
|---|---:|---:|---:|---:|---:|
|100|1|0.68515|1|0.68515|0.31485|
|010|0.34100|0.07522|0.34100|0.07522|0.26578|
|101|0.14532|0|0.14532|0.01067|0.13465|
|011|0.18418|0.17783|0.18418|0.16716|0.01703|

For reproducibility, the target numerators in row order are $(49402,16846,7179,9099)$ and $(33848,3716,0,8785)$, divided by 49402. These are **graph readings**. In the [arXiv v1 PDF](https://arxiv.org/pdf/1701.02866v1), page 3, take the first ordinate of each fitted line at the left frame (about 70 K) minus the horizontal zero ordinate, in the PDF drawing coordinates before the common 0.1 scaling. The upper and lower zero lines are 6621.42 and 6124.26. The four panel pairs of starting ordinates in order (a,b,c,d) are (7115.44,6789.88), (6196.05,6215.25), (6959.90,6658.58), (6124.26,6212.11). The 500-count tick spacing is about 141.2 in both rows. The plotted fits use a common temperature law. This gives a reproducible ratio benchmark, with no claim to the displayed precision as experimental accuracy. In particular a plotted zero means a weak or unresolved signal. The discrepancies of 0.01067 correspond to about 19 counts at this abscissa, smaller than the plotted single-point error bars in panel d. This comparison gives a sense of scale only. I use a common count scale as in the figure, without a resolution or nuclear-intensity refit.

The full $a/b$ ratios are 2.933 and 0.789. The $Y$ ratios for the mixed construction are 9.109 and 0.06383. At $100$, the ratio of visible in-plane to $c$-axis amplitudes is $\sqrt{Z/Y}=0.678$, giving a projected angle of $34.1^\circ$. This is consistent in scale with the review and the [earlier YBCO 6.6 measurements](https://doi.org/10.1103/PhysRevB.78.020506). A single reflection cannot fix a three-dimensional local tilt. In particular one must not identify $Y$ with pure $c$-axis intensity at $L=1$.

## 2. The graph and a recipe for all the currents

Use orthogonal axes with $(a,b,c)=(3.82,3.87,11.7)$ Å, bilayer separation $\delta c=0.28c$, as in the supplement. Use a flat ideal basal plane and apical height $hc=0.20c=2.34$ Å. This height is a model choice on the Cu–apical O bond scale (compare the related oxygenated structure in [Santoro, Fig. 19 and discussion](https://doi.org/10.6028/jres.106.046)). No exact refinement of the sample or dimpling is assumed.

Set the bilayer midpoint to $z=0$. With $k=\pm1$, put the Cu $C$ at $z=k\delta c/2$. Relative to it put

```math
 A_i=(ia/2,0,0),\qquad B_j=(0,jb/2,0),\qquad P=(0,0,khc),\qquad i,j=\pm1 .
```

Here $i,j$ are signs and $\mathrm i$ below is the imaginary unit. Repeat by crystallographic translations.

On an isolated pyramid the 13 edges minus a spanning tree of five Cu spokes leave eight independent cycles. Each O–O edge closes a unique triangle through Cu. Subtract these triangles with the given O–O currents and a conserved current on a tree remains, hence zero. With shared basal oxygens the translation quotient instead has four vertices and 13 edges per layer, with parallel edges retained. The additional two directions are straight through-flows along $a,b$ via the shared oxygens. Indeed after removing the triangles the apical spoke carries zero and the opposite basal spokes pair into these flows. Imposing zero transport separately gives eight modes per layer. Imposing it only on the whole cell allows two additional, equal and opposite layer flows, hence 18 modes in all. The example uses only triangles and satisfies even the separate condition.

A signed moment $w$ on $C\to U\to V\to C$ along axis $\ell$ means a current

```math
 I=2w/[(U-C)\times(V-C)]_\ell
```

using physical coordinates. Add the currents on common edges with orientation. The following table **defines the pattern**, including the Cu spokes. Set $l=\pi/2$.

|Triangle after $C$, returning to $C$|Axis|Signed moment|
|---|---|---|
|$`A_i,B_j`$|$c$|$`[k m+l\,i(u+k d_u)+l\,j(v+k d_v)]/8`$|
|$A_i,P$|$b$|$`l\,i(r+k d_r)/4`$|
|$B_j,P$|$a$|$`[kD+l\,j(s+k d_s)]/4`$|

Every loop separately has zero divergence and zero integrated current. This remains true at the shared sites. Layer moments are $(kD/2,0,km/2)$, so the cell has zero dipole too. Local compensation within each pyramid was not required. In particular the $c$-axis moments of the two layers need not separately sum to zero.

Use the following parameters, up to a common current scale. Section 4 defines them without rounding. The twin fraction $w_t$ and the width parameter $\lambda$ are explained below.

| $w_t,\lambda$ | $u$ | $v$ | $r$ | $s$ | $m$ | $D$ | $d_u$ | $d_r$ | $d_v$ | $d_s$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|0, 1|.827741|.274262|.561111|.515537|−1.522135|−.013427|−.137933|−.349918|.341422|−.144187|
|.06, 1|.852491|.183393|.564084|.512282|−1.477943|.083939|−.136104|−.345278|.249589|−.114361|
|.06, 2|.852491|.183393|.564084|.512282|−1.477943|.083939|−.300504|−.762337|.921593|−.422271|
|.06, 2, axial null|.852491|.183393|.564084|.512282|−1.558770|0|−.300504|−.762337|.968078|−.341483|

The two middle rows give the same table in §1. The last row adds exact extinction at all $00L$ with a small loss in fit.

## 3. Fourier amplitudes and polarizations

Take positive Fourier phase and $Q=2\pi(H/a,K/b,L/c)$. For straight bonds one can compute directly

```math
 J=\sum_{p\to p+d} I d\,e^{\mathrm i Q\cdot(p+d/2)}
       \mathrm{sinc}(Q\cdot d/2),\qquad
 M_\perp=-\mathrm i\,Q\times J/|Q|^2 ,
 \qquad \mathrm{sinc}(x)=\sin(x)/x .
```

Use the continuous value at zero. Equivalently smear each loop moment **uniformly over its oriented triangle** then project the sum perpendicular to $Q$. Indeed applying Stokes' theorem to the phase times any constant vector gives $J=\mathrm i M\times Q$ for that surface moment. This convention also appears in [Croft et al., §II B and Table I](https://arxiv.org/abs/1709.06128). There is no point-dipole approximation at a triangle center.

For a triangle based at Cu, apart from the Cu phase, the moment multiplier is

```math
 F(x,y)=2\int_0^1 dt\int_0^{1-t} dz\,e^{\mathrm i(xt+yz)}
 =\frac{2}{\mathrm i y}\{e^{\mathrm i y}f(x-y)-f(x)\},
 \quad f(x)=\frac{e^{\mathrm i x}-1}{\mathrm i x},
```

where $x,y$ are the phases at the other vertices relative to Cu. Use limits as needed. In particular $F(\pm\pi,0)=4/\pi^2\pm 2\mathrm i/\pi$.

Put $\phi=\pi\delta L,\ \zeta=2\pi hL$. Define

```math
 E\pm\mathrm i O=e^{\mathrm i\phi}F(\pm\pi,\zeta),\qquad
 G=e^{\mathrm i\phi}F(0,\zeta).
```

The lower-layer $E,O,G$ are the complex conjugates of the upper ones. On rod $j=a,b$ let $x$ be its lattice constant and $y$ the other in-plane constant. Use

```math
 \kappa=[1+(Lx/c)^2]^{-1/2},\quad t=\kappa Lx/c,\quad
 p=[1+(\kappa Ly/c)^2]^{-1/2},\quad q=p\kappa Ly/c .
```

A transverse basis is $\kappa\hat c-t\hat j$ and the other positive basal unit vector. Denote the amplitudes in this basis by $`C_j,B_j`$, using the rod label as subscript. For the two rods take the tuples

```math
 (U,R,d_U,d_R,T,J_0)_a=(u,r,d_u,d_r,D,0),\qquad
 (U,R,d_U,d_R,T,J_0)_b=(v,s,d_v,d_s,0,D).
```

Summing §2 gives

```math
\begin{aligned}
 M_c&=-d_U\sin\phi+\mathrm i\left(U\cos\phi+
                \frac{4m}{\pi^2}\sin\phi\right),\\
 C_j&=\kappa M_c-\mathrm i\,t T\,\Im G,\\
 B_j&=-l\,d_R\Im O+\mathrm i(l R\Re O+J_0\Im E).
\end{aligned} \tag{1}
```

For example the sign-odd basal weights produce $`\mathrm i[(U+d_U)e^{\mathrm i\phi}+(U-d_U)e^{-\mathrm i\phi}]/2`$, and the sign-even weights give the $m$ term. The apical circuits with basal leg along the rod give $B_j$. Those with leg perpendicular to it contribute the longitudinal basal component entering $C_j$.

The normal to the experimental scattering plane is proportional to $(-La/c,-Lb/c,1)$ for the $L=0,1$ settings in the supplement, hence has coordinates $(p,-q)$ in this transverse basis. Define

```math
 \eta_j=p C_j-q B_j,\qquad \xi_j=q C_j+p B_j,\qquad
 (X,Y,Z)=g^2\big(|\eta_j|^2+|\xi_j|^2,|\eta_j|^2,|\xi_j|^2\big). \tag{2}
```

Here $g=1$ for thin wires. For the optional common profile below $g=\lambda^{-L^2}$ on these rods after normalization. Spin flip selects the part perpendicular to the polarization. Thus for polarization in the scattering plane perpendicular to $Q$, the surviving amplitude lies along its normal. Equations (1)–(2) retain the coherent cross terms. The expression for $X$ uses the mean of opposite spin-flip senses, or either sense if $`\Im(\eta_j^*\xi_j)=0`$. The construction satisfies the latter exactly at all four measured reflections. Elsewhere one can take equal inversion-related magnetic domains, conjugating the axial Fourier amplitudes and cancelling chirality. This leaves (2) unchanged. For general $L$ the displayed choice of normal is an extension of the two setups.

At $L=0$, $`(\eta_a,\xi_a,\eta_b,\xi_b)=\mathrm i(u,r,v,s)`$. Opposite basal signs in the apical circuits therefore give a finite in-plane response even though their signed moments can cancel. At $L=1$, the shared $m\sin\phi$ term nearly cancels the $u\cos\phi$ term on one rod and dominates the smaller $v\cos\phi$ on the other. The layer differences control the real parts independently. This is how the model evades the stacking restriction. The out-of-plane intensity $g^2|M_c|^2$ in the triangle representation itself reverses anisotropy before polarization analysis. For the .06, 2 row the mixed values change from $(.68515,.07522)$ to $(.02352,.14731)$. Only the projected cross sections are observables.

## 4. Exact construction and optimality for the digitized target

Model the reported 94:6 population by applying the same matrix

```math
 P_w=\begin{pmatrix}1-w&w\\w&1-w\end{pmatrix}
```

to each pair of **intensities**, where $w=w_t=0.06$. This assumes overlapping twins interchanging the two rods and corresponding magnetic variants, with equal collection efficiency. It is an explicit idealization of the sample and instrument. Also consider $w=0$ for the intrinsic comparison. Write $`x_L,y_L`$ for the two-component digitized $X,Y$ targets in §1, $`b_*=(y_1)_b`$, and $`\tilde x_L=P_w^{-1}x_L,\ \tilde y_0=P_w^{-1}y_0`$.

1. Choose $(u,v)=\sqrt{\tilde y_0}$, $`(r,s)=\sqrt{\tilde x_0-\tilde y_0}`$, componentwise. This exactly fits $L=0$.
2. At $L=1$ put $`A_j=\Im\eta_j,\ B'_j=\Im\xi_j`$. These depend affinely on $m,D$, independently of the four differences. Solve the two real equations

```math
   A_a=0,\qquad B'_b+\sqrt{(\tilde x_{1,b}-b_*)/b_*}\ A_b=0 . \tag{3}
```

   For the axial-null version replace the second equation by $D=0$. The constants at $L=1$ are approximately

```math
    (\cos\phi,\sin\phi,\Im E,\Re O,\Im O,\Im G)
    =(.637424,.770513,.389566,.193221,.584572,.921004).
```

   In the indicated order of equations and variables the determinants for (3) are .137735 and .139338 at $w=0,.06$ respectively. The coefficient of $m$ in the first equation is .283186. For (3) the pairs $`n_j=A_j^2+(B'_j)^2`$ are $(.031871,.104272)$ and $(.032209,.142469)$. For all cases including the axial null, $`0.02<n_j<0.15`$ and $`\tilde x_{1,j}-n_j>0.03`$. These strict inequalities can be checked by the interval calculation described below.
3. Set $`f_j=\sqrt{\lambda^2\tilde x_{1,j}/n_j-1}`$, using $\lambda=1$ for a line current. Choose, on each rod,

```math
   d_U=-\frac{f_j(pA_j+qB'_j)}{\kappa\sin\phi},\qquad
   d_R=-\frac{f_j(-qA_j+pB'_j)}{l\Im O}. \tag{4}
```

   This inverts the real part of (1)–(2), so that $`(\eta_j,\xi_j)=(f_j+\mathrm i)(A_j,B'_j)`$. The common phase eliminates the chiral term. Equation (2) now gives $\tilde x_1$ exactly. Equation (3) gives intrinsic $`Y_1=(0,b_*)`$.

After mixing, the only errors for (3) are $`+wb_*`$ and $`-wb_*`$ on $Y_1$. This is **minimax optimal** for maximum absolute residual in the eight normalized entries under this mixing rule. Indeed any nonnegative intrinsic pair gives observed values $`y_a'\ge w y_b'/(1-w)`$ for $`0\le w<1/2`$. An error at most $\epsilon$ requires $`\epsilon\ge w(b_*-\epsilon)/(1-w)`$, so $`\epsilon\ge wb_*`$. This argument even allows arbitrary magnetic amplitudes. It neither assigns measurement errors nor attributes the plotted zero to a literal experimental extinction. The axial-null variant gives $Y_1=(.01106,.17326)$ after mixing and an error below .0111. At $00L$ all sign-odd weights sum to zero and $c$-axis moments are longitudinal, leaving only the $D$ term, which vanishes in that variant.

### Stability under small basal buckling

The fit at the four measured reflections persists for sufficiently small symmetric dimpling, with retuned currents. Move the $`A_i,B_j`$ vertically by $`k\rho_a c,k\rho_b c`$, keeping Cu and $P$ fixed, and put $`\beta_x=2\rho_x c/x`$ for $x=a,b$. Use the same signed $c$-moments on the basal triangles. Each such moment $z_{ij}$ now carries additional basal components $`(-ki\beta_a,-kj\beta_b)z_{ij}`$, by the area cross product. To maintain compensation add $`\beta_b l d_v/4`$ to each $A_i,P$ signed moment and $`\beta_a l d_u/4`$ to each $B_j,P$ signed moment. The two kinds of vertical triangles still have purely basal normals.

At $100$ the real geometric multiplier for every triangle contributing to the $b$-component is $4/\pi^2$, so its real part cancels by compensation. The new basal-triangle contribution to the imaginary part sums to zero because it is proportional within each layer to $`\sum_{ij}ij z_{ij}=0`$. The same argument with axes exchanged applies at $010$. Thus the $L=0$ equations are unchanged.

Under inversion about the bilayer center the vertex signs and the layer sign all reverse. The moment vector is axial. The six modes $u,v,r,s,m,D$ have opposite moments on inverted triangles, so give purely imaginary amplitudes. The four difference modes, including their compensation terms, have equal moments on inverted triangles and give real amplitudes. At $L=1$ solve (3) using the new imaginary amplitudes. Then prescribe the four real amplitudes as $`f_j(A_j,B'_j)`$ and solve linearly for the four differences. The two matrices are continuous in the displacements. At zero displacement the first is nonsingular by (3), the second by the explicit inverse (4). The strict radicand margins persist by continuity. This proves local existence without a specified displacement radius.

As a separate numerical check for $w=.06$, the verifier repeats the construction at $`(\rho_a,\rho_b)=(-.015,-.012)`$ for both widths by independent bond integrals. These illustrative displacements are not asserted to be the refined oxygen coordinates. The bounds in §5 use the flat geometry.

## 5. Two obstructions for literal straight wires

Here take $g=1$ with a common intensity scale. These estimates apply to the full periodic graph of §2, even allowing uncompensated dipoles, opposing layer transport and incoherent magnetic domains. Use spin-averaged $X$ or a vanishing chiral contribution. The numerical bounds using $L=1$ refer to the **single-twin** target. The first identity also survives interchanged twins.

### The second harmonic

For any pattern, the basal triangle weights have four modes $1,i,j,ij$ in the two signs. The last one is invisible on both rods. Each apical pair has a constant and a sign mode. At $L=0$ the $c$-component at $100,010$ is therefore

```math
 M_c(100)=R_0+\mathrm i u,\qquad M_c(010)=R_0+\mathrm i v ,
```

where the same $R_0$ equals $4/\pi^2$ times the total basal moment. The through-flows cancel at $L=0$ and the vertical triangles have no $c$-moment. Since $F(\pm2\pi,0)=\pm\mathrm i/\pi$, at $200,020$ the corresponding amplitudes are $\mathrm i u/2,\mathrm i v/2$. Consequently

```math
 4(Y_{200}-Y_{020})=Y_{100}-Y_{010}. \tag{5}
```

The identity is linear in intensities. In particular the larger second harmonic is at least one quarter of the first-harmonic difference. This is sharp at fixed $`Y_{100}\ge Y_{010}`$ without dipole compensation in a single twin, by choosing $`v=0,\ R_0^2=Y_{010}`$ and $`u^2=Y_{100}-Y_{010}`$. For a compensated triangular pattern the real parts in both transverse channels vanish at $L=0$, so the **full** intensity at $200$ is exactly $X_{100}/4$. The target lower bound from (5) alone is .1524837. Exact extinction or an upper bound smaller than this is incompatible with the specified thin geometry. This conclusion does not depend on the fitted $L=1$ zero.

### A bound on $102$ and a check at negative $L$

For clarity, index $\kappa,t,p,q$ by rod and $L$, abbreviating $\kappa_{aL}$ to $\kappa_L$. Write $\gamma=\cos(\pi\delta)$, $g_L'=\Im G(L)$ and $\alpha=a/c$. Let $`\mathcal C_L=\Im C_a(L)/\kappa_L`$. For an arbitrary single pattern,

```math
\begin{aligned}
 \mathcal C_L&=u\cos(\pi\delta L)+(4m/\pi^2)\sin(\pi\delta L)
                        -L\alpha g_L'D,\\
 \Im B_b(1)&=l\,s\Re O(1)+D\Im E(1).
\end{aligned} \tag{6}
```

Here $`u=\Im M_c(100),\ s=\Im B_b(0)`$, and $m,D$ are the upper minus lower sums of the $c,a$ triangle moments respectively. To see why (6) extends beyond the construction, sum the even and odd weights separately as in (1). For an even weight in the basal signs, the sum over layers multiplies the real part of the upper-layer geometric factor. For an odd weight the layer difference multiplies its real part. In both cases the remaining combination gives the imaginary part. The two extra modes with opposite through-flows have a purely imaginary current Fourier coefficient at these reflections, since the flows are straight through Cu, with layer phases $e^{\pm\mathrm i\phi}$. Their $M_\perp$ is real. Thus no modes affecting (6) have been discarded.

Define

```math
\begin{aligned}
 U_*&=\sqrt{Y_{100}-Y_{010}},\\
 W&=p_{a1}\sqrt{Y_{101}}+q_{a1}\sqrt{Z_{101}},\\
 H_*&=q_{b1}\sqrt{Y_{011}}+p_{b1}\sqrt{Z_{011}},\\
 D_*&=(H_*+l|\Re O(1)|\sqrt{Z_{010}})/|\Im E(1)|.
\end{aligned}
```

For one pattern or a vector of domain amplitudes weighted by square roots of populations, the triangle inequality and (2), (5)–(6) give
$`\|u\|\ge U_*,\ \|\Im C_a(1)\|\le W,\ \|\Im B_b(1)\|\le H_*,\ \|D\|\le D_*`$.
Eliminate $m$ using the double-angle identity,

```math
 \mathcal C_2=2\gamma\mathcal C_1-u+
               2\alpha(\gamma g_1'-g_2')D .
```

Thus with $`[x]_+=\max(x,0)`$,

```math
 \boxed{X_{102}\ge\kappa_2^2
 \left[ U_*-2|\gamma| W/\kappa_1-
          2\alpha|\gamma g_1'-g_2'|D_*\right]_+^2}. \tag{7}
```

Substitution of §1 with $Z=X-Y$ gives $`(U_*,W,H_*,D_*)\simeq(.78098,.11434,.20101,.91763)`$, hence $X_{102}\ge .20788$. This numerical substitution takes the plotted zero literally. Equation (7) also accepts a positive value or experimental bounds for the weak signal.

Likewise $`\mathcal C_{-1}+\mathcal C_1=2\gamma u-2\alpha g_1'D`$, since $g_L'$ is odd. This gives $`X_{10\bar1}\ge[2\kappa_1(|\gamma|U_*-\alpha|g_1'|D_*)-W]_+^2>.0945`$, or $`>.6924`$ if $D=0$. The fitted states need not be even in $L$ at fixed positive $H,K$. The compulsory reality relation reverses **all three** indices.

## 6. What the form factor changes

The detwinned paper uses $200$ as a high- $Q$ reference and describes $L=2$ as negligible based on previous work. The review emphasizes rapid decay. See also the [discussion of reference reflections](https://doi.org/10.1088/1742-6596/1316/1/012003). The first two rows of §2, used without a form factor, fail that wider phenomenology. No numerical experimental upper limit is inferred here from the word “negligible.”

For an explicit alternative with the **same links** and one common spatial profile, convolve the line-current density on every bond with the same centered unit-integral Gaussian, of rms lengths

```math
 (\sigma_a,\sigma_b,\sigma_c)=\sqrt{2\log\lambda}\,(a,b,c)/(2\pi).
```

This preserves divergence, zero transport and the zero dipole by linearity and centering. The Fourier multiplier is $\lambda^{-(H^2+K^2+L^2)}$. Absorb its value at $100$ in the common scale, giving $g=\lambda^{1-H^2-K^2-L^2}$. This is a phenomenological realization of the finite spatial form factor of supplement C. For $\lambda=2$ the widths are about $0.72,0.73,2.19$ Å. The vertical extent is substantial. This is an assumption about orbital currents spread around bonds, outside a requirement of strictly one-dimensional support. It is not a width measured by this experiment. The differences in (4) are recomputed for each width, with no separate factors for the two rods or polarizations.

|Model with 6% swapped twin|$X_{200}$|$X_{102}$|$X_{012}$|$X_{10\bar1}$|$X_{01\bar1}$|$X_{001}$|
|---|---:|---:|---:|---:|---:|---:|
|Thin|.25000|.60786|.45050|.96833|.39979|.00598|
|Gaussian|.00391|.00316|.00391|.35107|.23808|.00598|
|Gaussian, axial null|.00391|.00321|.00418|.37308|.24674|0|

For the two Gaussian rows the verifier also checks both rods at $L=-2$. For all integer $|L|\ge3$, $|F|\le1$ by its integral. The sum of absolute triangle moments is at most

```math
 |m|+|D|+l\big(|u|+|v|+|r|+|s|+|d_u|+|d_v|+|d_r|+|d_s|\big)<9.
```

Consequently $`X\le81\,4^{-L^2}<.00031`$ on either rod. Values at negative $L$ are useful independent tests, not additional fits.

## 7. Scope and verification

The [problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4260) allows independent patterns on the two pyramids. The source's planar crisscrossed arrangement already explains the *direction* of the anisotropy change. Here the two types of vertical triangles supply the in-plane amplitudes, the even basal circulation with opposite layer sums changes the modulation, and the sign-odd layer differences solve the remaining polarization equations. Neither a basal mirror nor a uniform parallel or antiparallel stacking is imposed. This establishes kinematic compatibility at the measured points, with explicit restrictions on extending that conclusion to other reflections. The construction is underdetermined by the data. It does not establish microscopic energetic stability, infer a unique orbital distribution, or resolve the [dispute over the magnetic signal](https://doi.org/10.1103/PhysRevB.96.214504).

Run `python3 verify_all.py` with Python 3.8 or newer. The program uses only the standard library. It encloses the algebraic construction and bounds with outward-rounded integer intervals in units of $10^{-35}$, using Machin's formula with alternating-series bounds for $\pi$, Taylor remainders for the trigonometric functions and integer square roots. Exact identities follow from (1)–(7). The interval checks bound the numerical values and confirm strict margins. Separately the program builds rational representatives of the currents, checks graph conservation, integrated current and dipole exactly, and uses complex floating-point segment integrals to check the surface calculation. It tests the linear identities on the 18 basis modes, rejects a broken bond and a planar tilt control, and refuses optimized execution. The graph readings are inputs. No online data, numerical optimizer or fitted output file is needed to run the checks.


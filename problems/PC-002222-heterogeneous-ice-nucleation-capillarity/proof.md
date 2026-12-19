# PC-2222 | When the ice contact angle misses part of the barrier

**Partial result.** The spherical-cap angle alone need not predict even a reversible capillarity barrier on a perfectly flat surface. A localized group of sites can lie inside the critical footprint, lowering its energy without changing the contact angle, the cap shape, or even its critical volume. Below I give a sharp size condition for this to happen for *any* arrangement of favorable sites, a formula for general radially decreasing activity, and an error bound for finely patterned surfaces. These are results for a specified thermodynamic model.

For hydroxylated kaolinite (001) at 230 K I also obtain a **conditional test using published forward-flux sampling (FFS) data**. Geometric reconstructions independent of the rate fit disagree sharply. The filled-cap interpretation fails a separate shape test. The available data leave the local ice angle and a matched pair of reversible barriers undetermined. This is a reanalysis of published simulations.

Throughout, $c=\cos\theta$ for the angle through ice in water, and

```math
 f(c)=\frac{(2+c)(1-c)^2}{4},\qquad f'(c)=-\frac34(1-c^2).
```

## 1. A hydroxylated surface tested from the published geometry

### Data and measurement convention

[Sosso, Li, Donadio, Tribello & Michaelides, *Microscopic Mechanism and Kinetics of Ice Formation at Complex Interfaces*](https://doi.org/10.1021/acs.jpclett.6b01013) studied an explicit TIP4P/Ice film on hydroxylated CLAYFF kaolinite. I use their [arXiv paper with supporting information (SI)](https://arxiv.org/pdf/1611.06266v1), Figs. 1 and 3, SI Eqs. S3–S7 and the accompanying text. The size coordinate $\lambda$ includes a shell around the largest ice-like cluster. The reported critical size is $225\pm25$, from a crossing-probability estimate of the committor. I use the milestone near 225 to locate the geometry. None of the following angles uses the rate, assumed prefactor, homogeneous critical size or inferred barrier. They share the published choice of milestone and molecular labeling, so statistical independence of the samples is not assumed.

I read the **vertices of the surface series** from the PDF paths, before the common vertical translation by 398 units. The calibration pairs (coordinate, tick value) are

```math
 x:(107.777,100),(226.461,300),\quad
 y_\alpha:(-155.715,0.1),(-37.031,0.5),\quad
 y_H:(-159.918,5),(-32.828,30).
```

Linear interpolation gives the following results. $H$ denotes the mean range of oxygen heights in ångströms, not a fitted dividing surface.

| Fig. 3 $x$ | $y_\alpha$ | $y_H$ | inferred $\lambda$ | mean $\alpha$ | $H$ (Å) |
|---:|---:|---:|---:|---:|---:|
|167.121|−62.824|−101.887|200.00|0.41307|16.415|
|181.883|−69.832|−100.391|224.88|0.38945|16.710|
|196.742|−76.000|−98.430|249.92|0.36866|17.095|

Even allowing each plotted vertical coordinate and each calibration ordinate to shift by 0.1 PDF units independently, the middle values lie in $[0.388,0.391]$ and $[16.6,16.8]$. This checks digitization sensitivity only. It supplies no sampling error bars.

### Three geometric reconstructions

For a filled spherical cap of curvature radius $R$, height $h$, contact radius $a$ and volume $V$,

```math
 h=R(1-c),\quad a=R\sqrt{1-c^2},\quad
 V=\pi h^2(R-h/3)=\frac{\pi h^3}{3}\frac{2+c}{1-c}.
```

These follow by integrating the circular sections of the sphere. For an acute cap its maximum width is $D=2a$, so $\theta=2\arctan(2h/D)$. For an obtuse cap the maximum width is $2R$ and $`2h/D>1`$.

| Independent geometric input | Apparent angle | Predicted $f$ |
|---|---:|---:|
| Mean height and periodic-image gap | $77.23^\circ$ | 0.3370 |
| Critical example in Fig. 1b, side-view spans | $74.73^\circ$ | 0.3070 |
| Mean height and nominal bulk volume of 225 molecules | $100.99^\circ$ | 0.6413 |

* **Image gap.** The SI gives in-plane periods 61.84 and 71.54 Å and a closest-image distance $20\pm6$ Å at 225. For a continuum cap and its nearest lateral translate, the gap is the shortest period minus the maximum diameter. The extremal points are at equal height. Set $D=61.84-20=41.84$ Å and $h=16.71$ Å. Substituting the means would be exact for a common acute angle and variable radius under this idealization. Varying the gap from 14 to 26 Å and height from 16.6 to 16.8 Å gives $f=0.2483$ to $0.4517$. The source measures distances between discrete sets. Orientation, elongation and molecular extremes can all affect this estimate.
* **Rendered example.** In the raw $1280\times1000$ top and side views of one critical nucleus (PDF objects 168 and 169), select pixels with green minus the larger of red and blue greater than 20 in 8-bit RGB. Width means maximum minus minimum projected coordinate. The side view gives width 956 and height 365 pixels. Thresholds 5, 20, 40, 60 and 80 give $`0.301<f<0.309`$. The top view has widths $3471/5$ and $1570/5$ along perpendicular directions $(4,-3)/5,(3,4)/5$ at threshold 20. Their ratio exceeds 2.20 at all five thresholds. A circular projection would give one. This is a check on a single rendering, sensitive to the view and drawing of atoms.
* **Volume.** [Haji-Akbari & Debenedetti, discussion of the driving force at 230 K](https://arxiv.org/pdf/1505.01126) report a bulk ice Ih density of $`0.908\ \mathrm{g\,cm^{-3}}`$ at 1 bar. With molar mass 18.01528 g/mol this gives $32.946$ Å³ per molecule. Use $v=33$ Å³ and set $V=225v$. Then $q=3V/(\pi h^3)$ gives $c=(q-2)/(q+1)$. In comparison the span-based representative cap has volume $\pi h(h^2+3a^2)/6\simeq13930$ Å³, versus $7425$ Å³ by counting. Constructing a cap from means is not an estimate of mean volume without additional assumptions.

**A bound allowing size dispersion.** Suppose the critical ensemble consists of caps with one angle, true mean cap height at least 16.6 Å and mean volume at most $250\times34$ Å³. These are explicit test assumptions. In particular, the size error quoted in the paper does not itself bound the mean equimolar volume. Convexity gives

```math
 \frac{2+c}{1-c}
 =\frac{3\,\mathbb E V}{\pi\,\mathbb E h^3}
 \le \frac{3(250)(34)}{\pi(16.6)^3},
 \qquad f(c)>0.56083.
```

This inequality is sharp for the specified mean constraints, with the limiting case at constant height. It does not require that each cluster have exactly 225 molecules.

### A shape obstruction that survives mixing angles

SI Eq. S6 uses $`\alpha=3\sum_i(\mu_i-\bar\mu)^2/[2(\sum_i\mu_i)^2]`$. Adopt the centered second moment (gyration) convention, consistent with the paper's calibration $\alpha\simeq0.094$ for a hemisphere. For the uniform solid cap of unit radius put $s=1-c$, $d=1-s/3$. Its principal variances are $X,X,Z$. At depth $w$ below the apex the disk radius squared is $2w-w^2$. Weighting by disk area for $0\le w\le s$ and using the disk variance $(2w-w^2)/4$ along a diameter gives

```math
 X=\frac{s(1/3-s/4+s^2/20)}{d},\qquad
 Z=s^2\left[\frac{1/2-s/5}{d}
       -\left(\frac{2/3-s/4}{d}\right)^2\right].
```

Hence $48d^2(X-Z)=s(2-s)^2(4-s)\ge0$, and

```math
 \alpha=\left(\frac{X-Z}{2X+Z}\right)^2\le\frac14.
```

The hemisphere gives $225/2401$. The bound approaches equality for a very thin cap. Scale and rotations cancel. **Every mixture of such caps, including different angles and radii, has mean at most $1/4$.** All three plotted means exceed 0.36.

Since $\alpha\le1$ for any positive semidefinite tensor, a mean at least 0.388 requires at least $(0.388-0.25)/0.75=18.4\%$ outside the cap bound by weight. More quantitatively, let $p$ be the largest principal variance divided by the trace. For $p\le1/2$ the sum of squares of normalized variances is at most $1/2$. For $`p>1/2`$ it is at most $p^2+(1-p)^2$. Consequently $`\alpha\le1/4+3(p-1/2)_+^2`$, so the root mean square of $`(p-1/2)_+`$ exceeds 0.214 at the middle milestone.

The SI calls the tensor an inertia tensor. For literal mechanical inertia, formed from a covariance $C$ as $(\mathrm{tr}C)I-C$, the normalized deviations are minus one half those of $C$. This would divide all $\alpha$ values by four and make even the reported mean impossible for any point cloud. The convention matters. The conclusion concerns the **published shape statistic under its hemisphere calibration**. A fluctuating, atomically labeled cluster need not fill a continuum cap uniformly, even if a smoothed interface can be fitted locally. No angle in the table is a resolved microscopic contact-line tangent.


### What the FFS comparison actually tests

Use the paper's volume-normalized rates in $\mathrm{m^{-3}s^{-1}}$, $`\log_{10}J_e=26\pm2`$ on the clay and $`\log_{10}J_h=5.9299\pm0.6538`$ in bulk. Write $`J_i=A_i\exp[-\Delta G_i^*/(k_BT)]`$, $`d_J=\log_{10}(J_e/J_h)`$, $`\ell=\log_{10}(A_e/A_h)`$ and $`B=\Delta G_h^*/(k_BT)`$. The exact inversion under this rate parametrization is

```math
 F=\frac{\Delta G_e^*}{\Delta G_h^*}
 =1-\frac{\ln 10}{B}(d_J-\ell).
```

FFS supplies $d_J$. For any chosen $F$ and $`B>0`$, $\ell=d_J-B(1-F)/\ln 10$ gives the same observed rate ratio. Thus even exact rates alone cannot decide this question.

In SI Eq. S5 the authors set $\ell=0$ and use $B=80\pm5$ from $`|\Delta\mu|N_h^*/(2k_BT)`$ with the relabeled homogeneous size $500\pm30$. I get $F=0.422336$ centrally, consistent with their rounded $0.4\pm0.1$. Varying all quoted inputs over their individual ranges at $\ell=0$ gives the envelope

```math
 1-\frac{(28-5.2761)\ln10}{75}
 \le F\le 1-\frac{(24-6.5837)\ln10}{85},
 \quad\text{approximately }[0.302350,0.528206].
```

This rectangular sensitivity calculation carries no joint confidence level. The two span estimates fall inside it centrally. The common-angle count bound exceeds its maximum by **more than 0.0326**. To fit the envelope with the same volume bound, the mean height must be below 16.252 Å, since $f(-0.03764)$ exceeds the envelope and $`h^3=3V(1-c)/[\pi(2+c)]`$. A shift below the measured oxygen range by even a fraction of a molecular layer therefore matters. At the central rates and $B=80$, the gap-based and count-based predictions respectively require $\ell\simeq-2.966$ and $+7.606$. Even the most favorable count-bound and rate-box combination requires $`\ell>1.204`$.

There are important limitations on this comparison.

* The paper's successful size-ratio test uses $225/500=0.45$. It neither determines the angle independently nor measures both free-energy profiles. The SI uses an NVT water film with a free surface, compared with a bulk simulation at 1 bar. Matching the temperature alone does not establish the required common pressure and interaction convention.
* [Atherton, Michaelides & Cox](https://doi.org/10.1063/5.0085750) estimate that different dispersion truncations may inflate this very enhancement by about two decades. [Haji-Akbari, Fig. 6](https://doi.org/10.1063/1.5018303) reports a 3.7606-decade increase in an **early crossing probability** in a partial homogeneous repeat. As separate illustrative reductions of $d_J$ at fixed $B$, these would give 0.480 and 0.531. The second is not a full rate correction. I use both only as sensitivity checks.
* Even the homogeneous reference is sensitive to method. [Gispen et al., Table I, row VII](https://arxiv.org/pdf/2402.13892) give $`50.4\,k_BT`$ by variational umbrella seeding and $`52.8\,k_BT`$ as a reference at 230 K and 1 bar, using different cluster conventions from the clay study. Splicing either number into SI Eq. S5 would leave the prefactors and state matching unresolved.

Thus the kaolinite calculation rejects a **joint set of assumptions** about cap filling, height, volume and rate inversion. It does not prove a numerical error in the actual reversible ice barrier. Determining that error requires a defined interface and independently measured angular profile, plus two matched reversible-work measurements or otherwise calibrated prefactors and homogeneous barrier.

## 2. Exact failure criterion in a localized surface model

Let $`g>0`$ be the bulk free-energy gain per volume of ice and $`\gamma>0`$ the isotropic ice–water tension, common to both systems at the same state. The wall is the plane $z=0$. Its local preference for ice is

```math
 q(x)=\frac{\gamma_{\rm wall,water}(x)-\gamma_{\rm wall,ice}(x)}{\gamma}.
```

It may incorporate reversible binding free energies of groups of sites. It is a *difference*, so strong binding to both phases need not imply a large $q$. The model assumes an additive wall term, local equilibration, partial wetting, no line energy, no elastic strain and no separate precursor phase. It is not a force field for hydroxyls.

For an ice region $E$ in the upper half-space write $V$ for volume, $A$ for free surface area and $D$ for the footprint. The reversible work from the liquid is

```math
 W_q(E)=\gamma\left(A-\int_D q(x)\,dx\right)-gV.
```

Use bounded regular regions with finitely many $C^2$ faces of bounded geometry, meeting transversely along piecewise smooth edges. Disconnected components are allowed. Define $G_q$ as the infimum of the largest work along continuous growth paths from the empty state to unbounded volume. More precisely use a supremum along each path, with continuity in symmetric-difference volume. This includes the highest point measured from the parent phase if there are two maxima. It does not assign an escape time from an intermediate well. For radially nonincreasing wall preference, it equals the maximum of the globally minimized work at each volume. The corresponding bulk radius and barrier are

```math
 R_*=\frac{2\gamma}{g},\qquad G_0^{\rm bulk}=\frac{4\pi}{3}\gamma R_*^2.
```

Write $`F_q=G_q/G_0^{\rm bulk}`$. No rates enter these definitions.

### Main result for sites of arbitrary arrangement

Fix $`-1<c<m<1`$. Outside a disk of radius $`bR_*`$ suppose $q=c$, and inside allow **any measurable** $c\le q\le m$. Set

```math
 T(c,m)=1-\max\left\{c^2,\frac{c^2+cm+m^2}{3}\right\}.
```

If $b^2\le T(c,m)$ then

```math
 \displaystyle F_q=f(c)-\frac{3}{4\pi R_*^2}\int_{\mathbb R^2}(q-c)\,dx. \tag{1}
```

An optimal path has a highest point which is a spherical cap of radius $`R_*`$ and angle $\arccos c$. With strict inequality, its rim is in the background, so the angle can be obtained independently by a Young measurement on the background or by the cap dimensions. The constraint on $b$ is sharp as a guarantee for all these walls. For any $`b^2>T(c,m)`$ the fully active disk violates (1).

Consequently an absolute error tolerance $\epsilon$ in the predicted ratio fails exactly when $`\gamma\int(q-c)>\epsilon G_0^{\rm bulk}`$ in this regime. The classical critical-volume ratio still equals $f(c)$ on this path. Independently resolving even the entire critical cap cannot recover the energy of sites buried under it.

For example take $c=0$, $m=4/5$, $b=1/2$. The threshold is $59/75$. The critical angle is $90^\circ$, directly from $`h=a=R_*`$, and the prediction is $1/2$. A fully active disk gives **$7/20$**, an absolute error of $3/20$. Activating any half of its area at the same contrast and leaving the rest neutral gives $17/40$. An entirely neutral wall gives $1/2$. In the full-disk example even the first inner cap branch never reaches $`R_*`$ before pinning, since $`b<\sqrt{1-m^2}=3/5`$. The pinned radius $`bR_*/\sin\theta`$ decreases up to $90^\circ$, so work continues to rise there. There is only one maximum, on the outer branch.

### Proof of the geometric lower bound

For any $`-1<t<1`$ let $K_t$ be the solid unit ball centered at $-t e_z$ cut by $z\ge0$, of volume $k_t=4\pi f(t)/3$. Then

```math
 A-t|D|\ \ge\ 3k_t^{1/3}V^{2/3}. \tag{2}
```

This is the isotropic Winterbottom inequality. Here are details to make the variational argument explicit.

For positive-volume regular bodies $U,K$ one has $|U+sK|^{1/3}\ge |U|^{1/3}+s|K|^{1/3}$ for $`s>0`$, with set addition. To see this, first prove $|(1-\lambda)U+\lambda K|\ge |U|^{1-\lambda}|K|^\lambda$ for finite unions of boxes from coordinate grids, $`0<\lambda<1`$. For two single boxes apply weighted AM–GM to each side length. Otherwise split a union with more than one grid box along a grid plane into two nonempty subunions. Cut the other set by a parallel plane in the same volume proportions, possible by continuity. Each paired subproblem has fewer boxes in total, since cutting a box gives at most one piece on each side. The paired sums lie on opposite sides of the interpolated plane, so their induction bounds add to the claimed product. Approximate the bodies by interior grids. Finally apply the product inequality to the two bodies normalized separately to volume one, taking $\lambda=s|K|^{1/3}/(|U|^{1/3}+s|K|^{1/3})$. This proves the sum inequality.

Since $0\in K_t$, the added volume of $E+sK_t$ is bounded above to first order by

```math
 s\int_{\partial E}\sup_{y\in K_t} y\cdot n\,dA+o(s)
```

with $n$ the outer normal. Indeed the new layer lies within $O(s)$ of the boundary. On a smooth face Taylor expansion of signed distance from the face gives normal thickness at most $s\sup y\cdot n+O(s^2)$, with normal-coordinate Jacobian $1+O(s)$. The $O(s)$ tubes about the finitely many edges and vertices have volume $O(s^2)$. On the wall the support in direction $-e_z$ vanishes. On free faces it is at most $1-t n_z$. The divergence theorem gives $`\int_{\rm free}n_z\,dA=|D|`$. Comparing with the derivative of the sum inequality proves (2). A translated and scaled $K_t$ on the plane attains equality by direct substitution. Using a full unit ball in free space gives the usual spherical bound by the same argument. Maximizing the bulk sphere work $4\pi\gamma R^2-4\pi g R^3/3$ now gives the quoted bulk quantities.


### An exact formula for graded and stepped patches

For any wall in the stated class, put $`M(t)=\int_{\mathbb R^2}(q-t)_+\,dx`$ for $c\le t\le m$. By (2), at every fixed $`V>0`$,

```math
 W_q(E)\ge L(V,t)
 :=\gamma\{3k_t^{1/3}V^{2/3}-M(t)\}-gV, \tag{3}
```

since $\int_D(q-t)\le M(t)$. If $q$ is radially nonincreasing, including arbitrarily many concentric steps and plateaus, then

```math
 \boxed{\displaystyle
 F_q=\max_{c\le t\le m}
 \left[f(t)-\frac{3M(t)}{4\pi R_*^2}\right].} \tag{4}
```

The right hand side is a lower bound for all arrangements with that distribution of $q$.

**Attainment at every volume.** For a volume- $V$ cap with cosine $t$, let $R=(V/k_t)^{1/3}$ and $S(V,t)=\pi R^2(1-t^2)$ be its footprint area. The derivative of $3k_t^{1/3}V^{2/3}$ in $t$ is $-S(V,t)$. Also $S$ increases strictly with $t$. Indeed $h/a=\sqrt{(1-t)/(1+t)}=u$ decreases, and $V=\pi a^3u(3+u^2)/6$. Since $M$ is convex and continuous, (3) has a unique maximizing $t(V)$ in $[c,m]$. Its one-sided optimality conditions are

```math
 |\{q>t(V)\}|\le S(V,t(V))\le|\{q\ge t(V)\}|.
```

These follow by differentiating the positive part from the right and left, with the upper area infinite at $c$ and the lower area zero at $m$. For a radial nonincreasing field, the centered footprint therefore covers all strictly better points and no strictly worse ones up to null sets. Both inequalities in (3) attain equality for this cap. The maximizer varies continuously with $`V>0`$ by uniqueness, compactness and joint continuity. The caps thus give a continuous path, tending to the empty region at zero volume.

Every path must visit every positive volume. The centered path attains the lower bound $`\sup_V\max_t L(V,t)`$ on its maximum. Taking the supremum over pairs $(V,t)$ allows either order of maximization. For fixed $t$, the maximum over $V$ is at $`V=k_tR_*^3`$, giving (4). In particular each maximizing $`t_*`$ in (4) gives a highest cap along that path with cosine $`t_*`$ and radius $`R_*`$. Indeed at $`V=k_{t_*}R_*^3`$ the pair attains the joint maximum, hence $`t_*=t(V)`$.

At such a cap, writing $\bar q_D$ for the footprint mean,

```math
 f(t_*)-F_q
 =\frac{3M(t_*)}{4\pi R_*^2}
 =\frac34(1-t_*^2)(\bar q_D-t_*). \tag{5}
```

The angle law holds at that maximum exactly when no set of positive area has $`q>t_*`$. At tied maxima one must specify the cap used. For example, for a disk with $(c,m,b)=(-4/5,1/5,4/5)$, (4) maximizes $f(t)-3b^2(m-t)/4$ at $`t_*=-3/5`$. Its derivative is $3(t^2-9/25)/4$ and changes from positive to negative there. The rim is pinned at the step. The measured shape would give $112/125$, but the work ratio is $64/125$.

Equation (4) distinguishes **slope from ratio**. With fixed $\gamma,q$ varying only $g$, the dimensional barrier is the upper envelope of $G_0^{\rm bulk} f(t)-\gamma M(t)$. Where it is differentiable in $G_0^{\rm bulk}$ its derivative is $`f(t_*)`$, because the maximizing line touches from below. The ratio can differ by (5). A temperature series also changes other parameters in general.

### Proof of (1), sharpness and range at fixed angle

First fill the entire disk at $m$ and call this wall $Q$. Equation (4) becomes the maximum of $f(t)-3b^2(m-t)/4$. The background value $t=c$ maximizes exactly if for every $`c<t\le m`$

```math
 b^2\le\frac{4(f(c)-f(t))}{3(t-c)}
       =1-\frac{c^2+ct+t^2}{3}.
```

The infimum on the right is the smaller endpoint value, including the limit at $c$, by concavity in $t$. This gives exactly $T(c,m)$. If the condition fails then a larger value occurs, proving sharpness.

For an arbitrary arrangement inside the disk, let $I=\int(q-c)$ and $I_Q=\int(Q-c)$. The lower bound (3) at $t=c$, $`V=k_cR_*^3`$, gives $`G_q\ge G_0^{\rm bulk} f(c)-\gamma I`$. On the centered optimal path for $Q$ we have pointwise

```math
 W_q(E)=W_Q(E)+\gamma\int_D(Q-q)
 \le W_Q(E)+\gamma(I_Q-I).
```

Under the threshold condition this gives the matching upper bound. At the background critical volume the path's cap covers the disk because $b^2\le T(c,m)\le1-c^2$. It attains the maximum with the claimed geometry. In fact on a neighborhood of that volume for strict inequality it minimizes work at each volume by the same $t=c$ lower bound. This argument neither assumes circular individual sites nor constrains competitors to spherical shapes.

There is a sharp consequence if only the background angle and an upper bound $m$ on preference are known. Among walls $c\le q\le m$ having an optimal path with a highest cap of radius $`R_*`$ and cosine $c$, the exact attainable range is

```math
 \boxed{\displaystyle
 \max\left\{f(m), f(c)-\tfrac34(1-c^2)(m-c)\right\}
 \le F_q\le f(c).} \tag{6}
```

Comparison with the two uniform walls gives the outer bounds $f(m), f(c)$. Evaluating the work of the specified cap bounds its possible gain by $`\gamma\pi R_*^2(1-c^2)(m-c)`$. Conversely varying the full-disk $b^2$ from zero to $T(c,m)$ in (1) sweeps precisely (6), by the secant identity above. The endpoint may be a tie. For a rim strictly outside all sites the same endpoints are sharp as limits. No angle-only prediction can distinguish these examples.

## 3. A sufficient condition for accuracy on dense patterns

Now allow the whole plane to be active. Use the same work functional and path class. Tile the wall by squares of side $L$, each with the **same mean** $c$ of $q$, and assume $`-1<q_-\le q\le q_+<1`$. The pattern within a square is arbitrary and may vary between squares. This includes periodic walls tiled by complete periods. Here $c$ is obtained from the two mean wall energies and $\gamma$. It corresponds to a macroscopic Young angle, independent of barrier fitting. It need not be the tangent at an individual site.

Define

```math
 \delta=1-\max(|q_-|,|q_+|),\qquad
 K=\frac{(q_+-q_-)L}{2\sqrt2},\quad
 \eta=\frac{3K}{\delta^2 R_*},\qquad
 a_0=\frac{3K\sqrt{1-c^2}}{2R_*}.
```

Then

```math
 \boxed{\displaystyle
 f(c)\frac{1-2\eta}{1+\eta}
 \ \le F_q\le\
 f(c)+a_0+\frac{a_0^2}{12 f(c)}.} \tag{7}
```

One may also intersect with $`[f(q_+),f(q_-)]`$ by comparison. Thus for fixed partial-wetting contrast the worst error vanishes at least linearly in $`L/R_*`$. The constants deteriorate near complete wetting or drying. For instance with $q_\pm=\pm1/2$, $c=0$, $`L/R_*=10^{-3}`$ the bound gives $`0.49366<F_q<0.50054`$. This scale ratio illustrates a sufficient condition, with no claim that molecular nuclei in the cited studies satisfy it.

**Discrepancy of a footprint.** For any regular planar set $D$ of perimeter $P(D)$,

```math
 \left|\int_D(q-c)\right|\le K P(D). \tag{8}
```

To prove this, on a cell with local coordinates $x,y\in[0,L]$ set $`p(y)=L^{-1}\int_0^L q(x,y)\,dx`$. Use the vector field

```math
 U=\left(\int_0^x(q(s,y)-p(y))\,ds,\ \int_0^y(p(s)-c)\,ds\right).
```

Its normal component vanishes on cell edges and its divergence is $q-c$. Each component is bounded in magnitude by $`(q_+-q_-)L/4`$, since an integral up to $x$ of a function minus its interval mean equals $x(L-x)/L$ times the difference of the two subinterval means. The fields therefore combine to a global field of norm at most $K$ with the required distributional divergence. Equivalently integrate against smooth test functions cell by cell using one-dimensional integration by parts. Smooth by convolution with a nonnegative unit-mass kernel, use the divergence theorem, and pass to the limit in the integral over $D$ by local integral convergence. This proves (8) even for bounded measurable $q$.

**Upper bound.** Follow caps at cosine $c$ with $`R=xR_*`$. By (8) their normalized work is at most

```math
 f(c)\,[1-(2x+1)(x-1)^2]+a_0 x .
```

For $0\le x\le1$ this is at most $f(c)+a_0$. For $x\ge1$ bound $2x+1$ below by 3 and complete the square. This gives the upper side of (7).

**Lower bound allowing irregular footprints.** Every path reaches $`V=k_cR_*^3`$. Fix any region at that volume and put $S=A-\int_D q$. Let $D_z$ be its horizontal slice at height $`z>0`$, $P_z$ its perimeter, $A_z$ the free area between 0 and $z$, and $V_z$ the volume above $z$. For almost every $z$,

```math
 |D\mathbin{\triangle}D_z|\le A_z,\qquad
 V-V_z\le zA,\qquad \int_0^z P_u\,du\le A_z .
```

Indeed the differing vertical lines must cross the lower free surface. Each slice projects beneath free surface because the region is bounded. The last inequality follows by slicing the free faces by height, whose tangential gradient has norm at most one. Explicitly, on regular levels the area element is arc length times $du/|\nabla_{\rm face}z|$, and horizontal parts can only add area. Edges and exceptional levels do not affect these inequalities.

Paying for the change of footprint up to $z$ uses at most $(1-\delta) A_z$ of the lower area. Apply (8) on the new footprint, then (2) to the upper region translated down to the plane. This yields

```math
 \begin{aligned}
 S &\ge (A-A_z)-c|D_z|+\delta A_z-KP_z\\
   &\ge 3 k_c^{1/3} V_z^{2/3}+\delta A_z-KP_z\\
   &\ge 3 k_c^{1/3} V^{2/3}-3zA/R_*+\delta A_z-KP_z .
 \end{aligned}
```

The last step uses $`(V_z/V)^{2/3}\ge V_z/V`$. If $K=0$ the wall is uniform. Otherwise average in $z$ with exponential density $\rho(z)=(\delta/K)e^{-\delta z/K}$. The two roughness terms have nonnegative combined mean, since

```math
 \delta\int_0^\infty \rho(z) A_z\,dz
 \ge\delta\int_0^\infty P_u e^{-\delta u/K}\,du
 =K\int_0^\infty \rho(u)P_u\,du .
```

Thus $`S\ge 3k_c^{1/3}V^{2/3}-3AK/(\delta R_*)`$. Projection gives $|D|\le A$, so $S\ge\delta A$. Substitution gives $(1+\eta)S\ge3k_c^{1/3}V^{2/3}$. At the chosen volume the uniform surface work before subtracting bulk work is $3 f(c)G_0^{\rm bulk}$ and $gV=2 f(c)G_0^{\rm bulk}$. This proves (7) without assuming a smooth contact perimeter at the wall or any cap constraint on competing paths.

## 4. Relation to the proposal and reproducibility

* [Sosso et al., review, §§ I.1.3 and II.4.2](https://arxiv.org/html/1611.06456) discuss microscopic angular ambiguity and water–surface specificity. Section 1 here quantifies that ambiguity on one hydroxylated face. It cannot set a universal threshold in OH density, ion charge or adsorption energy.
* [Sulantay Vargas, Hussain & Haji-Akbari, Table VI, Figs. 10–11 and conclusions](https://arxiv.org/pdf/2510.01420) study a Lennard-Jones liquid. They report geometric versus rate-fit factors of about 0.901 versus 0.917 on the checkerboard and 0.830 versus 0.382 on the uniform surface. Their main success criterion is temperature dependence of rates. Their two pressure conventions and fitted coefficients do not give a matched ice barrier test. Equation (5) does not explain the sign of every discrepancy in those simulations and is not asserted for a periodic checkerboard.
* [Valencia & Lipowsky, §§ 2–3](https://doi.org/10.1021/la0354741) already treat circular domains, pinning and double barriers for vapor condensation. [The Winterbottom minimality result](https://doi.org/10.1007/s00010-024-01122-9) supplies the uniform-wall geometric background. The contribution here beyond a two-zone cap calculation is the scalar envelope for graded profiles with unrestricted shape competition in the stated class, the sharp transfer to arbitrary arrangements inside a disk, the fixed-angle range, a quantitative fine-pattern bound and the independent geometric audit. The two-zone mechanism is prior work.

**Verification.** Run `python3 verify_all.py` for the offline arithmetic checks. They use explicit failures, rational bounds for $\pi$ and $\ln10$, Taylor bounds for angle brackets and negative controls. The optional `python3 verify_all.py --audit-pdf` also checks the digitization if a copy of the [source PDF](https://arxiv.org/pdf/1611.06266) is available as `source_kao.pdf` in the working directory. The SHA-256 of the copy used was `d8d48ed3ec14cbdc64ababd6789d45cbc2429511f493521f1c0d1a7f741e6f77`. The audit checks the vector paths in object 241 and the two losslessly compressed image arrays. The ordinary run uses the recorded numbers and needs no PDF or network.

As a separate check of (4) for a disk, measure lengths in $`R_*`$ and energies in $G_0^{\rm bulk}$. On the inner and outer free branches stationary curvature radii are 1 when feasible. On the pinned branch the normalized work at height $h$ is

```math
 \frac34\left[b^2+h^2-mb^2-\frac{h(h^2+3b^2)}{3}\right].
```

Its stationary heights are $1\pm\sqrt{1-b^2}$ when real and in the pinned interval. The work as a function of volume has matching derivatives at the joins, since on each branch $dW/dV=2\gamma/R-g$ in physical units (by differentiation of the cap formulas). Thus the verifier can compare the feasible stationary values with (4) and with the threshold equivalence, all exactly on a rational grid. The verifier also checks the numerical bounds in (7). The continuous assertions follow from the proofs above.

**STATUS: PARTIAL**

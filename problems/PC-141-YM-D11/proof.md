# Roadmap Target

| Roadmap field | Details |
|---|---|
| **Collection** | [Yang–Mills (PC-141)](https://openrsi.foundation/openrsi-physics/#yang-mills) |
| **Track** | Track D · Continuum limit and identification |
| **Block** | [YM-D11 · 4D positive-flow-time Wilson observables](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D11/) |
| **Theory and regime** | Four-dimensional $SU(2)$ on a fixed periodic four-torus, with the defining Wilson action. Along the YM-D6 weak-coupling trajectory, the half-trace coupling $\beta$ grows logarithmically in $1/a$ as the mesh $a$ tends to zero. Physical flow time $`\tau>0`$ stays fixed. |

**[Exact roadmap prompt](https://openrsi.foundation/openrsi-physics/data/yangmills.json)**

> On a selected physical four-torus of the $SU(2)$ family of YM-D6, run the defining-action Wilson gradient flow to physical flow time $`\tau>0`$, that is lattice time $\tau/a^2$. For a smooth contractible circle and closed nearest-neighbor approximations converging uniformly in parametrization with uniformly bounded physical length, prove that normalized defining Wilson-loop expectations of the flowed field converge, independently of the approximations.

**Roadmap contribution criterion**  
Prove positive-flow-time regularity and tightness for the Wilson measures.

**Partial result for expert review.** For the Wilson measures, the estimates give approximation independence and path tightness on a spatial scale of $\beta^{1/4}$ lattice steps and time windows of order $\beta^{1/2}$ lattice time units. The corresponding physical length $a\beta^{1/4}$ tends to zero.

**What remains open.** For a circle of fixed physical size, the argument still needs control of the flowed energy near the circle and convergence of one reference approximation’s expectation along the full YM-D6 mesh sequence.

---

# Local regularity of the four-dimensional SU(2) Wilson flow along a loop

## 1. Results and scope

This paper uses only finite periodic lattices, quaternion multiplication, and a stopped nearest-neighbor walk. No continuum construction or gauge fixing enters the estimates.

Use the torus of side one, measuring physical lengths in units of the chosen side and physical times in units of its square. Thus $a=1/N$, the vertices have labels $x\in(\mathbb Z/N)^4$, and dimensionless lattice time is $s=t/a^2$. Write $U_e(s)$ for the link variable, $H_p(s)$ for the plaquette, and

```math
 f_p=|1-H_p|,\qquad
 E(s)=\sum_p (1-\mathrm{sc}H_p(s))=\tfrac12\sum_p f_p(s)^2 .
                                                                  \tag{1}
```

Here $\mathrm{sc}$ denotes half the defining trace of a unit quaternion and the norm is the Euclidean chord norm. Count each unoriented plaquette once. Write $G_e$ for the left gradient of $E$ as in section 2. The Wilson flow is $`\dot U_e=-G_e U_e`$. A dot denotes differentiation in $s$. Let $W_a(c,t)$ be the random normalized trace on a closed lattice path $c$ at lattice time $t/a^2$.

### 1.1 A deterministic local estimate

Use the maximum norm for lattice cubes. The base vertex of a positive link or positive coordinate plaquette indexes that cell. Write $E_B$ for (1) restricted to plaquettes with base in $B$. For an integer $128\le R\le N/16$, a lattice center $z$ and $`s_*\ge R^2`$, put

```math
 Q_R=B_R(z)\times[s_*-R^2,s_*],\qquad B_R(z)=\{x:|x-z|_\infty\le R\}.
```

Use the same definition for real radii. Every initial configuration satisfies the following local estimate.

```math
 \sup_{s_*-R^2\le s\le s_*} E_{B_R(z)}(s)\le\epsilon_*=2^{-44}
 \quad\Longrightarrow\quad
 \begin{cases}
 f_p\le 2^{14}/R^2&\text{in }Q_{R/2},\\
 |G_e|\le 2^{56}/R^3&\text{in }Q_{R/4}.
 \end{cases}                                                      \tag{2}
```

The constants are deliberately conservative. Both estimates are uniform in the number of lattice sites. Neither a smooth interpolating connection nor a bound on the field outside the cylinder is required.

**Consequence on the physical Wilson family.** Section 7.4 proves an unconditional, shrinking-scale version of approximation independence and joint positive-time tightness. For a deterministic rectifiable curve on the scale of $\beta^{1/4}$ lattice steps, all bounded-length approximations in those rescaled units agree in probability, simultaneously over a time window of order $\sqrt\beta$ lattice time about a fixed positive physical time. The proof also gives a box estimate at each site with an explicit failure-probability dependence on the box size. On the logarithmic trajectory these lengths grow in lattice units but shrink in physical units. The curve in the question has **fixed** physical size.

### 1.2 A probability bound for all approximations at once

Assume the initial law is invariant under lattice translations. This includes the periodic Wilson law at every bare coupling. Let $\Gamma$ be a fixed rectifiable parametrized closed curve of length $\ell$ and let $`I=[t_0,t_1]`$ with $`t_0>0`$, allowing $`t_1=t_0`$. Let $M$ bound physical path lengths. Fix

```math
 0<r\le\min(1/64,\sqrt{t_0/2}),\qquad a\le r/2048,\qquad K>0.
```

There is an event with failure probability at most

```math
 \Pr\{E(t_0/(2a^2))>K\}
       +C(1+\ell)K\left(r^3+\sqrt{t_1-t_0}\,r^2\right)             \tag{3}
```

on which the following holds **simultaneously**. If $c,c'$ have physical length at most $M$, both are within $\delta$ of $\Gamma$ uniformly in parametrization, and $d=\delta+a\le r/1024$, then for every $t,t'\in I$,

```math
 |W_a(c,t)-W_a(c',t')|
 \le C(1+M)\left(\frac{d}{r^2}+\frac{|t-t'|}{r^3}\right).          \tag{4}
```

The path distance uses the torus maximum norm and linear traversal of the step edges. $C$ denotes an absolute finite constant, allowed to increase. The exceptional event does not depend on a list of approximations or on their number. In particular the statement handles paths chosen after seeing the field, provided they obey the stated geometric bounds. A local version in section 6 avoids a global action hypothesis.

An immediate sufficient condition for approximation independence in probability, uniformly in $I$, is tightness of just the scalar family

```math
                   \{E(t_0/(2a^2))\}_{a\downarrow0}.             \tag{5}
```

No uniform expectation bound is needed. Under (5) the random loop paths are tight in $C(I)$ and all approximations agree in every subsequential limit. At a single time, tightness of $E(t/a^2)$ itself suffices for comparing two deterministic paths by a simpler argument in section 7. Convergence of one reference expectation at that time then suffices for convergence of all.

**What remains open.** We do not derive (5) for the selected YM-D6 Wilson laws. Nor do we prove uniqueness of the limit of a reference circle along that family. The unconditional inequalities below and explicit stationary examples distinguish these issues. The examples in section 8 solve the Wilson flow exactly but their initial laws are not Wilson Gibbs measures.

## 2. Lattice calculus

### 2.1 Normalization and divergence

Identify $SU(2)$ with unit quaternions. For imaginary quaternions use the Euclidean inner product, so $\mathrm{sc}(AB)=-A\cdot B$ on that subspace. Write $\mathrm{Ad}_U A=UAU^{-1}$. Positive links are independent coordinates and $`U_{\bar e}=U_e^{-1}`$ denotes orientation reversal. For an oriented link $e$ of a plaquette $p$, let $H_{p,e}$ start with $e$ and go around $p$ in the corresponding direction. A left variation $\exp(vA)U_e$ gives the gradient

```math
 G_e=\sum_{p\ni e}\mathrm{Im}H_{p,e},\qquad
 G_{\bar e}=-\mathrm{Ad}_{U_e^{-1}}G_e,\qquad
 \dot E=-\sum_{e>0}|G_e|^2.                                     \tag{6}
```

Indeed $`-\mathrm{sc}(A H_{p,e})=A\cdot\mathrm{Im} H_{p,e}`$. The orientation rule follows by inversion, and the last identity is the chain rule. The vector field on a finite product of compact groups is smooth and complete. This normalization corresponds to the usual action $4 E/g_0^2$ with metric $-2\mathrm{Tr}(AB)$ on the defining anti-Hermitian generators and flow multiplier $g_0^2$. In this metric an imaginary unit has squared length four. Thus the two factors four cancel. A convention multiplying the flow by a fixed constant just rescales $t$.

Gauge invariance at a vertex gives the exact identity

```math
                    \sum_{e:\,\mathrm{tail}(e)=x}G_e=0,          \tag{7}
```

where the sum is over eight directed links. It follows either by differentiating a vertex gauge or by cancellation of each incident plaquette between its two outward orientations. In estimates write $`g_e=|G_e|`$, so $0\le f_p\le2$ and $0\le g_e\le6$.

### 2.2 The plaquette inequality

For each of six positive coordinate orientations regard $f_p$ as a function of the base $x$. Use

```math
 \Delta v(x)=\sum_{\nu=\pm1,\ldots,\pm4}\big(v(x+\hat\nu)-v(x)\big).
```

For a cell based at $x$, let $`f_*,g_*`$ denote the maxima over all respective positive cell types at bases within lattice distance two in maximum norm at the same time. We will show

```math
   (\partial_s-\Delta)f_p\le64 f_*^2,\qquad
   (\partial_s-\Delta)g_e\le48 f_* g_* .                          \tag{8}
```

These are scalar inequalities for each orientation, with its own eight translates in the Laplacian. At zeros they hold for the upper right derivative. All norms are locally Lipschitz in time, so the integrated versions hold as well.

Take a plaquette product $`H=U_1U_2U_3U_4`$, cyclically oriented. Write $`P_i=U_1\cdots U_{i-1}`$ for the prefix. Then

```math
       \dot H=-\left(\sum_{i=1}^4\mathrm{Ad}_{P_i}G_i\right)H .
```

Its own contribution in the parentheses is $4\mathrm{Im}H$. Each of the four coplanar neighboring squares contributes one imaginary vector of norm at most the chord of that neighbor. There remain four cubes, obtained by a signed step normal to the square in either of two directions, with four side contributions per cube.

For one such cube let $K_i$ be the connector from base corner $i$ to its translated corner, $U_i'$ the translated boundary link and $`V_i=K_i U_i' K_{i+1}^{-1}`$ with cyclic indices. Set $`V=V_1V_2V_3V_4`$. Define the transported side holonomies $`S_i=P_i U_i V_i^{-1}P_i^{-1}`$. Direct cancellation gives the ordered identity

```math
                 S_4 S_3 S_2 S_1=H V^{-1}.                       \tag{9}
```

The **reverse order** is essential. The sum of imaginary parts of $S_i$ is exactly the side contribution of this cube. For any unit quaternion factors $D_i$, the difference between $`\prod_i D_i-1`$ and $`\sum_i(D_i-1)`$ has norm at most $`\sum_{i<j}|1-D_i||1-D_j|`$, by telescoping prefixes and using multiplicativity of the norm. Apply this first to the four factors of (9), then to $HV^{-1}$. We obtain

```math
 \left|\sum_i\mathrm{Im} S_i-\mathrm{Im}H+
                                  \mathrm{Im} V\right|\le 7 f_*^2.
```

The four cubes supply another $4\mathrm{Im} H$ and the four normal translates, up to an error of norm at most $`28f_*^2`$. Also

```math
 |(\mathrm{Im} H)H-(H-1)|
 \le |\mathrm{Im}H|\,|H-1|+|1-\mathrm{sc}H|
 \le \tfrac32 f_p^2.
```

Thus $\dot H=-8(H-1)+B$, where $|B|$ is at most the sum of the eight neighboring chords plus $40 f_*^2 $. Taking the upper derivative of the norm of$-H-1$ proves the first inequality in (8), with room to spare.

### 2.3 The link force inequality

Write $e$ for a positive step $\mu$ from $x$ to $y$. For a transverse signed direction $\nu$, the corresponding plaquette is $`H=U_e U_d U_{e'}^{-1} U_b^{-1}`$, with $b,d$ the $\nu$ steps from $x,y$, and $e'$ the translate of $e$ by $\nu$. The exact derivative is

```math
 -\dot H=\left(G_e+\mathrm{Ad}_{U_e}G_d
          -\mathrm{Ad}_{H U_b}G_{e'}-\mathrm{Ad}_{H}G_b\right)H .
                                                                  \tag{10}
```

Replacing the rightmost factor $H$ by 1 costs at most $4 f_*g_*$. Removing the two adjoints by$-H$ costs at most $4 f_*g_*$ more, using $|\mathrm{Ad}_H v-v|\le 2|H-1||v|$. The remaining expression is imaginary.

Sum over the six signed transverse directions and take imaginary parts. The six $G_e$ terms and six transported $-G_{e'}$ terms produce the transverse differences. By (7), the other terms sum exactly to

```math
       2G_e-\mathrm{Ad}_{U_e}G_{y,\mu}
            -\mathrm{Ad}_{U_{x,-\mu}}G_{x-\hat\mu,\mu}.
```

Indeed summing the $d$ links omits the forward and backward longitudinal steps at $y$. The omitted backward step, transported by $U_e$, gives $-G_e$ before the subtraction. At $x$ use the same identity for $b$ with the opposite sign. Thus $-\dot G_e$ equals $8G_e$ minus the eight transported translates, with error at most $48 f_*g_*$. Orthogonality of the transports proves (8). The argument uses the divergence identity of the force, without assuming a divergence condition on the link variables.


## 3. A stopped-walk estimate and the curvature bound

### 3.1 Elementary heat facts

Let $X_v$ be the continuous-time walk on $\mathbb Z^4$ with jump rate one in each of the eight signed directions. Its generator is $\Delta$. For displacement from its start and first exit to maximum distance $d$ (a positive integer),

```math
 \Pr(\sigma_d\le u)\le 8u/d^2,\qquad
 \|p_u\|_{\ell^2(\mathbb Z^4)}\le4/u,\quad u>0,                    \tag{11}
```

where $p_u$ is the free kernel. The first estimate follows by stopping the martingale $`|X_v-X_0|_2^2-8v`$ at $\sigma_d\wedge u$. For the second, in one dimension the characteristic function is $\exp(-2u(1-\cos\theta))$ by independent Poisson jumps. Fourier inversion bounds each transition probability by $(2\pi)^{-1}\int_{-\pi}^{\pi}\exp(-4u\theta^2/\pi^2)d\theta\le2/\sqrt u$. The four coordinates are independent. Use $`\sum p_u^2\le\|p_u\|_\infty`$.

On a box lifted injectively from the torus, if a nonnegative function $v$ satisfies $(\partial_s-\Delta)v\le A$ for a constant $A$ at the sites before stopping, then from a central point $(x,s)$ we have

```math
 v(x,s)\le
   \mathbb E_x v(X_{\sigma_d\wedge u},s-\sigma_d\wedge u)+Au.    \tag{12}
```

This follows by integrating the walk generator applied to the time-reversed test, whose drift is at least $-A$. For Lipschitz time dependence it follows directly by integrating the finite killed forward equations and collecting the outward boundary terms, using the almost-everywhere derivative. On the event of no exit, the expectation at time $u$ is at most $(4/u)$ times the spatial $\ell^2$ norm on the box at time $s-u$, by free-kernel domination and (11). We always lift before using (11), so there is no long-time torus correction.

### 3.2 Curvature

Suppose the premise of (2) holds. Write

```math
 \rho(x,s)=\min(R-|x-z|_\infty,\sqrt{s-(s_*-R^2)}).
```

Maximize $\rho^2 f_p$ over all coordinates, orientations and times of the compact cylinder. Suppose the maximum exceeds $4096$. At a maximizer write $\rho$ for its distance parameter and $h$ for its positive chord. Since $h\le2$, $`\rho> 45`$. Take

```math
   \eta=2^{-14},\qquad u=\eta/h,\qquad d=\lfloor\rho/4\rfloor.
```

Then $d\ge\rho/8$, $u\le \rho^2/2$, and for the walk through its stopping boundary and all bases within two steps the distance parameter is at least $\rho/2$. Indeed the spatial loss is at most $d+2\le\rho/2$ and the time loss is at most $u$. Thus all local chords are at most $4h$. The first inequality of (8) has source at most $1024 h^2$ on this walk for the fixed maximizing orientation.

Splitting (12) on exit and applying the energy hypothesis to the $\ell^2$ norm at the free terminal time gives

```math
 h\le 4h\frac{8u}{d^2}+\frac{4\sqrt{2\epsilon_*}}{u}
                                    +1024 h^2 u .
```

After division by $h$, the right side is at most

```math
 \frac{2048\eta}{4096}+\frac{4\sqrt{2\epsilon_*}}{\eta}
                                     +1024\eta<1 .                \tag{13}
```

This contradiction gives $\rho^2 f_p\le4096$ everywhere. On $Q_{R/2}$ we have $\rho\ge R/2$, proving the first conclusion of (2).

## 4. Dissipation in a box and the force bound

Let $`b_e=\sum_{p\ni e} f_p`$ for positive links. Then $`g_e\le b_e`$ and

```math
     \sum_{e>0} b_e^2\le6\sum_{e>0}\sum_{p\ni e} f_p^2=48 E.       \tag{14}
```

Restriction to a link set permits the same estimate with only incident plaquettes. For $0\le\chi\le1$ on base vertices use $`\chi_e,\chi_p`$ for its values at positive link and plaquette bases. Suppose $`|\chi_e-\chi_p|\le D`$ on incident pairs, and put $`E_{\chi^2}=\tfrac12\sum_p \chi_p^2 f_p^2`$. The exact weighted derivative is

```math
 \dot E_{\chi^2}=-\sum_{e>0}\chi_e^2 g_e^2
    -\sum_{e>0}\sum_{p\ni e}(\chi_p^2-\chi_e^2)
                       \langle G_e,\mathrm{Im}H_{p,e}\rangle.  \tag{15}
```

Indeed in differentiating each square the orientation can always be chosen to start with the positive link under variation. With $`|\chi_p^2-\chi_e^2|\le2\chi_e D+D^2`$, the error at $e$ is at most
$`\tfrac12\chi_e^2 g_e^2+3D^2 b_e^2`$ by the elementary square inequality and $`g_e\le b_e`$. Only links touching a nonzero weight need be included.

In the situation of (2) take $\chi=1$ on $B_{R/2}$, zero beyond $B_{3R/4}$, linear in the distance in between. Incident positive bases differ by at most one, so $D=4/R$ works. All faces used after applying (14) are in $B_R$ since $R\ge128$. Integrate (15) for the whole time window and use the energy bound. We obtain

```math
 \int_{s_*-R^2}^{s_*} \sum_{e:\,\mathrm{base}(e)\in B_{R/2},\,e>0}
       g_e(s)^2\,ds
 \le (2+2\cdot3\cdot16\cdot48)\epsilon_*\le1.                    \tag{16}
```

Now maximize $\rho^3 g_e$ on $Q_{R/2}$, with the definition of $\rho$ from section 3 using radius $R/2$ and the corresponding starting time. At the maximum write $h=g_e$. If $`\rho<16`$ then $\rho^3 h\le 6\cdot16^3$. Otherwise use $d=\lfloor\rho/4\rfloor$ and

```math
             u=\theta\rho^2,\qquad \theta=2^{-30}.
```

On this stopped box for backward times at most $u$ the same margin argument gives $`g_*\le8h`$ and section 3 gives $`f_*\le2^{14}/R^2`$. Apply (12) for each terminal duration $v\in[u/2,u]$ and average with uniform measure on that interval. By (16) and Cauchy–Schwarz the no-exit term is at most $(8/u)\sqrt{2/u}$. Consequently

```math
 h\le \left(4096\theta+384\cdot2^{14}\theta\right)h
             +12u^{-3/2}.                                        \tag{17}
```

The bracket is below $1/2$, so $`\rho^3h\le24\theta^{-3/2}<2^{50}`$. This covers the small $\rho$ case as well. On $Q_{R/4}$ one has $\rho\ge R/4$, giving the second conclusion of (2). This step uses time-integrated dissipation rather than a time derivative bound on the initial data.

## 5. A tube around the curve

The argument below controls a whole time interval without a union over time steps. We use translation invariance but no independence, mixing or gauge symmetry of the law.

### 5.1 The localized energy maximum

Fix $`s_b=t_0/(2a^2)`$, let $`\mathcal A=\{E(s_b)\le K\}`$ and write $`\mathbb E_{\mathcal A}X=\mathbb E[\mathbf 1_{\mathcal A}X]`$ without normalization. For all $s\ge s_b$, $E(s)\le K$ on $\mathcal A$, and the entire later integral of $`\sum_e g_e^2`$ is at most $K$. For a deterministic vertex set $B$ with volume fraction $v_B=|B|/N^4$, translation invariance of the evolution and $\mathcal A$ gives

```math
 \mathbb E_{\mathcal A} E_B(s)\le v_B K,\quad
 \mathbb E_{\mathcal A}\!\int_{s_b}^{\infty}\sum_{e\in B}g_e^2\,ds\le v_B K,
 \quad \mathbb E_{\mathcal A}\sum_{e\in B} b_e^2(s)\le48v_B K.       \tag{18}
```

The link sums are over the four positive types at bases in $B$. No equality between different directions is required.

Let $R=\lfloor r/a\rfloor$ and take a cutoff equal to one on $B_R(z)$, zero beyond $B_{2R}(z)$ and linear between. Here $D=1/R$. In (15) drop the negative term but retain the product $`g_e b_e`$ in the error using $`|\chi_p^2-\chi_e^2|\le2/R`$. Only links with bases in $B=B_{2R+2}(z)$ contribute. For $`s_b\le u_0\le u_1`$, (18) and Cauchy–Schwarz over probability, links and time give

```math
 \mathbb E_{\mathcal A}\sup_{u_0\le s\le u_1}E_{B_R(z)}(s)
 \le v_B K\left(1+\frac{2\sqrt{48}}R\sqrt{u_1-u_0}\right).       \tag{19}
```

The initial term uses the weighted energy at $u_0$. In particular we have used the same globally finite dissipation throughout the interval.

### 5.2 Covering and scaling

Use $`u_0=t_0/a^2-R^2`$ and $`u_1=t_1/a^2`$. Then $`u_0\ge s_b`$. The right side of (19) is at most $`CK(r^4+r^3\sqrt{t_1-t_0})`$ since $v_B\le (5r)^4$ and $R\ge r/(2a)$. Choose lattice centers by subdividing $\Gamma$ into arcs of length at most $r/64$ and rounding their starting points to vertices. There are at most $1+64\ell/r$ centers, using one for a constant loop. Each point of the curve is within $r/32$ of a center.

For each center require

```math
             \sup_{u_0\le s\le u_1}E_{B_R(z)}(s)\le\epsilon_* .     \tag{20}
```

Markov applied to (19), the union bound and the cost of $\mathcal A^c$ yield (3). On the event (20) for all centers, (2) applies at every terminal time $`s_*=t/a^2`$, $t\in I$. Every base within physical distance $r/16$ of $\Gamma$ is within $`3r/32<aR/4`$ of one center. Thus simultaneously on this tube,

```math
             f_p\le C a^2/r^2,\qquad
             g_e\le C a^3/r^3 \quad(t\in I).                      \tag{21}
```

The estimates also hold on loops with repeated edges. No path-dependent exceptional event has been introduced.


## 6. From tube control to loop paths

### 6.1 A discrete ribbon with a length bound

We give the geometry explicitly to allow arbitrary detours, stalls, backtracks and repeated traversals. Distances in this paragraph are physical. Denote a vertex-to-vertex transport by its product in path order. Partition the common parameter interval by the **sum** of the two traversed arclengths in pieces of at most $d=\delta+a$. There are at most $1+2M/d$ pieces, since the arclength functions of these finite piecewise edge traversals are continuous. At each cut mark the most recent vertex occurrence on each path, taking the exact start and end vertices at the endpoints. Consecutive marks on either path have intervening path length at most $d+a\le2d$. Occurrences, not just locations, are marked in order.

The two marks at each cut are at maximum distance at most $2\delta+2a=2d$. Join them by a shortest coordinate path of length at most $8d$, using the same connector at the start and finish. Between two successive cuts the two subpaths and two connectors form a word of length at most $20d/a$ steps. It lifts to a closed word in $\mathbb Z^4$ because its physical length is less than one. Sort its signed steps into coordinate groups by adjacent transpositions of different axes and cancel inverse pairs. The net displacement on every axis vanishes. This requires at most $(20d/a)^2$ elementary square moves and free reductions. Each word produced stays within physical distance $20d$ of the initial marked point by the length bound. Each square used has its corners on the words before and after a swap. All these bases lie within $r/16$ of the curve since $d\le r/1024$. This controls the location of the filling even when the paths intersect themselves.

Each transposition changes a product by chord distance exactly $f_p$ for its square, independent of the prefix and suffix by bi-invariance. Consequently the difference between the two normalized traces is bounded by a sum of chords over a list of at most

```math
                400(d^2+2M d)/a^2                               \tag{22}
```

plaquette occurrences. To concatenate the comparisons, insert at each cut the connector and its inverse. The initial connector conjugates the full second transport, preserving its scalar part. Both taking the scalar part and multiplying on either side by unit quaternions are nonexpanding. This proves the spatial term of (4) using (21).

For a fixed path, differentiation of the ordered product and (6) bound the absolute physical-time derivative of its scalar part by $`a^{-2}\sum_{e\text{ traversed}}g_e`$, counting multiplicities. On the tube this is at most $C M/r^3$ for each path since there are at most $M/a$ traversals. Integration gives (4). The deterministic assertion compares fixed spatial words at two times. A path selected from the field can be kept fixed in this comparison even though the selection itself need not be differentiable.

### 6.2 A local alternative to (5)

The deterministic proof requires just (20). Under translation invariance it suffices, for example, that

```math
 \lim_{r\downarrow0}\frac1r\limsup_{a\downarrow0}
 \Pr\left\{\sup_{t_0/a^2-R^2\le s\le t_1/a^2}
               E_{B_R(0)}(s)>\epsilon_*\right\}=0,
 \qquad R=\lfloor r/a\rfloor.                                    \tag{23}
```

Indeed the number of required translates is at most $1+64\ell/r$. This is a condition on a single physical box with its full time window. It does not require an expectation or a tail bound on energy outside that box. The global sufficient condition (5) is used directly through (3), with one truncation for the whole tube. We do not need to deduce (23) from (5).

### 6.3 Consequences under either tightness input

Fix a failure tolerance. Under (5), first choose $K$ to make the first term of (3) small, then choose $r$ to make the other term small. Under (23) choose $r$ directly. Finally take the mesh sufficiently small that $d\le r/1024$ and $d/r^2$ is small for the given approximations. We get

```math
 \sup_{t\in I}|W_a(c_a,t)-W_a(c'_a,t)|\longrightarrow0
                   \quad\text{in probability and in every finite }L^p,\ p\ge1.
                                                                  \tag{24}
```

Boundedness by two gives the $L^p$ conclusion. The same estimates apply to the supremum over all allowed word pairs for any prescribed $\delta_a\to0$ since the set of words on a fixed lattice with a length bound is finite. The set of paths may have arbitrarily many parametrizations, but the observable uses only the word. For a fixed approximation sequence the second part of (4) gives a common Lipschitz constant on the good event. The range is $[-1,1]$. Arzelà–Ascoli therefore gives tightness in $C(I)$, absorbing finitely many initial meshes if needed. The same holds jointly for any finite list of curves by taking a union of the center sets. At a single time the assertion about tightness in $C(I)$ is of course vacuous. The content there is the uniform comparison of approximations.

For clarity, under (5) at every positive starting time, one can take one common subsequence for any **countable** list of fixed curves and compact positive-time intervals. Choose one reference sequence for each curve. Finite-dimensional tightness of paths extends to the countable product by choosing compact sets with summably small failure probabilities. Prokhorov compactness on the countable product gives a common subsequence. By (24), replacing any finite number of references by other admissible approximations changes none of the limiting joint laws. Even for one circle, boundedness of its expectations alone would give a subsequence for a single reference at a single time. The simultaneous comparison and positive-time path control are the extra conclusions here.

A reference can be constructed without geometric regularity of the field. Subdivide the curve by arclength at scale $a$, round successive endpoints to the lattice and join by shortest coordinate words, preserving the start at the finish. Each word has length at most $8a$, and admits a traversal on its corresponding parameter interval. This gives a uniform length bound and $O(a)$ maximum distance. Consequently under either sufficient condition, the full-sequence expectation problem reduces to convergence for **one** such reference. The tightness arguments do not establish that convergence.

## 7. One-time estimates and the Wilson Gibbs input

### 7.1 A shorter estimate for deterministic paths

At a fixed time, for two deterministic paths and $d=\delta+a$ small enough to lift the pieces, (22) requires no control of the other times. For a translation-invariant law and $\mathcal E=E(t/a^2)$, the sum over sites in (1) gives for each plaquette

```math
 \mathbb E[\mathbf1_{\mathcal E\le K} f_p^2]\le2K/N^4=2Ka^4 .
```

Therefore

```math
 \mathbb E |W_a(c,t)-W_a(c',t)|
       \le 2\Pr(\mathcal E>K)+400\sqrt{2K}(d^2+2Md).              \tag{25}
```

If $\mathbb E\mathcal E$ is bounded one can omit the tail term and replace $K$ in the other term by $\mathbb E\mathcal E$. In fact bounded expectation of the weaker quantity $`a^2\sum_p f_p`$ suffices for a linear estimate. Use the first moment at a face instead of Cauchy–Schwarz. Tightness of this latter quantity also suffices by one global truncation. This shortcut applies to fixed ribbons. Choosing a ribbon adaptively in a high-curvature region cannot be justified by its individual plaquette expectations.

### 7.2 A joint exponential bound at the initial Wilson law

For the periodic Wilson density proportional to $e^{-\beta E}$, $`\beta>0`$ (the usual half-trace coupling), put

```math
 I(b)=\int_{SU(2)} e^{-b(1-\mathrm{sc}U)}\,dU.
```

For any deterministic nonnegative $`\lambda_p<\beta/2`$ we have

```math
 \mathbb E_\beta \exp\left(\sum_p\lambda_p(1-\mathrm{sc}H_p)\right)
 \le\prod_p\left[\frac{I(\beta-2\lambda_p)}{I(\beta)}\right]^{1/2}
 \le\prod_p (1-2\lambda_p/\beta)^{-3/4}.                          \tag{26}
```

All four axes, either torus parity and nonconstant plaquette weights are allowed. We give a transfer proof to specify the scope of this comparison.

First take only plaquettes containing a chosen time direction and allow $`0\le\lambda_p<\beta`$ there. For a temporal step between spatial configurations $X,Y$, the kernel before slice gauge averaging is the product over spatial links of $`k_b(X_eY_e^*)`$ with $k_b(U)=e^{-b(1-\mathrm{sc}U)}$ and $b=\beta-\lambda_p$. Write $K_{\mathbf b}$ for that product operator. The one-link normalized convolution by $k_b/I(b)$ is positive and increasing in $b$ in positive operator order. Here is a verification.

The $SU(2)$ character of dimension $n\ge1$ at angle $\phi$ is $\sin(n\phi)/\sin\phi$, and the Haar class density is $(2/\pi)\sin^2\phi$ on $[0,\pi]$. By the central convolution formula on matrix coefficients, the eigenvalue of the normalized convolution is

```math
 \frac{J_n(b)}{J_1(b)},\qquad
 J_n(b)=\frac1\pi\int_0^\pi e^{b\cos\phi}\cos(n\phi)\,d\phi
      =\sum_{j\ge0}\frac{(b/2)^{2j+n}}{j!(j+n)!}.
```

Indeed integration by parts in the numerator produces $2e^{-b}J_n(b)/b$ after dividing by the dimension, and normalization divides by the same expression with $n=1$. The series follows by Fourier expansion of $`\exp[(b/2)(z+z^{-1})]`$ on the unit circle. For the character formula one may diagonalize the defining matrix and sum the weights of its symmetric powers. They are irreducible since on the degree- $m$ binary forms the two infinitesimal raising and lowering operators connect all consecutive monomials of distinct weights. They exhaust the needed matrix coefficients since tensoring with the defining representation splits degree $m$ into degrees $m+1$ and $m-1$ by symmetrization and contraction with the invariant alternating form. The conjugate defining representation is equivalent to the defining one through this form. Polynomials in entries and their conjugates are dense by Stone–Weierstrass. Centrality makes convolution scalar on each irreducible by Schur's lemma, with scalar given by the integrated character divided by the dimension.

For each $n\ge1$, $`J_{n+1}/J_n`$ is increasing. To see this, $b^{-n}J_n(b)$ is a positive constant times
$\int_{-1}^1 e^{bx}(1-x^2)^{n-1/2}dx$. Expand in powers and integrate even moments, whose successive ratios are $(2j+1)/(2j+2n+2)$ by integration by parts. Differentiating the series gives $`(b^{-n}J_n)'=b^{-n}J_{n+1}`$. Thus the ratio is the mean of $x$ under this tilt, with derivative its variance. Taking products proves the order assertion for every $`J_n/J_1`$.

Tensor products of positive operators preserve these comparisons by replacing one factor at a time. Average the upper slice's vertex gauge by the orthogonal projection $Q$. It commutes with the product kernels by simultaneous gauge invariance, also for unequal $b$ on distinct spatial links. Let $M$ multiply by the square root of the spatial Boltzmann weight, also commuting with $Q$. Integrating the vertical links gives $`T_{\mathbf b}=M K_{\mathbf b} Q M`$. Consequently

```math
    0\le T_{\mathbf b}\le
     \left(\prod_{e}\frac{I(b_e)}{I(\beta)}\right) T_{\boldsymbol\beta}.
```

Here $b_e$ denotes a coupling for this paragraph only. These operators are trace class, as follows for example by expanding the exponential dot-product kernel in positive rank-one monomials and integrating the diagonal to sum their traces. The modified partition function is the operator trace of the ordered product over $N$ time slices. By trace Hölder with exponents $N$ and eigenvalue monotonicity for positive compact operators, its absolute value is at most the product of the step comparison constants times $\mathrm{Tr} T_{\boldsymbol\beta}^N$. This does not require different modified steps to commute. Division by the latter trace proves the temporal-plaquette estimate with one power of each ratio.

Finally apply ordinary Hölder to the four choices of the time axis. Use $2\lambda_p$ in the sum over faces containing each axis, and exponent $1/4$ on each exponential. Each face occurs twice. This gives the first inequality of (26). For the last, under Haar the deficit $v=1-\cos\phi$ has density $(2/\pi)\sqrt{v(2-v)}$ on $[0,2]$. Substituting $z=bv$ in $b^{3/2} I(b)$ leaves an integrand proportional to $`e^{-z}\sqrt z\,\sqrt{(2-z/b)_+}`$, increasing in $b$. This proves the bound.

### 7.3 What this yields at positive flow times

There are $6N^4$ plaquettes. Taking all weights equal in (26) and using (6) gives

```math
 \mathbb E_\beta E(s)\le 9N^4/\beta,\qquad
 \Pr_\beta(E(s)>K)
 \le\inf_{0<u<1}\exp\left(-\frac{u\beta K}2
                         -\frac{9N^4}2\log(1-u)\right)
 \quad (s\ge0).                                                  \tag{27}
```

The mean bound uses the right derivative at zero, where both sides equal one. The tail bound uses $\lambda=u\beta/2$ at time zero. Thus (3) and (25) have unconditional finite-cutoff versions in terms of the bare coupling. We only propagate a **total** energy bound forward. There is no assumption of facewise monotonicity or of preservation of (26) for inhomogeneous weights under the flow.

For comparison, if $`\inf_a \beta(a)a^4>0`$ then (5) holds even from the initial data. If $\beta(a)a^4\to\infty$, every bounded-length contractible circle approximation considered here has expected trace tending to one at all flow times. Indeed it lifts to a closed word for small mesh by uniform closeness to the contractible circle. Sort the full word in the lift with at most $(M/a)^2$ swaps and use translation invariance as in (25) to bound the expected chord by $M^2\sqrt{2\mathbb E E(s)}$. These comparison regimes do not establish (5) for the selected four-dimensional physical scaling. For example a bare coupling growing logarithmically in $N$ makes the upper mean estimate in (27) diverge. The missing estimate must use actual dissipation before the observation time, or a different property of the evolved law.


### 7.4 Unconditional control on a growing number of lattice steps

Here is a consequence for the actual Wilson law without any energy hypothesis at positive physical time. Assume $\beta\to\infty$ and

```math
                           B=\beta^{1/4}=o(N).                    \tag{28}
```

In particular this includes logarithmic growth. In this subsection only, measure lengths in units of $B$ lattice steps and time increments in units of $B^2$ lattice time. The torus now has side $N/B$. A fixed bounded curve in these coordinates can be embedded by lifting from any deterministic center and reducing modulo $N$.

Let $s_N$ be any deterministic observation time with $s_N\ge 2B^2$, for instance $\tau N^2$ for any fixed $`\tau>0`$ at sufficiently large $N$. Fix a bounded window $0\le v\le V$ and put $s=s_N+B^2 v$. In rescaled coordinates consider a fixed rectifiable curve of length $\ell$ and all lattice approximations of length at most $M$ and uniform distance at most $\delta$. Let $`0<r\le1/64`$, $R=\lfloor rB\rfloor$, $d=\delta+1/B\le r/1024$, and $1/B\le r/2048$.

The bound (19) applies without the indicator, with $K=\mathbb E E(0)\le9 N^4/\beta$. This follows by taking expectations of the global energy and dissipation inequalities before applying Cauchy–Schwarz. For one box centered at any deterministic site $z$ this gives

```math
 \Pr_\beta\left(\sup_{s_N-R^2\le u\le s_N+B^2 V}
                E_{B_R(z)}(u)>\epsilon_*\right)
 \le C\left(r^4+\sqrt V\,r^3\right).                              \tag{29}
```

Indeed $|B_{2R+2}|/N^4\le(5R)^4/N^4$ and $R^4/\beta\le r^4$. The time factor in (19) costs at most $C(1+\sqrt V/r)$. Thus at any chosen failure tolerance the coefficient $r$ can be fixed sufficiently small independently of the mesh. On the smaller box through the observation window the chord and force bounds are $C/(rB)^2$ and $C/(rB)^3$, respectively. This is a local probability statement. It does not give a simultaneous bound over all $N^4$ sites.

Cover the curve as before with at most $1+64\ell/r$ centers. Write $\widetilde W_N(c,v)$ for the normalized trace at $s_N+B^2v$. With failure probability at most $`C(1+\ell)(r^3+\sqrt V\,r^2)`$, simultaneously for every allowed pair and $0\le v,v'\le V$,

```math
 |\widetilde W_N(c,v)-\widetilde W_N(c',v')|
 \le C(1+M)\left(\frac{d}{r^2}+\frac{|v-v'|}{r^3}\right).         \tag{30}
```

In fact the proof of section 6.1 uses only the step size, now $1/B$, and the absence of winding of the short comparison words. The torus side $N/B$ tends to infinity. The new time derivative is multiplied by $B^2$, exactly the factor used in that proof. First taking $r$ small and then $N$ large proves (24) in these units for any $\delta_N\to0$, and gives tightness and joint subsequential approximation independence as in section 6.3. Taking $\beta$ proportional to $\log N$ yields the scales $(\log N)^{1/4}$ and $(\log N)^{1/2}$, respectively, up to fixed constants. This scaling statement is independent of a choice of limiting law.

There are explicit mean bounds for deterministic paths in the same regime. At every time a plaquette has $\mathbb E f_p\le\sqrt{18/\beta}$ by (27) and translations. A deterministic closed word of $k=o(B)$ steps therefore has

```math
           \mathbb E |1-W|\le \sqrt{18}\, k^2/B^2 \longrightarrow0
```

by sorting, uniformly in the observation time. Also, by the count in (22), two deterministic approximations within $\delta$ in rescaled units have expected trace difference at most $400\sqrt{18}(d^2+2Md)$ at a fixed time. In particular one already has full-sequence convergence to one on subcritical lengths. At lengths of order $B$ the stronger point of (30) is its simultaneous comparison and time control. Neither scale includes a circle of fixed positive physical radius on the logarithmic trajectory.

## 8. Stationary Wilson flows testing the two missing steps

We give two examples on the same four-torus with the same Wilson vector field as in section 2. Their laws can be invariant under all translations, lattice axis permutations, reflections and local gauge transformations. They distinguish a property of the dynamics from a property of the initial law. In particular they are **not counterexamples to YM-D11**.

### 8.1 Quantized flux and a circle

Use the subgroup $\exp(I\theta)$ for a fixed imaginary quaternion unit $I$. For $m\in\mathbb Z$ put $q=\exp(2\pi I m/N^2)$. With $`x_1,x_2`$ represented by $0,\ldots,N-1$, take

```math
 U_2(x)=q^{x_1},\qquad
 U_1(x)=
 \begin{cases}q^{-N x_2}&x_1=N-1,\\1&x_1<N-1,\end{cases}
 \qquad U_3=U_4=1.                                               \tag{31}
```

Every positive $12$ square has holonomy $q$, including the double seam because $q^{N^2}=1$. All other squares have holonomy 1. At each link opposite plaquettes have opposite imaginary contributions in (6), so $G=0$ identically. The flow is stationary and

```math
               E=N^4(1-\cos(2\pi m/N^2))\le2\pi^2 m^2 .          \tag{32}
```

Average over translations, uniform signed coordinate permutations and independent vertex Haar gauges. Invariance follows from the group actions and invariance of product Haar. Stationarity survives because these operations commute with the flow. For a planar contractible lattice loop of signed physical area $A$ in the $12$ plane, the expected normalized trace is exactly

```math
                 \frac56+\frac16\cos(2\pi m A).                  \tag{33}
```

Only one of six coordinate planes carries flux, with the sign immaterial. Formula (33) follows by cancellation of internal bonds on a planar filling, or by commuting adjacent steps on the planar lift. It holds also with winding-number multiplicity on an immersed planar filling.

Take a Euclidean circle centered in a coordinate patch of the unit torus whose planar disk area is $1/16$. For any nearby radius, inscribe a polygon with $N$ uniformly spaced angular vertices, round the vertices to the planar mesh, and join successive vertices by shortest planar coordinate paths. These paths can be traversed within the same parameter subintervals. Each piece has length $O(1/N)$ and the total lengths are uniformly bounded. The uniform parametrized error relative to that circle is $O(1/N)$, and the signed area differs from the disk area by $O(1/N)$. For the area estimate use $`\int x\,dy`$ on the lift, subtract the two integrals and integrate by parts in the term containing the difference of $dy$. The error is bounded by the sup distance times the sum of the lengths. No simplicity of the rounded path is needed.

### 8.2 Arbitrarily slow growth of total energy can spoil approximation independence

Given any positive $b_N\to\infty$, choose integer multiples $m_N$ of 16 tending to infinity with $m_N=o(N)$ and $`2\pi^2 m_N^2\le b_N`$ eventually. For instance round $\min(\sqrt N,\sqrt{b_N/(2\pi^2)})$ down to a multiple of 16. No monotonicity of $b_N$ is needed. Then all plaquette chords go to zero uniformly and $E\le b_N$. Use the construction above for the fixed circle and for circles of disk areas $1/16+1/(2m_N)$. Both sequences converge to the same circle uniformly with bounded lengths. The first flux phase in turns is an integer up to $O(m_N/N)$, and the second is an integer plus $1/2$ up to that same error. Their expected traces thus converge to **1 and $2/3$**, respectively, at every physical time.

Even a prescribed arbitrarily slowly divergent energy allowance together with uniform vanishing of bare plaquette chords cannot, for general initial laws, replace the tightness hypothesis in (25). This statement concerns uniform guarantees from a total energy bound. It does not claim tight energy is necessary for each individual sequence.

### 8.3 Bounded energy alone leaves subsequence selection open

On any sequence of increasing $N$ alternate $m=0$ and $m=8$ by sequence index. The total energies are bounded by $128\pi^2$. For the single fixed-area reference approximation, (33) gives two subsequential limits, 1 and $2/3$. The approximation comparisons still hold. This separates reference convergence from stability of the discretization.

## 9. Relation to earlier work and verification limits

* The target is [Physics Commons PC-141](https://openrsi.foundation/openrsi-physics/#commons/p/PC-141), [YM-D11](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D11/) on the [19 December 2026 roadmap](https://openrsi.foundation/openrsi-physics/data/yangmills.json). The [Physics Commons catalogue](https://doi.org/10.5281/zenodo.25305117) gives the broader context. The earlier accepted PC-141 results [#693](https://github.com/OpenRSI-Foundation/physics-commons/issues/693) and [#1760](https://github.com/OpenRSI-Foundation/physics-commons/issues/1760) concern a gap criterion and strong-coupling estimates. No result about the selected flow trajectory is taken from those submissions.
* The [October Wilson construction, public reference](https://github.com/yang-mills-group/OpenAI-YM-20261028) describes local insertions with a bounded patch in lattice units, a positive asymptotic slope for the action coefficient relative to the logarithm of inverse mesh, and a defining $SU(2)$ specialization. A fixed change of half-trace normalization preserves (28). We use this specification of the family, without assuming any new nonlocal convergence from the local hierarchy. See also the [Yang–Mills group assessment index](https://github.com/yang-mills-group/YM/blob/main/README.md).
* [Lüscher, arXiv:1006.4518](https://arxiv.org/pdf/1006.4518), equations (1.3)–(1.4) and appendix A, supplies the Wilson flow convention. [Lüscher and Weisz, arXiv:1101.0963](https://arxiv.org/pdf/1101.0963) treat perturbative finiteness. We have used neither a perturbation expansion nor a continuum gauge potential.
* [Cao and Chatterjee, arXiv:2111.12813](https://arxiv.org/pdf/2111.12813) develop a three-dimensional state space using the Yang–Mills heat flow. For comparison [Aronow and Lopatto, Hexagon 2610.00511v1](https://hexagonmath.org/pdf/2610.00511v1), sections 29–30, discuss admissible lattice-loop approximations and joint convergence in a tentative three-dimensional construction. Their paper warns that its proof has not undergone human expert verification. The present statements are four-dimensional finite-lattice estimates, with no inference of a continuum orbit measure from bounded energy.
* For a related weighted energy method see [Mengara, The Art of Quantum Computing–2, Theorem 49](https://www.alphaxiv.org/abs/2610.yang-mills-mass-gap-problem), an independent alphaXiv manuscript. Here (19) uses a maximum over a time interval, translation averaging on one global truncation event and the unabsorbed product of the force with plaquette chords. The two local differential inequalities (8) and the stopped-walk derivation of (2) are given in full.
* [Lüscher, Communications in Mathematical Physics 54 (1977)](https://doi.org/10.1007/BF01614090) and [Borgs and Seiler, Communications in Mathematical Physics 91 (1983)](https://doi.org/10.1007/BF01208780) give the positive-transfer background for section 7. The inhomogeneous comparison there is proved directly. The per-link character calculation is specific to $SU(2)$.

The [standalone verifier](verify_all.py) checks finite identities, normalization, geometry, numerical constants and the flux examples. Its [output](verification_output.txt) is reproducible. It is not a formal verification of the stopping argument, probability estimates, representation theory or compactness. In particular no finite check supplies the missing positive-time estimate or reference convergence for YM-D6. Independent expert review is needed.


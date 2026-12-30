# How much of a uranium plateau can the two candidate propagation stars carry?

**PC-9078 (PC-009078) · Partial Result · 30 December 2026**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

A moment step alone does not fix the ordering vector in field-induced URu₂Si₂₋ₓPₓ. I derive a sharp joint bound on the elastic powers at the two candidate stars and an inverse bound on the distance to up–up–down order. The input is a longitudinal uranium magnetization with a calibrated upper bound on its magnitude. No periodicity, fixed length, independence of domains or Hamiltonian is needed for these two bounds.

At mean one third of the bound, normalize each star's power by the maximum variance. Write the resulting fractions as $f_3$ at $(2/3,0,0)$ and $f_{10}$ at $(3/5,0,0)$, including both signs and the rotated arms. Then

$$
 f_3+\frac{100}{75/2+15\sqrt5}\, f_{10}\le 1 .
$$

Every point on this limiting line between the intercepts is attained by stationary mixtures. When the forward and specified transverse contributions in Section 3.1 vanish, the maximum of $f_{10}$ falls from $0.710410\ldots$ to $0.675410\ldots$ and the boundary has a corner. Meanwhile $1-f_3$ bounds the mean absolute error, in units of the full up-to-down contrast, of the best local period-three stripe. Explicit finite-resolution versions, a sharp harmonic test for the alternative and a conditional local-probe test follow. These results restrict possible **measurements and arrangements**. No new high-field scattering data on the phosphorus sample are claimed.

## 1. What is known and what is being tested

For ambient pressure, low temperature, field along $c$, the motivating sample has $x=0.10$ in the chemical formula, hence nominally 5% of ligand sites substituted. [Pulsed magnetization and transport, §III, Figs. 3–5 and §IV](https://arxiv.org/pdf/1704.05025) report a broad field-induced transport region in the no-order range. In particular the $x=0.10$ magnetization has steps near 35 and 40 T. Fig. 3's representative transport sample in this range is $x=0.14$. The one-third comparison in Fig. 5 concerns the **jumps**. There is no experimental identity there equating the entire static uranium moment to one third of a sitewise bound. [The angle study](https://doi.org/10.1103/PhysRevB.99.235146) concerns anisotropy of transition fields. [Diffraction at $x=0.28$](https://arxiv.org/abs/2102.01178) found a different antiferromagnetic phase with $(1/2,1/2,1/2)$ in another concentration regime.

Two benchmarks motivate the hypotheses.

* [Rh-substituted diffraction, Fig. 3 and discussion](https://pure.uva.nl/ws/files/29406960/Magnetic_structure_in_a_U.pdf) and [its supplement, double-$Q$ example and Table II](https://pure.uva.nl/ws/files/29406962/Magnetic_structure_in_a_U_suppl.pdf) support a $c$-axis up–up–down (UUD) assignment with rotated single-$Q$ domains. They explicitly describe a variable-moment two-$Q$ ambiguity.
* [Parent-compound diffraction, Figs. 1–3 and pp. 4–6](https://arxiv.org/pdf/1611.01321) places intensity near $(0.6,0,0)$ and discusses harmonic sensitivity, possible special Ising sequences, finite resolution and multiple wavevectors. Here $3/5$ is a test **center**. We do not infer exact commensurability from a decimal peak position.

The new claims below are the joint attainable upper boundary, the sharp finite-box inverse estimates and the harmonic certificates. They go beyond testing a list of trial sequences. The final line-moment calculation addresses the two-$Q$ ambiguity independently. The cited experiments motivate the hypotheses. Their fitted moments and satellite intensities cannot be transferred to this sample.

## 2. Geometry and observable

Use conventional reciprocal-lattice units, with phase $2\pi k\cdot R$. On the average [body-centered tetragonal structure, U at $2a$](https://girsh.rutgers.edu/wp-content/uploads/2022/04/Kung2022_Book_CollectiveExcitationsInTheAnti.pdf#page=77), the U sites form one Bravais lattice. Take primitive steps

$$
 t=(1,1,1)/2,\qquad s=(1,-1,1)/2,\qquad c_0=(0,0,1).
$$

Indeed $t-s=(0,1,0)$ and $t+s-c_0=(1,0,0)$. Reciprocal equivalence requires an integer triple of even sum. Write $(\theta,\psi,\xi)=(k\cdot t,k\cdot s,k\cdot c_0)$ modulo one. The star $S(q)=\{(\pm q,0,0),(0,\pm q,0)\}$ has primitive coordinates $(\pm q/2,\pm q/2,0)$ with independent signs. In particular the common positive phase increments along $t$ are $1/3$ and $3/10$. Treating the latter as order five loses the centering phase. The two axial directions can be controlled simultaneously along a single primitive step.

Let $m_R$ be the **static longitudinal U component** in one field and temperature bin. If an independently known uniform contribution is removed, remove it consistently from the mean and the proposed bounds. Assume $|m_R|\le C$ for $C>0$ and define

$$
 M=\mathbb E m_R,\quad n_R=(1-m_R/C)/2\in[0,1],\quad
 \rho=\mathbb E n_R=(1-M/C)/2 .
$$

$C$ is a hypothesis or an upper bound obtained separately, never inferred just from the plateau label. A UUD template takes $n=1$ on one out of three successive classes of $2R_x$ or $2R_y$ modulo three and zero elsewhere. This fixes the stacking across the body center. The uniform component is $C/3$ and the two conjugate satellites of a pure template each have power $4C^2/9$ in moment units.

Use translation-stationary averaging, including random origins in a periodic crystal or any stationary ensemble of textures. No symmetry between the arms is imposed. Write $\sigma$ for the covariance spectrum of $n$. Thus

$$
 \int e^{2\pi i k\cdot R}\,d\sigma(k)=
 \mathbb E[(n_0-\rho)(n_R-\rho)],\qquad
 \int d\sigma=\operatorname{Var}(n)\le\rho(1-\rho).
$$

This is the positive spectral representation of a stationary covariance on $\mathbb Z^3$ (Herglotz theorem). Equivalently one may take the weak limit of the expected squared Fourier sums of $n-\rho$ on growing boxes, divided by box volume. Each Fourier coefficient tends to the stated covariance by the overlap fraction, mass is bounded, and trigonometric polynomials determine the measure on the compact torus. Expanding a finite squared linear combination gives its variance by integrating the squared Fourier multiplier. The measure is even. Atoms at zero remain possible for an ensemble of domains with different means.

Write $P_q=4C^2\sigma(S(q))$ for the **sum of distinct satellite powers**, in moment squared per U. This is the static longitudinal structure factor on one reciprocal torus after experimental corrections. Equivalent reflections must not be counted twice. A coherent uniform moment is removed from the covariance. At $\rho=1/3$ put

$$
 f_3=P_{2/3}/(8C^2/9),\qquad f_{10}=P_{3/5}/(8C^2/9).
$$

For variable lengths the denominator can exceed the total covariance. Replacing it with just the sum of the observed peaks invalidates the results.

## 3. Sharp joint boundary

### 3.1. Finite filters

First use a line of 30 sites $z_j=n_{R+jt}$, $0\le j<30$. Define

$$
 x=\left|\sum_j z_j e^{-2\pi i j/3}\right|^2,\quad
 y=\left|\sum_j z_j e^{-2\pi i3j/10}\right|^2,\quad
 d=\sum_j z_j-10,\qquad
 (X,Y,D)=(\mathbb E x,\mathbb E y,\mathbb E d^2).
$$

Let $F_L(w)=|L^{-1}\sum_{j=0}^{L-1}e^{2\pi ijw}|^2$, and $\delta=30\rho-10$. Then

$$
 X=900\int F_{30}(\theta-1/3)\,d\sigma,\quad
 Y=900\int F_{30}(\theta-3/10)\,d\sigma,\quad
 D=\delta^2+900\int F_{30}(\theta)\,d\sigma .
$$

These are spectral integrals over the entire torus. A single line filter also sees off-axis intensity. In particular $X\ge450\sigma(S(2/3))$ and $Y\ge450\sigma(S(3/5))$ by positivity and evenness. The factor of two is important.

For a version needing only certain atoms, replace each $z_j$ by the average of $n_{R+jt+u}$ over
$$
 u=30i\,t+15l(t+s)+h c_0,\qquad 0\le i,l,h<L.
$$
These are bounded variables in the same interval. The extra spectral factor is $F_L(30\theta)F_L(15(\theta+\psi))F_L(\xi)$. By bounded convergence it selects $30\theta,15(\theta+\psi),\xi$ integral in the limit. Both stars pass unchanged. Now the line filter in $D$ selects exactly

$$
 D_*=\delta^2+900\sum_{j=0}^{14}\sigma\{(0,j/15,0)_{\rm primitive}\}.
$$

The extra terms at $j\ne0$ are transverse to $t$. Even a translation-ergodic sample can have such terms. One may also exchange $t,s$ and use the smaller bound. The mass of the zero atom equals the variance of the spatial mean, as is seen by averaging over all three primitive directions before taking the limit. In an incoherent ensemble of simple axial periodic domains only the zero atom contributes to $D_*-\delta^2$.

### 3.2. Theorem 1

Set $r=\sqrt5$ and define
$$
 b=34+15r,\quad c=b+2,\quad e_0=b+7/2,\quad T=b+11/6,\quad
 \gamma=100/e_0,\quad a=100/T,\quad e=99/b,\quad
 p=(7+3r)/2,\quad s_0=p+11/12 .
$$

The following six inequalities hold, including away from one third. Each row gives $\alpha X+\beta Y\le L_0+m\delta+hD$.

| Row | $\alpha$ | $\beta$ | $L_0$ | $m$ | $h$ |
|---|---:|---:|---:|---:|---:|
| 1 | 0 | 1 | $e_0$ | $e_0/10$ | 0 |
| 2 | 0 | 1 | $T$ | $s_0$ | $1/12$ |
| 3 | 0 | 1 | $b$ | $p$ | 1 |
| 4 | 1 | $\gamma$ | 100 | 10 | 0 |
| 5 | 1 | $a$ | 100 | $a s_0$ | $a/12$ |
| 6 | 1 | $e$ | 100 | $e p+1/2$ | $e-1/2$ |

They hold for the unaveraged line filters in §3.1. They also hold with $(X,Y,D)$ replaced by $(450\sigma(S(2/3)),450\sigma(S(3/5)),D_*)$, by averaging and positivity. An upper limit on $D$ or $D_*$ suffices. Rows 1 and 4 require none. For a negative mean one can apply the theorem to $1-n$.

**Sharpness.** At $\delta=0$, use either version, with an allowed contrast at most $D_0\ge0$. These inequalities describe the entire upper boundary for simultaneous **lower bounds** on $X,Y$. More precisely the feasible lower bounds are the nonnegative points below convex mixtures of the four rows below with average cost at most $D_0$.

| Witness | $X$ | $Y$ | cost |
|---|---:|---:|---:|
| A | 100 | 0 | 0 |
| B | 1 | $b$ | 0 |
| C | 0 | $c$ | 2 |
| E | 0 | $e_0$ | 20 |

This statement allows stationary mixtures. A pure homogeneous phase need not reach a mixture bound. In star units $X=100f_3,\ Y=100f_{10}$. Thus at unrestricted contrast row 4 is the exact tradeoff. At zero contrast the upper edge is the segment A–B and the horizontal extension of B to smaller $X$ in the lower-bound diagram. In particular $f_3=0$ **as a lower bound** at that endpoint does not require a realizing structure to have a zero period-three satellite. Witness B has a small one.

### 3.3. Proof and finite certificate

First fix a binary word. The 30 positions biject onto a triangle times a decagon under $j\mapsto (j\bmod 3,3j\bmod 10)$. Let $k_i$ be the number of occupied decagon positions in triangle row $i$, $n=\sum k_i$. Then
$$
 d=n-10,\qquad x=(3\sum k_i^2-n^2)/2 .
$$

To maximize the modulus in $y$, project the sum onto its own direction. In each row the $k_i$ largest projections are consecutive roots on the decagon. For a common direction strictly between angles 0 and $\pi/10$, these are the residues of
$$
 I_k=\{j-\lfloor(k-1)/2\rfloor:0\le j<k\}.
$$
Rotations by $\pi/5$ and reflection reduce any direction to that sector, including ties by continuity. Thus replacing each row by $I_{k_i}$ attains the maximum squared norm. In detail, at the maximizing direction the replacement cannot decrease that projection, and the norm dominates the projection. This also proves attainability for simultaneous $x,y$ at fixed counts.

Put $N_j$ equal to the multiplicity of residue $j$ in the three arcs. Compute $y_{\max}=\sum_{i,j}N_iN_j C_{i-j}$ using even periodic $C_k=\cos(\pi k/5)$, whose first six entries are
$$
 1,\ (1+r)/4,\ (r-1)/4,\ (1-r)/4,\ -(1+r)/4,\ -1 .
$$
These follow by summing fifth roots and the double-angle identity. The resulting finite comparison uses just $\binom{13}3=286$ sorted triples. Here is a reproducible specification of the exhaustive step. `verify_all.py` implements it in `row`, `slack` and `facets`.

```text
for 0 <= i <= j <= k <= 10:
    construct the three arcs and compute x, ymax, d as above
    for each row of the theorem:
        require L0 + m*d + h*d*d - alpha*x - beta*ymax >= 0
        record zero slack
```

The exact zero sets are as follows. For compactness use O = $(0,0,0)$, A = $(0,0,10)$, U = $(3,3,3)$, B = $(3,3,4)$, T′ = $(3,4,4)$ and V = $(4,4,4)$.

| Row | All zero triples |
|---|---|
| 1 | O, V |
| 2 | O, U, V |
| 3 | U, B, T′, V |
| 4 | O, A, V |
| 5 | O, A, U, V |
| 6 | A, U, B, T′, V |

No floating point decisions enter. For opposite signs in $A_0+B_0 r$, compare $A_0^2$ and $5B_0^2$ and take the sign of the larger term. The script independently constructs the words and evaluates both transforms.

**Extension to variable moments.** Independently round the fixed word's entries to Bernoulli variables of those means, solely as a proof device. The expectations of $x,y,d^2$ each increase by $V_z=\sum z_j(1-z_j)$, while $\mathbb E d$ stays fixed. Every row has $\alpha+\beta-h\ge0$, so the original word satisfies the row, even with the extra term $(\alpha+\beta-h)V_z$ on the left. This step imposes no independence on physical spins. Average over actual words to obtain the table.

**Realization.** Use the designated arcs with an arbitrary common translation of the word, repeated along the integer coordinate $2R_x$ modulo 30, with uniform random origin. Then $t$ and $s$ both advance one site and the only nonzero Fourier components lie on the $x$ axis. In both versions the star contributions exhaust the line scores at the two tested frequencies, and cost is $d^2$. Take A and B directly, C as $2/3$ U plus $1/3$ V and E as $1/6$ O plus $5/6$ V, mixing **powers** over domains. Each has mean density $1/3$. All convex mixtures are allowed. In particular the maximal $3/5$ signal permits some fully polarized volume. Ruling out that volume requires additional information.

To see completeness, for fixed allowed cost $D_0$ start at A and increase $Y$. The three sloping upper bounds on $X$ have increasing slope magnitudes $\gamma<a<e$. Row 4 is met along A–E up to $Y=e_0\min(D_0/20,1)$. For $0<D_0<20$, continue on the constant-cost slice of triangle A–C–E, saturating row 5. It ends at A–C with $Y=cD_0/2$ if $D_0\le2$, or C–E with $Y=T+D_0/12$ otherwise. For $D_0<2$ continue along the constant-cost slice of A–B–C, saturating row 6, up to B–C with $Y=b+D_0$. Rows 1–3 preclude further increase in $Y$. The endpoints follow by linear interpolation, including the degenerate slices at $0,2,20$. This proves sharpness.

One consequence is that an exact $3/5$ star can carry at most $71.0411\%$ of the variance budget. If all moments are saturated and the mean is correct, at least $28.9589\%$ must occur elsewhere, possibly in diffuse, transverse-wavevector or zero-atom weight. That fraction can be shared by many channels.

## 4. Inverting the period-three intensity

### 4.1. Theorem 2

Take a primitive box of shape $(L_1,L_2,L_3)$ along $(t,s,c_0)$, with $L_1,L_2$ multiples of three. Set $N=L_1L_2L_3=9l$. For each translated box let
$$
 Q=\sum_{\epsilon,\nu=\pm1}
 \left|\sum_{i,j,k} n_{R+it+js+kc_0}
                e^{-2\pi i(\epsilon i+\nu j)/3}\right|^2,\quad
 G=\mathbb E Q/N^2.
$$
These are four distinct modes. Thus
$$
 G=\int W\,d\sigma,\quad
 W=F_{L_3}(\xi)
 \sum_{\epsilon,\nu=\pm1} F_{L_1}(\theta-\epsilon/3)F_{L_2}(\psi-\nu/3).
$$
In particular $G\ge\sigma(S(2/3))$. Let $H$ be the minimum sum of absolute errors in $n$ over the six UUD templates in the box. Define
$$
 \eta=1-\frac92G,\qquad \Delta=\rho-\frac13 .
$$

Then for **all** such boxes
$$
 \frac{\mathbb E H}{N}\le \eta+2\Delta . \tag{1}
$$
At the exact mean the weaker bound $1-f_3$ is therefore valid on every scale. For strictly binary moments, also
$$
 \Pr(H>0)\le
 \frac{N^2}{N-4}\left(\frac29\eta+\frac{\Delta}{3}\right). \tag{2}
$$
Use a lower bound on $G$ on the right, cap probabilities by one and treat a negative upper bound as model or calibration inconsistency. For variable moments (1) bounds the fraction of opposite signs in the fitted template by twice its right side, since each wrong or zero sign costs at least $1/2$.

At $\rho=1/3$, $f_3=1$ forces the actual UUD sequence, up to translation and axis choice within each realization. Indeed all finite boxes in a countable exhaustion have zero error almost surely. A $3\times3\times1$ core already distinguishes the six templates, so their choices must agree as the boxes grow. The converse follows from the two powers in §2. This rigidity also applies to vector moments of norm at most $C$ if the measured component is longitudinal, since $|m_R|=C$ leaves no transverse component. Near saturation, a box-dependent fit does not establish a unique global domain.

### 4.2. Proof

Collect the $l$ entries in each residue class $(i,j)\bmod 3$ into their sum $z_{ij}$ and write $u=\sum z_{ij}$, $R_i,C_j$ for row and column sums. Let $M_*$ be the maximal assignment sum $\max_\pi\sum_i z_{i,\pi(i)}$. The six permutations of three symbols are precisely the maps $j=\pm i+b$ modulo three. Consequently
$$
 H=u+3l-2M_*,\qquad
 Q=9\sum z_{ij}^2-3\sum R_i^2-3\sum C_j^2+u^2 .
$$
For the second identity expand the squared sums. In each coordinate the two nontrivial characters sum to 2 on equal residues and $-1$ otherwise. In particular $Q$ is convex.

**Assignment bound.** On the entire cube $0\le z_{ij}\le l$,
$$
 Q\le 2l(u+2M_*). \tag{3}
$$
Scale to $l=1$. On binary matrices the 512 cases are checked directly in `tiles`, including the projector and distance identities. Extending by independently rounding the entries here would be problematic because the best permutation could change. Instead permute columns so that the diagonal is optimal. There are potentials $A_i,B_j$ with $A_i-B_j\ge z_{ij}$ and $A_j-B_j=z_{jj}$. Indeed choose $A_i$ as the largest path weight to $i$ from a free start with arc weights $j\to i$ of $z_{ij}-z_{jj}$. No cycle has positive weight by diagonal optimality. Simple paths suffice, and $B_j=A_j-z_{jj}$ works.

Add the same uniform random number in $[0,1)$ to every potential and take floors. Each difference $D_{ij}$ is a nonnegative integer, with mean $A_i-B_j$, taking the two neighboring integer values or just one. Hence $\Pr(D_{ij}\ge1)=\min(1,A_i-B_j)\ge z_{ij}$. Put the rounded diagonal equal to $D_{jj}\in\{0,1\}$. Off diagonal use a Bernoulli one only on $D_{ij}\ge1$, thinning to marginal $z_{ij}$ (zero if the event is null). The integer potentials certify that the diagonal remains optimal in every rounded matrix by summing the inequalities over a permutation. Thus $M_*$ is preserved in expectation. Convexity of $Q$ proves (3).

Rearranging (3) gives $2lH\le 4lu+6l^2-Q$. Take expectations and use $\mathbb E u=N\rho$ to obtain (1).

**Binary gap.** Define $J=9l^2+3lu-Q$. For binary sites an exact template gives zero. All other boxes have $J\ge 9l-4$. To see this, first consider binary residue means ($z_{ij}=0$ or $l$). Scaling the nine-site check gives $J\ge5l^2\ge9l-4$ off the six templates. If some $z_{ij}$ is interior, $l\ge2$. Since $J$ is concave, with this one entry fixed its minimum is bounded below by the minimum at endpoints of all the other entries. For the chosen entry $w$, the value equals the chord between $0,l$ plus $4w(l-w)$ by the diagonal coefficient of $Q$. At most one endpoint is a template. With neither endpoint perfect the gap already follows. With one perfect, the other is exactly one entire class flip away and has $J=5l^2$ by substitution. At integer distance $d'$ from the perfect endpoint the defect is $9ld'-4d'^2$, minimized for $1\le d'\le l$ at 1. Taking expectations yields (2).

**Sharp constants at the target mean.** In a $3\times3$ residue array put ones at $(0,1),(0,2),(1,0),(2,0)$ and zeros elsewhere. Mix this array with the empty one in proportions $3/4,1/4$, repeating periodically with uniform origin. The four-one array has $(Q,M_*,H)=(16,2,3)$ for $l=1$. Both arrays have $H/N=1/3$, and the mixture has $f_3=2/3$, attaining (1) even for exact star weight. For (2) repeat a box periodically after flipping just one site of a template. Mix additions and removals equally to restore the mean. Every translated box has $J=N-4$ and is bad. Mixing with perfect templates gives sharpness down to arbitrarily small error. Uniform origins in these constructions are essential for stationarity.

## 5. Finite resolution and calibration

All bounds have a form that does not identify an unresolved peak with a delta function. A *window mass* means true spectral weight bounded below **inside** a specified region. It requires a resolution analysis of the integrated counts.

For $|w|\le d$ modulo one,
$$
 F_L(w)\ge 1-\frac{10}{3}(L^2-1)d^2 .
$$
Expand in differences of site indices, use $1-\cos u\le u^2/2$, $\pi^2<10$ and the mean squared difference $(L^2-1)/6$. For example $\pi<22/7$ follows by integrating $x^4(1-x)^4/(1+x^2)$ from 0 to 1, which gives $22/7-\pi$. For products subtract the sum of the individual losses and truncate below at zero.

* **UUD windows.** Take four disjoint boxes about $S(2/3)$ of half-widths $d_i$ in the primitive coordinates. Multiply their total $\sigma$ mass by $w=\max(0,1-\frac{10}{3}\sum_i(L_i^2-1)d_i^2)$ for a valid lower bound on $G$. A synthetic example uses $(3,3,2)$, $d_i=1/200$, $\rho=1/3$, and at least $0.99$ of the variance budget in these windows. Then $w=11981/12000$, $\eta\le4627/400000$. Mean normalized absolute error is at most $1.157\%$, and in the binary case at most $5.949\%$ of the 18-site boxes can contain even one error after the best fit. These are specifications, not observations.
* **Joint test.** Use disjoint symmetric windows near the two stars with $|\theta\mp q/2|\le d_q$ in each appropriate sign. Replace $450\sigma(S(q))$ by $450\max(0,1-\frac{10}{3}899d_q^2)$ times the corresponding total window mass in the line version. For $d_q=1/200$ the multiplier apart from 450 is $11101/12000$. Only rows with $h=0$ are free of a required upper bound on the corresponding contrast. At exact centers even the pair of lower bounds $(f_3,f_{10})=(0.90,0.08)$ is impossible under the hypotheses, although their sum is below one.
* **Shorter filter for the parent center.** The single-star row 1 also holds for $Y'=9\mathbb E|\sum_{j=0}^9 n_{R+jt}e^{-2\pi i3j/10}|^2$. For a binary decagon with $k$ occupied positions the squared sum is at most $e_0 k/30$ by the same consecutive-arc argument and eleven comparisons, with equality at $k=0,4$. Convexity extends this linear bound to the cube. Thus $Y'\le 3e_0\rho$. The weight at the positive center still has coefficient 900. At $d_q=1/200$ the factor is $3967/4000$. At the target mean the four windows around $3/5$ together can carry less than $0.7164$ of the variance budget, even if they contain incommensurate or multiple peaks.

If the instrument has a known normalized nonnegative resolution kernel, a simple conservative correction is available. Suppose measured weight in a detector region is at least $I_-$ in $\sigma$ units. The probability that a true event **outside** a larger target window is counted in the detector region is at most $\epsilon<1$. Then the true mass of the larger window is at least $\max(0,(I_--\epsilon\rho(1-\rho))/(1-\epsilon))$. This follows by bounding the detection probability inside by one. Use corrected common units and subtract other sources first. Large transverse acceptance can make a bound uninformative. It cannot justify assigning all weight to the exact star.

For an uncertain mean and cap, a particularly simple exclusion from row 4 in physical units is
$$
 P_{2/3}+\gamma P_{3/5}\le\frac43 C(C-M).
$$
Use the corresponding attenuated lower bounds for windows. For $C\ge |M|$, the right side grows with $C$ and decreases with $M$. A simultaneous upper bound on $C$ and lower bound on $M$ suffice. Equivalently the measured powers require $C\ge (M+\sqrt{M^2+3(P_{2/3}+\gamma P_{3/5})})/2$. Failing the bound rejects the joint assumptions, including any incorrect cap or absolute normalization. An excess does not select a new ordering vector.

## 6. If the parent-like star is seen, where must its harmonics be?

The parent experiment specifically raised the possibility that a special sequence of equal Ising moments might hide all higher harmonics. A test of the analogous scenario in P can be made without any absolute form-factor scale, provided **relative** intensities are corrected.

### Theorem 3. Two sharp minimax floors

On a ten-site word along $t$ put
$$
 k=\sum_{j=0}^9 z_j,\quad
 J_h=\mathbb E\left|\sum_{j=0}^9 z_j e^{-2\pi i 3hj/10}\right|^2
     =100\int F_{10}(\theta-3h/10)\,d\sigma,\quad 1\le h\le5.
$$
For binary words, with **any** distribution,
$$
 \lambda J_2+(1-\lambda)J_3\ge u J_1,\qquad
 u=\frac{3-r}{3+3r},\quad \lambda=1-\frac{6+2r}{6+6r}. \tag{4}
$$
In particular $\max(J_2,J_3)/J_1\ge0.078689\ldots$ for nonzero fundamental. For the stronger test let $v=4/(12+4r)$, $\mu=(1+v)/2$, $c_1=(1+r)/8$. Then
$$
 \mu J_2+(1-\mu)J_4\ge v J_1+c_1(10-3\mathbb E k)
                           -\tfrac12\mathbb E[(k-3)(k-4)]. \tag{5}
$$
If $\rho=1/3$ and $k\in\{3,4\}$ almost surely, the right side is $vJ_1$, so $\max(J_2,J_4)/J_1\ge0.190983\ldots$. This count hypothesis is the smallest possible word-count variance at that mean for binary moments. The penalty at the target mean is half the excess of $\operatorname{Var}(k)$ over $2/9$.

For bounded variable moments subtract $(1-u)\mathbb E V_z$ from the right of (4) and $(3/2-v)\mathbb E V_z$ from the right of (5), where $V_z=\sum z_j(1-z_j)$. These follow by the rounding argument in §3.3. Here $\mathbb E V_z=10[\rho(1-\rho)-\int d\sigma]$, so even an incomplete lower bound on the static variance gives a conservative upper bound on the correction. A sinusoid of small amplitude need not show any higher harmonics.

**Proof and optimality.** In phase-index order $i=3j\bmod 10$, any occupied subset $S$ gives the individual scores $\sum_{i,l\in S} C_{h(i-l)}$ with the same $C$ table as before. `harmonic_bounds` checks (4) and (5) exactly for the $2^{10}$ subsets before taking expectations. The following mixtures, repeated periodically with uniformly translated origins along $2R_x$, prove the floors optimal even for the maximum over **all** four higher channels $h=2,3,4,5$.

* Let $A_k=\{0,\ldots,k-1\}$ in phase order. Put $p_4=3-r$, $w=10/[3(5-p_4)]$. Use $A_4,A_5,\varnothing$ with weights $wp_4,w(1-p_4),1-w$. The average count is $10/3$. Then $J_2=J_3=uJ_1$, with $J_4,J_5$ no larger.
* Use $A_3,\{0,1,3\},A_4$ with equal weights. Then $J_2=J_4=vJ_1$, with $J_3,J_5$ no larger and the required count distribution. Both statements are direct substitutions checked in the script.

**What to measure.** In an incoherent mixture of truly ten-class axial waves on the two orientations, the spectrum lies on the decagon grid. $F_{10}$ selects just one phase index, so $J_h$ for $h=1,2,3,4$ is proportional to the sum over the two axes at one sign, equally to half the full star sum. Fold by even reciprocal translations. The target axial magnitudes in conventional units are

| $h$ | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|
| folded coordinate | $3/5$ | $4/5$ | $1/5$ | $2/5$ | $1$ |

The fifth is self-conjugate and the two axes there differ by a reciprocal vector. Count it once in the phase channel. Neither test needs it. One can move the difficult small-$Q$ third harmonic to a higher zone. In this class, corrected upper limits below 5% on both second and third would reject **every** saturated ten-class mixture. Limits of 10% alone would not, as the first witness shows. These percentages illustrate required sensitivity. No parent-compound counts enter the test.

For general textures the $J_h$ are **filtered powers** and can include diffuse scattering. A coherent two-axis pattern can put weight in mixed wavevectors. A detuned or disordered wave can put weight between harmonics. For one conservative conversion let $B_h$ be the mass in the slab of half-width $d<1/20$ around $\theta=3h/10$, and $R_{\rm out}$ the mass outside the ten slabs (include the zero slab in that union). Then
$$
 (1-330d^2) B_h \le J_h/100\le
 B_h+\frac{10d^2}{4(1/10-d)^2}\,\rho(1-\rho)+R_{\rm out}.
$$
The lower bound follows from §5. For the upper bound use $F_{10}(w)=\sin^2(10\pi w)/(100\sin^2(\pi w))$ on every other slab, with $|\sin\pi w|\ge2\,\operatorname{dist}(w,\mathbb Z)$. At $d=1/200$ the leakage coefficient is $5/722$. Bounds only on a handful of axial peaks cannot upper-bound a whole slab without a support or remainder constraint.

## 7. A phase-sensitive cross-check when the local cap is unknown

The cap is a substantive input. With just the uniform component and conventional elastic intensities, even exact $S(2/3)$ peaks need not imply UUD. For example, the triples $(-1,1,1)$ and $(5/3,-1/3,-1/3)$ have the same mean $1/3$ and opposite deviations, hence identical intensities. Another ambiguity is between a coherent sum of two independent axial waves and an incoherent collection of single-axis domains. These are physical reasons to avoid interpreting two observed arms as proof of a particular motif.

Assume now only a uniform component $M$ common to the domains and exactly the period-three axial star for the deviations. No cap is used in this section. In each domain write
$$
 m=M+X_i+Y_j,\qquad i=2R_x\bmod 3,\quad j=2R_y\bmod 3 .
$$
The two triples are centered. Their indices sample the product measure because $(i,j)$ is an invertible linear image of the two primitive in-plane indices modulo three. Their variances $V_x,V_y$ are the two conjugate-pair powers, with $V=V_x+V_y$. Allow the triples to vary between domains.

Consider a calibrated local longitudinal line with a linear, translation-covariant, tetragonally symmetric transfer from U moments. For a Si/P orbit above or below a uranium column, in-plane reflection symmetry gives a real multiplier at these axial vectors and fourfold symmetry makes it common, say $A$. The two heights must have the same longitudinal response or be resolved. In a simple five-neighbor example this multiplier is $A_{\rm axial}+4A_{\rm diagonal}\cos(2\pi/3)=A_{\rm axial}-2A_{\rm diagonal}$, whereas the uniform coupling is $A_{\rm axial}+4A_{\rm diagonal}$. A Knight-shift slope alone cannot give its sign or rule out cancellation. [P/Si NMR, Fig. 1, Table I and hyperfine discussion](https://arxiv.org/pdf/1609.06702) and [the analogous UAu₂Si₂ local-site analysis](https://arxiv.org/pdf/1712.03469) motivate the distinction. Neither supplies $A$ in this high-field P phase.

Suppose $A\ne0$ is common, the domains are sampled by volume, and we have the centered line moments after deconvolving independent broadening and correcting instrumental and transverse-field shifts. The ideal line is $A(X_i+Y_j)$. Write $K$ for its fourth central moment divided by its variance squared and $\bar V=\mathbb E_{\rm dom}V>0$. Then
$$
 K-\tfrac32=
 \frac{3\operatorname{Var}_{\rm dom}(V)}{2\bar V^2}
 +\frac{3\,\mathbb E_{\rm dom}(V_x V_y)}{\bar V^2}. \tag{6}
$$

Indeed each zero-sum triple has fourth moment $3/2$ times variance squared by expansion. The sum has fourth moment $3V^2/2+3V_xV_y$. Mean and variance of the centered ideal line then give (6), independent of the size and sign of $A$. For example equal-strength single-axis domains with arbitrary populations give $K=1.5$, whereas a homogeneous equal-arm coherent wave gives $K=2.25$ for **all phases**. A positive excess alone could represent domain amplitude variation. For $0<\alpha\le1/2$ and $\tau>0$, the volume fraction with $V\ge\tau\bar V$ and each arm at least $\alpha V$ is at most
$$
 \frac{K-3/2}{3\alpha(1-\alpha)\tau^2}.
$$

At $K=3/2$ all domains are single-axis with common variance. For a centered triple $z$ with third moment $m_3=z_1z_2z_3$, expansion gives
$$
 \prod_{i<j}(z_i-z_j)^2=27(V^3/2-m_3^2).
$$
Thus if the standardized skewness after correcting the sign of $A$ is $-1/\sqrt2$, every triple must attain that same lower endpoint. Each is $(-2d,d,d)$ up to permutation, $d=\sqrt{\bar V/2}$. Even without an absolute hyperfine scale, absolute neutron power and an independently isolated $M>0$ can now test $\bar V=8M^2$. Exactly then $m=(-3M,3M,3M)$ up to translation and orientation. The converse holds under the same hypotheses. Unknown sign leaves the reflected counterexample above. Real P disorder, selective relaxation, unequal local transfer, extra modes, a distribution of uniform shifts or a line with uncontrolled tails can invalidate the inference. Counting apparent peaks alone does not implement this test.

### 7.1. Stability without a pointwise cap

There is a quantitative version that uses the fourth moment even if the skewness is close to, but distinguishable from, its limiting value. For $M>0$ set $Z=(m-M)/(2M)$ and let
$$
 R_4=\mathbb E[(Z+2)^2(Z-1)^2]
 =\mathbb E Z^4+2\mathbb E Z^3-3\mathbb E Z^2+4 .
$$
In the exact star model of Section 7 the calibrated line supplies these standardized moments after scaling its variance to $\bar V/(4M^2)$ and correcting the sign. In each box of Section 4 use the normalized Euclidean norm $\|w\|^2=N^{-1}\sum w_i^2$, and let $P$ be the orthogonal projector onto the four characters used in $Q$. More generally put $D_\perp=\mathbb E\|(1-P)Z\|^2$. In the exact model $D_\perp=0$. With extra modes it equals the site variance of $Z$ less the filtered power $\int W\,d\sigma_Z$ in the notation of Section 4, now using the covariance of $Z$. In this generalization $R_4$ must be a moment of the **site** distribution. A ligand line with different transfers for the extra modes no longer supplies it directly.

For the six centered templates $\mathcal T$ taking values $-2,1,1$,
$$
 \mathbb E\min_{T_0\in\mathcal T}\|Z-T_0\|^2
 \le D_\perp+
 \left(\sqrt{\tfrac{12}5 R_4}+\sqrt{\tfrac{22}5 D_\perp}\right)^2. \tag{7}
$$
In particular the right side is $12R_4/5$ under exact star support. This compares directly with equal physical moments $\pm3M$ in mean square, measured in units of $(2M)^2$.

**Proof.** Round $Z$ sitewise to the nearer of $-2,1$, obtaining $B_0$. Since the farther level is at distance at least $3/2$, $\mathbb E\|Z-B_0\|^2\le4R_4/9$. Write $B_0=1-3n'$ for a binary array $n'$. In the notation of Section 4 one has
$$
 \min_{T_0}\|B_0-T_0\|^2=9H/N,\qquad
 \|(1-P)B_0\|^2=9J/N^2.
$$
The refined inequality $3J\ge5lH$ follows on the nine-site binary cube by the same 512 comparisons (`tiles`). It extends to every $l$ by scaling and the same diagonal-preserving rounding as in (3), since $J$ is concave and $H$ is affine on the chosen optimal-assignment region. The cross array in Section 4 attains equality. Therefore the first squared distance is at most $27/5$ times the second. Subtract the perpendicular part to get $\|PB_0-T_0\|\le\sqrt{22/5}\|(1-P)B_0\|$ for the best rounded template. The triangle inequality and Cauchy–Schwarz give
$$
 \|PZ-T_0\|
 \le \sqrt{27/5}\,\|Z-B_0\|+\sqrt{22/5}\,\|(1-P)Z\|.
$$
Take root mean squares, then restore the perpendicular part by orthogonality. This proves (7) without assuming near-perfect phase locking or a fixed domain ratio.

## 8. Consequences for PC-009078

**What is ruled out already by logic.** A one-third mean and saturated collinear sites do not alone force period three. For instance the primitive axial sequence $+,+,+,+,-,-$ has the same mean as UUD but period six in $2R_x$. A small-amplitude wave $m_R=C/3+(C/2)\cos(2\pi(3/5)R_x)$ also obeys the cap and has no period-three peak. Witness B gives a fully saturated, spatially homogeneous-mean alternative with strong parent-like weight and a weak period-three peak. These are kinematic counterexamples to inference from the mean. They do not claim identical microscopic free energies or simulate a transport experiment.

**Measurements that would decide cases.**

1. Use the same composition, field bin, pulse branch and temperature for magnetometry and diffraction. Locate both steps on that specimen. Include measurements below, within and above the plateau to separate backgrounds and test whether the structure changes within it. Resolve the axial split of $1/15$ conventional reciprocal units between the candidates. Search both orientations and more than one reciprocal zone, with scans in the transverse and stacking directions. Check the average U lattice, search possible additional vectors and isolate the longitudinal component using polarization information or independent magnetic reflections with different scattering geometry.
2. Extract integrated static magnetic weights with uncertainties for background, pulse exposure, field binning, resolution, absorption, extinction, nuclear contamination, U form factor and magnetic polarization. For a collinear $c$-axis signal the geometrical factor is $1-(\widehat{\mathbf Q}\cdot\hat{\mathbf c})^2$. Extra non-U amplitudes can interfere and require separation. A bulk magnetization step is insufficient to supply either $M$ or $C$. If using an offset to model a field-polarized background, the equal-moment conclusions apply to the residual component. Report full-site equality only with the corresponding full-site calibration.
3. A $2/3$ peak locates a component. With the cap, the absolute star weight gives (1) and, for binary sites, (2). Without a reliable cap, test (6), skewness and (7) with independent local data. In particular a homogeneous two-arm wave of comparable strengths has a measurable kurtosis excess. If there is neither a cap nor local information, even the exact elastic intensities and net moment can have the ambiguity in Section 7.
4. A resolved intrinsic $3/5$-like peak outside the period-three windows excludes a pure UUD texture in the measured volume if it belongs to that state. Use (4)–(5) with appropriate support assumptions to test squaring. A different propagation vector, multiple phases and additional spin components remain possible. A null scan confined to one direction or one field does not settle the card.

**Scope of verification.** The standalone verifier checks the finite inequalities, spectra of the witnesses, rational enclosures, polynomial identities, example bounds and deliberate false variants. The analytical steps include spectral averaging, the assignment rounding proof, convex interpolation and the experimental interpretation. They are given above and are not machine-formalized. No external computed phase diagram, fit, unpublished measurement or theorem about a microscopic uranium Hamiltonian is used. The actual high-field P vector, the local moment scale and the phase arrangement remain undetermined.


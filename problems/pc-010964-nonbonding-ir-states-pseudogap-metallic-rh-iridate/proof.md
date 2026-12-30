# Can a separate Ir spectrum account for the missing weight?

**PC-10964 · Partial Result**

We give three tests of the nonbonding interpretation of metallic
$\mathrm{Sr_2Ir_{1-x}Rh_xO_4}$ at $x=0.15$. The first uses published
photoemission curves. The other two use an explicitly specified random
alloy. They distinguish three statements that have different experimental
consequences.

1. A single residual line shape, added with different intensities, explains
   the occupied-side losses at X and at the crossings.
2. A large projection onto combinations of Ir orbitals that cancel direct
   hopping into Rh signals a large *separate* spectral contribution.
3. Counting those combinations gives their total additive spectral weight.

We find a conditional obstruction to 1, an exact counterexample to 2 with
unfolded spectra, and bounds on 3 valid even with Hubbard interactions.
These tests do not establish the cause in the material.

## 1. What is being tested

The [proposal, pp. 3–4 and Fig. 4](https://arxiv.org/pdf/2103.03056#page=3)
uses the residual count $N(1-2x)$, with the more direct evidence for
residual bands coming from **Ru** substitution. It leaves room for dispersion
and mixing in the Rh case. Neither a universal residual line shape nor
exact cancellation of hopping is a necessary part of that broad proposal.
We test these quantitatively defined specializations.

Our experimental inputs are from the [15% Rh data, Fig. 4(c) and Sec. IV B](https://arxiv.org/pdf/1907.01247#page=6).
The authors find a roughly 30 meV leading edge at X, with strong variations
across geometries at the crossings. See also the
[earlier Rh study](https://arxiv.org/abs/1801.01459) and the
[alternative interpretation involving arcs](https://www.nature.com/articles/ncomms11367).
X is the pocket centre. A contribution at X from a band with maximum above
the chemical potential may be a tail. We test changes in the intensity
distribution, without identifying a leading-edge position with a pole or a
gap in the density of states. Adding a positive spectrum to a fixed
itinerant spectrum can increase an occupied shoulder relative to the edge.
It cannot lower the absolute intensity at fixed energy without some
redistribution, change of the itinerant part, or interference.

## 2. A test that allows different itinerant curves

Use energy relative to the Fermi level. Work with the measured intensity
after subtraction of a constant offset in each trace. Allow arbitrary
positive overall gains. For each geometry $i$, extract three **linear**
observables $Y_i=(A_i,B_i,C_i)$.

* $A$ is a single mean near $-199$ meV.
* $B$ sums the means near $-35$ and $+35$ meV.
* $C$ is twice the mean in a symmetric interval of about 10 meV centred
  at zero.

The occupied-only anchor avoids needing data at $+199$ meV. The reflected
bins nearer zero reduce sensitivity to simple Fermi cutoff effects.
We require $A_i>0$.

**Hypothesis H.** At this level of observation suppose

$$
 Y_i=M_i+a_i n,\qquad
 0\le M_{iA}\le M_{iB}\le M_{iC},\qquad
 a_i\ge0,\quad n\in{\mathbb R}^3_{\ge0}.
$$

The metallic contribution $M_i$ can vary independently between traces.
The residual contribution has common shape after response and
geometry-dependent intensity. An incoherent sum over strictly local
emitters with one common spectrum, energy independent relative matrix
elements and common energy response has this separability. One dispersive
band with strongly changing orbital composition need not have it.

The ordering is an assumption about three observables of the undepressed
itinerant signal. One sufficient condition is that its nonnegative
*measured* curve $m$ has $m(-E)+m(E)$ decreasing weakly with $E\ge0$.
Then the central and reflected bins obey the order, and including the
unmeasured positive-energy partner could only increase the anchor.
For example, with an even intrinsic spectrum decreasing in $|E|$,
a Fermi factor with $f(E)+f(-E)=1$, and convolution with a nonnegative
even resolution kernel decreasing in $|E|$, the reflected sum is the
convolution of that spectrum with the kernel. This convolution decreases
with distance from zero since both factors superpose centred interval
indicators and the overlap of two intervals decreases with separation.
At X there is no general particle-hole symmetry. The assumption there can
instead be checked directly on predictions for the tail. A deeper occupied
band, momentum averaging, a structured background, or a second maximum
can violate it. A metal need not satisfy H.

### 2.1 Loss inequality and its sharpness

Write $d_i=(A_i-B_i)/A_i$, $e_i=(B_i-C_i)/A_i$.
If $d_j>0$ and $e_i>0$, **H implies**

$$
 \boxed{d_j+e_i\le1.} \tag{1}
$$

Indeed a positive first loss requires $a_j>0$ and $n_A>n_B$.
A positive second loss requires $a_i>0$ and $n_B>n_C$.
Each $a_l n_A\le A_l$. Thus $d_j\le1-n_B/n_A$ and
$e_i\le(n_B-n_C)/n_A\le n_B/n_A$. Also
$a_l n_A/A_l\ge 1-C_l/A_l$. This last bound on the required anchor
fraction holds even with separate shapes in each trace.

For data with both maxima $d_*=\max d_i$, $e_*=\max e_i$ positive,
(1) for all pairs is sufficient at the three-observable level as well.
Take $a_i=A_i$, $n=(1,1-d_*,1-d_*-e_*)$.
The remainder starts at zero and has successive increments
$A_i(d_*-d_i),A_i(e_*-e_i)$. Thus this is a sharp feasibility test
for the stated cone. It does not guarantee a physical realization of
three arbitrary bin values.

Even allowing distinct residual shapes $n_i$, a positive early loss gives
$n_{jB}/n_{jA}\le1-d_j$. A positive late loss gives
$n_{iB}/n_{iA}\ge e_i$ when $n_{iA}>0$. If $n_{iA}=0$, the late
loss requires an entirely new contribution at B. In particular the
ratio of the two B/A shape ratios must be at least $e_i/(1-d_j)$ for
positive denominators.

How much metallic ordering must fail to keep the common shape?
For the nominal pairs below, both losses are in
$(0,1]$. Then
$$
 d_j+e_i-1\le
 \frac{(M_{jA}-M_{jB})_+}{A_j}+
 \frac{(M_{iB}-M_{iC})_+}{A_i}.
$$
Subtract the corresponding terms from the two losses. If either
remainder is nonpositive, their sum is at most one. Otherwise both
residual losses are positive and the proof of (1) bounds the sum.

### 2.2 Reproducible figure measurements

Use [arXiv:1907.01247v1, page 6](https://arxiv.org/pdf/1907.01247v1#page=6),
Fig. 4(c), coloured curves only. The black reference has a different
energy axis. Blue, green and gold denote $\Gamma X_3,\Gamma X_2, \Gamma'X_2$, respectively. F denotes the paper's crossing traces.
The results below are about the **published rendering**, conditional on
its fidelity. They are not raw counts. No error bars for the raw
measurements are inferred from the rendering.

For an independent transcription use the 3214 by 1970 RGB JPEG
(object 200 in the PDF used here, DCT stream of 806807 bytes).
Its SHA-256 is
`e5d5697909107634ca275539fa773ddf0d91f4114fae8467decb10c01727b2dd`.
Decode at native size (libjpeg-turbo 3.2.0, `djpeg -pnm`, default settings).
The pixel bytes after the P6 header have SHA-256
`2b527f92fc3500e9ced43d94994906f3aef2c3c03db460add3cd8b7d6d32b5d0`.
Coordinates start at zero at the upper left. At each selected column
scan rows $200\le y<460$ for X and $460\le y<700$ for F.
With RGB values $r,g,b$ in 0–255, keep pixels satisfying

| Colour | Rule |
|---|---|
| Blue | $b-\max(r,g)>75$ |
| Green | $g-\max(r,b)>50$ |
| Gold | $r-b>60,\ r>g+10,\ g-b>20$ |

Record the sum of the minimum and maximum retained row indices.
This gives twice the centre ordinate. `TRACE` in the verifier contains
these integers. Use X blue and gold and all three F curves. X green
is obscured in parts of these windows. There is no interpolation of
missing columns. The figure is the external data input. The offline
verifier starts at these transcribed coordinates.

The lower ticks around columns 2444, 2633, 2822–2823, 3011–3012 give
about 1.057 meV per column. Take centre 2822.5. Every mean uses ten
consecutive columns starting at the given index, inclusive.

| Quantity | Start | Operation |
|---|---:|---|
| A | 2630 | single occupied mean |
| B | 2785 and 2851 | add reflected means |
| C | 2818 | double the mean |
| Alternative A | 2670 or 2710 | about −156 or −114 meV |
| Far-side check | 2860 | about +44 meV |

A mean intensity is $z_i-\bar y$. The nominal zero rows $z_i$
are rounded choices near the plateaux above the Fermi level. For
comparison the far-side mean rows are 449.40, 457.75, 683.10, 686.50
and 690.00 in table order. Positive-energy tails or plotting offsets
could shift the true zeros.

| Trace | $z_i$ | A | B | C | Minimum residual fraction at A under metallic ordering |
|---|---:|---:|---:|---:|---:|
| X blue | 451 | 127.25 | 60.80 | 34.50 | 72.8% |
| X gold | 458 | 148.55 | 50.95 | 17.60 | 88.1% |
| F blue | 684 | 127.05 | 137.90 | 67.40 | 46.9% |
| F green | 687 | 153.50 | 69.85 | 25.90 | 83.1% |
| F gold | 690 | 113.15 | 32.70 | 12.60 | 88.8% |

Percentages are rounded down. They are fractions of a photoemission
observable at the anchor, with no conversion to orbital counts.

### 2.3 Results and sensitivity

For X gold and F blue the left side of (1) is
$(148.55-50.95)/148.55+(137.90-67.40)/127.05\simeq 1.211917$.
Replacing X gold by F gold gives approximately $1.265903$. Thus the
crossing-only obstruction survives dropping the assumption at X.

Vary **each mean ordinate and each trace zero independently** by
up to $r$ pixels. Keep the same zero in every bin of a trace.
Each loss has affine numerator and strictly positive affine denominator
throughout the tested boxes. Its value on a segment lies between those
at the endpoints, so its minimum occurs at a vertex. We minimize the
two losses separately as they use distinct traces. Allowing even
unphysical corners only weakens the test. The entries below are lower
bounds rounded down.

| Anchor start | $r$ | X gold + F blue | F gold + F blue |
|---:|---:|---:|---:|
| 2630 | 2 | 1.08008 | 1.11721 |
| 2630 | 3 | 1.01592 | 1.04463 |
| 2670 | 2 | 1.02908 | 1.05168 |
| 2710 | 1 | 1.04928 | 1.05447 |

At radius two for the main anchor, the required F blue residual
B/A ratio is at least **1.20 times** the X gold ratio and **1.32
times** the F gold ratio, subject to the positivity qualifications in
Section 2.1. Recentring by $j=-2,-1,0,1,2$ columns shifts the start of C by
$j$ and the positive B partner by $2j$. At radius two both loss sums
still exceed 1.008 for every such integer shift. Radius four at the
nominal centre no longer certifies both violations. These are deterministic
sensitivity tests, without a statistical confidence interpretation. The
windows were selected after seeing the plot.

The nominal triples all admit two common nonnegative residual shapes
$(1,1/6,0)$ and $(1,5/4,0)$ with a flat metallic triple $C_i(1,1,1)$.
Indeed put $v_i=(B_i-C_i-(A_i-C_i)/6)/(5/4-1/6)$ and
$u_i=A_i-C_i-v_i$. Both coefficients are strictly positive in all five
rows. This exactly reconstructs the three observables, with no claim
about the intervening energies, the separate signs of energy in B, or the
microscopic identity of either residual. The data reduction cannot by
itself exclude a richer residual spectrum.

### 2.4 An independent test without the metallic ordering or a zero estimate

Suppose that the three F curves were mixtures of any **two** fixed
measured functions with energy-independent coefficients, arbitrary
constant backgrounds and gains. At four energy windows their three
columns, after subtracting the fourth row, would span at most two
dimensions. This permits arbitrary shapes, signs and Fermi factors
absorbed into the two functions.

Use the mean **row ordinates**, with columns F blue, F green, F gold
and starts $2630,2710,2785,2818$. The array is

$$
 \begin{pmatrix}
 556.95 & 533.50 & 576.85\\
 540.80 & 534.40 & 599.05\\
 552.80 & 617.70 & 657.30\\
 650.30 & 674.05 & 683.70
 \end{pmatrix}.
$$

Subtract row four from rows one through three. Their determinant is
$142970.122375$ in cubic pixels. The determinant equals a four-row
determinant with final column ones, so is affine in each original entry
separately. The minimum over independent three-pixel errors in all
twelve means is $4566.127375>0$, testing all $2^{12}$ vertices.
With the last row instead from 2860 the minimum is $21320.002>0$.
Both boxes admit a sign change at radius four. The rank test rejects a
fixed two-function account within the smaller boxes. Momentum-dependent
metallic shapes, backgrounds, or matrix elements can evade this test.
It is distinct from (1), which allowed separate metallic shapes.


## 3. Which Ir combinations have a separate spectrum?

### 3.1 Explicit model

Consider a periodic square lattice with $N$ sites, one effective
Kramers doublet per site, and Rh subset $R$. $P$ is the diagonal Rh
projector, $I_R=1-P$ projects onto Ir, and $G,G_d$ are the axial and
diagonal nearest adjacency matrices (four neighbours each). The notation
$I_R$ always denotes the complement. We work per pseudospin, using
real, spin-independent hopping. The model assumes projection to the
spin-orbit $J_{\mathrm{eff}}=1/2$ doublet, without deriving it or treating the other orbitals.
Take $t>0$, real $\beta$ and the one-body matrix
$$
 h=tG-\beta t I_R G_d I_R + \epsilon I_R+\epsilon_R P. \tag{2}
$$
The diagonal-neighbour term acts only on Ir–Ir pairs. Thus all direct
Rh–Ir hopping is axial, an important assumption. The clean Ir dispersion is
$$
 \epsilon+2t(\cos k_x+\cos k_y)-4\beta t\cos k_x\cos k_y.
$$
For $\beta>1/2$ the maxima are at the X points, by maximizing a bilinear
function over the square of cosines. This is a minimal pocket model.
We add $U\sum_{j\in{\rm Ir}} n_{j\uparrow} n_{j\downarrow}$, $U\ge0$,
in Section 5. Local Rh interactions there can also be present. All
onsite energies incorporate the chemical potential.

The direct nonbonding space and its orthogonal projector are
$$
 K=\{v:Pv=0,\ PGv=0\},\qquad \Pi=\operatorname{proj}K .
$$
This is a linear-combination definition. Individual Ir sites with no
Rh neighbour span only a subspace of $K$. Dimension counting gives
$\dim K=N-|R|-\operatorname{rank}(PGI_R)\ge N-2|R|$.
For $U=0$ the maximal invariant Ir-only space is
$$
 D=\left(\operatorname{span}\{h^a|r\rangle:r\in R,\ 0\le a<N\}\right)^\perp
   \subseteq K. \tag{3}
$$
Indeed the span stabilizes by dimension, since once unchanged it is
invariant. Its orthogonal complement is invariant by Hermiticity. Every
invariant Ir-only space is orthogonal to each generator. Finally $Phv=0$
for $v\in D$ gives $PGv=0$. By spectral decomposition $D$ is the
sum of the Ir-only parts of the energy eigenspaces, including all
possibilities at degeneracies.

This definition also maximizes an additive spectral weight. If a
positive matrix measure is subtracted from the spectral measure of $h$
leaving a positive remainder, at each eigenvalue the subtracted matrix
is bounded above by its spectral projection. Its range is therefore in
the eigenspace, as a positive matrix annihilates any vector of zero
quadratic form. If the subtracted measure is Ir-only its range lies in
$D$, and it is bounded by the projection onto that part of the
eigenspace. Taking those projections achieves the bound. This argument
is made **before** broadening.

### 3.2 Exact unfolded calculation at 15%

On a $4\times5$ torus put three Rh uniformly without replacement.
Use energies in meV,
$$
 t=100,\quad\beta=3/4,\quad\epsilon=-200,\quad\epsilon_R=-300,
 \quad U=0,\quad\eta=20.
$$
The parameters are illustrative. We have no independent calibration of
their values for the material.
The clean energies at $X=(\pi,0)$ and $F=(\pi/2,0)$ are 100 and 0.
F is the clean crossing, without any claim that a disordered crossing
remains there. No filling calculation or experimental matrix element is
imposed.

Let $v_k(j)=\exp(i k\cdot j)/\sqrt{20}$. Unfold onto these original
one-site plane waves. Define $L=\eta[(h-E)^2+\eta^2]^{-1}$, the
negative imaginary part of the resolvent. With $u=\Pi v_k$ and
$w=v_k-u$,
$$
 \pi A(k,E)=\langle v_k,Lv_k\rangle
 =\langle u,Lu\rangle+\langle w,Lw\rangle+
             2\operatorname{Re}\langle u,Lw\rangle. \tag{4}
$$
The first term measures the projection onto K. The additive
invariant weight $\langle\Pi_Dv_k,L\Pi_Dv_k\rangle$ has zero
interference with the orthogonal remainder. Averaging (4) over all
1,140 configurations gives the following representative values for
$\pi A$ in ${\rm eV}^{-1}$. The last column is already contained
in the K column.

| Wave | Energy (meV) | Total | K | Complement | Cross term | Invariant D |
|---|---:|---:|---:|---:|---:|---:|
| X | −200 | 2.096 | 0.540 | 0.837 | 0.719 | 0 |
| X | −35 | 5.871 | 3.741 | 0.616 | 1.514 | 0 |
| X | −15 | 5.541 | 3.990 | 0.590 | 0.961 | 0 |
| X | 0 | 5.002 | 4.146 | 0.428 | 0.428 | 0 |
| F | −200 | 1.092 | 1.047 | 2.026 | −1.980 | 0.052 |
| F | −35 | 19.131 | 12.934 | 4.595 | 1.602 | 1.296 |
| F | −15 | 28.164 | 20.734 | 4.751 | 2.679 | 3.368 |
| F | 0 | 23.657 | 18.431 | 3.266 | 1.961 | 5.263 |

More strongly, the **unbroadened** averaged D measures at X and F are
exactly $0$ and $(2/19)\delta_0$, respectively. Here is the finite
certificate and its interpretation.

* The verifier labels sites $x+4y$, partitions all triples into 23
  orbits under translations and independent axis reflections, and
  checks disjointness and coverage. Reflections preserve each measured
  weight because they preserve the selected wave up to conjugation,
  and translations contribute only phase in the transformed basis.
* For every representative, orthogonalize the Rh vectors and their
  images for $K^\perp$, then continue to stabilization for $D^\perp$.
  The code uses integer directions and rational projections. It verifies
  invariance and containment directly. $\dim K=14$ throughout.
  The numbers with $\dim D=2,4,5,8$ are respectively $800,80,240,20$.
* The X projection on D vanishes in every orbit. The real and imaginary
  F components are waves on even and odd columns. A component survives
  intact if all Rh are on the opposite parity and otherwise projects to
  zero. The surviving wave has eigenvalue zero. These vector identities
  are checked before inversion. Each component has squared norm $1/2$.
  The mean mass is therefore
  $2\binom{10}{3}/(2\binom{20}{3})=2/19$.
* Real symmetric matrices give the sum of the real and imaginary
  quadratic forms. All inversions use integer elimination on a positive
  definite matrix with a positive common denominator and a direct
  multiplication check. The verifier includes an additional −115 meV
  slice.

There is stability of the subspace result under varying $\beta$.
The verifier checks that the computed $D^\perp$ is also invariant
under (2) at $\beta=0$. Hence D stays invariant for the entire
affine family. For each triple a nonzero maximal minor of the generating
matrix in (3) at $3/4$ is polynomial in $\beta$, so the dimension
cannot increase except at finitely many values. Thus for this cell D
and the projected vectors are the same outside a finite exceptional set.
The surviving F component has no diagonal hopping contribution because
it vanishes on Rh and $G_d$ annihilates the clean F wave. The
other columns in the table do depend on the parameters.

This proves that even a very large K projection can be misleading at
precisely the momentum used to diagnose the pseudogap. At F the
separate component here adds a peak at zero. Equation (4) includes
neither a Fermi factor nor instrumental response. These numbers are
a counterexample to a projection-based inference. We have not fitted
the intensities in Section 2.

## 4. Does an exact invariant band survive in large samples?

For the noninteracting family (2) on an $L\times L$ torus with
$m>0$ uniformly sampled Rh sites, at $\beta=0$ and also for every
$\beta$ outside a single countable exceptional set,
$$
 \Pr(D\ne0)\ \le\ L^2(1-1/(2L))^m. \tag{5}
$$
In particular, a positive fixed fraction of random replacements removes
all exactly Ir-only eigenvectors with probability tending to one for
generic diagonal hopping. Genericity does not certify any given nonzero
rational $\beta$.

At zero diagonal hopping an Ir-only eigenvector must be a clean
eigenvector vanishing at all Rh positions. Each clean eigenspace $V$
of dimension $d$ has $d\le 2L$, since fixing $k_x$ fixes
$\cos k_y$ at a prescribed energy. Its plane-wave basis gives
$\|\Pi_V |j\rangle\|^2=d/L^2$ at every site. After some samples let
the remaining subspace of functions vanishing there have dimension $l$.
Its projection diagonal sums to $l$, vanishes on the sampled sites,
and each entry is at most $d/L^2$. Hence at least $lL^2/d$ sites
give a nonzero evaluation functional. The next sample reduces dimension
by one with probability at least $l/d$. Iterating the conditional
expectation gives an expected remaining dimension at most
$d(1-1/d)^m$. Sum over energies and bound the probability of a positive
integer by its expectation. For $L=256$ and $m=\lfloor0.15L^2\rfloor$
the right side is below 0.0003.

For each configuration with $D=0$ at zero diagonal hopping, some
full-rank minor in (3) is nonzero there. It can vanish at only finitely
many values of $\beta$. Take the union over configurations and sizes.
Off this countable set the event of nonzero D is contained in the
corresponding zero-diagonal-hopping event. This proves (5). The same
vanishing-probability conclusion holds for independent occupations by
conditioning on $m$, which concentrates around $xL^2$. Equation (5)
controls exact cancellation only. Narrow resonances can persist.


## 5. A bound that allows interactions and finite spectral width

We now keep (2), allow the Hubbard term and use independent Rh
occupations with probability $p=3/20$, $q=1-p$. Let the square tori
grow, with $L\ge10$. All probabilistic bounds in this section hold
with probability tending to one, up to any fixed positive tolerance.
The estimates are uniform over stationary states for the given sample.
No magnetic order or absence of order is assumed.

### 5.1 Counting independent constraints

Write $d_K=\dim K/N$. We prove
$$
 0.70-o(1)\ \le d_K\le 0.70+\delta+o(1),\qquad
 0.00137672534<\delta<0.00137672535. \tag{6}
$$
The small terms here and below go to zero in probability.

Consider a linear dependence of the Rh rows of $PGI_R$. At every
Ir column the sum of coefficients on its neighbouring Rh rows is zero.
Thus an Ir site with only one such neighbour forces that coefficient
to vanish. This can be repeated after deleting forced rows.

Use Manhattan distance shells $S_0,\ldots,S_4$ about a candidate Rh
row at the origin. Apply just the following local rules.

1. For a Rh in $S_2$, force its coefficient to vanish if some
   neighbouring site in $S_3$ is Ir and all that site's other
   neighbours are Ir.
2. Force the origin if some Ir in $S_1$ has no remaining Rh neighbour
   in $S_2$.

Let $\delta$ be the joint probability that the origin is Rh and is
unforced by these rules. Any dependence is supported on sites unforced
by their own local tests. Hence the left nullity on Rh rows is at most
the number of such sites. Adding that nullity to $N-2|R|$ gives
$\dim K$. Any average of bounded fixed-radius functions of the
independent occupations has variance $O(1/N)$, by expanding the
variance and counting overlapping neighbourhoods. This proves (6)
given the local probability.

For completeness, the exact calculation on $1+4+8+12+16=41$ sites
works as follows. Condition on the origin being Rh and on the occupied
subset $S\subseteq S_2$ of Rh sites. Write $N_j(T)$ for the
neighbours of a set $T$ lying in $S_j$. Candidates $W\subseteq S_3$
are all sites having exactly one neighbour in $S$. A subset $Z$
of W all succeed as witnesses in step 1 with probability
$J(Z)=q^{|Z|+|N_4(Z)|}$. This counts shared neighbours only once.
The probability of **exactly** the successes $Z$ is
$$
 b(Z)=\sum_{Z\subseteq Y\subseteq W}(-1)^{|Y|-|Z|}J(Y).
$$
Indeed expanding the product of failure indicators on $W\setminus Z$
gives that sum. Let $h(S,Z)$ count sites in $S_1$ with no neighbour
in $S\setminus N_2(Z)$. They must all be Rh to avoid step 2.
Thus
$$
 \delta=p\sum_{S\subseteq S_2}p^{|S|}q^{8-|S|}
           \sum_{Z\subseteq W} b(Z)p^{h(S,Z)} . \tag{7}
$$
The inner sums are evaluated by subset differences, checking nonnegative
masses summing to one for every $S$. The verifier prints the resulting
fraction. The bound need not be the exact nullity density.

### 5.2 Interacting spectral measures and what an additive label means

Let $H$ denote the many-body Hamiltonian. In a stationary ensemble
diagonalized jointly with $H$, let the energies and probabilities be
$E_a,\rho_a$. Fix one pseudospin. For site annihilators $c_j$, set
$v_{ab,j}=\langle a|c_j|b\rangle$ and define the positive one-particle
spectral measure, including removal and addition,
$$
 {\cal A}(d\omega)=\sum_{a,b}(\rho_a+\rho_b)v_{ab}v_{ab}^*
                  \delta_{E_b-E_a}(d\omega).
$$
It integrates to the identity by the canonical anticommutation relations.
For $c(v)=\sum_j\bar v_j c_j$, set $L_a(v)=[c(v),H]-a c(v)$
with real centre $a$. Inserting energy eigenstates shows that
$\int(\omega-a)\langle v,{\cal A}(d\omega)w\rangle$ equals the
ensemble mean of $\{L_a(v),c(w)^\dagger\}$, and the second moment
on $v$ equals that of $\{L_a(v),L_a(v)^\dagger\}$.
For any positive part ${\cal S}$ of the measure,
$$
 \left|\int(\omega-a)\langle v,{\cal S}(d\omega)w\rangle\right|^2
 \le \int(\omega-a)^2\langle v,{\cal S}(d\omega)v\rangle
       \int\langle w,{\cal S}(d\omega)w\rangle . \tag{8}
$$
This follows by factoring the positive matrices at each atom and
applying Cauchy–Schwarz to the direct sum. The roles of the two
vectors in the factors may also be exchanged.

Split ${\cal A}={\cal N}+{\cal M}$ into positive matrix measures.
Label ${\cal N}$ as the proposed separate sector, set
$Q=\int{\cal N}$, $\theta=\operatorname{Tr}Q/N$, and measure escape
from K by $\ell=\operatorname{Tr}((1-\Pi)Q)/N$.
Here $0\le Q\le1$. Exact direct nonbonding support means $\ell=0$,
equivalently every tagged atom is supported on K by positivity.
We do not assume a projector Q, free particles, a shape for either
spectrum, or a hard gap. This is a hypothesis about an additive
**matrix** contribution before photoemission matrix elements. A
decomposition of a few scalar curves need not extend to such a split.

Let ${\cal F}$ be the Ir sites all four of whose axial neighbours are
Ir. Each $|i\rangle$, $i\in{\cal F}$, belongs to K. Since
$\operatorname{Tr}(\Pi(1-Q))=N(d_K-\theta+\ell)$,
$$
 \sum_{i\in{\cal F}}\langle i|(1-Q)|i\rangle
 \le N(d_K-\theta+\ell). \tag{9}
$$
In a sector nearly saturating the dimension bound, little untagged
weight remains on these particular sites.

### 5.3 Two-step hopping supplies a lower bound on the missing weight

Set $a_0=\epsilon+U/2$, $g=U/t$, and
$$
 C_v(b)=9+(4|\beta|+g/2+b)^2,\qquad C_i=4+4\beta^2+g^2/4.
$$
For any single Ir basis ket $|i\rangle$ the second moment about $a_0$
is at most $t^2 C_i$. For any $v$ comprising half the sum of some
or all of the four **Ir** axial neighbours of one site, the second
moment about $a$ is at most $t^2 C_v(|a-a_0|/t)$.

Here are details of the bounds. On Ir the commutator at centre $a_0$
consists of axial hops, Ir diagonal hops and the operator
$U(n_{j,\bar\sigma}-1/2)c_{j,\sigma}$ at the original site. This follows
by commuting through the quadratic and on-site terms. The opposite-spin
number operators commute with all fixed-spin annihilators and their
adjoints and with one another. The last term has squared anticommutator
norm $U^2/4$ per unit ket, since $(n-1/2)^2=1/4$.
For a single ket the three supports are disjoint. For $v$, the axial
part still has disjoint support from the other parts. Its squared norm
in units of $t^2$ is at most
$(4^2+4\cdot 2^2+4\cdot 1^2)/4=9$ by counting two-step paths from
the centre. The diagonal adjacency has norm at most four by summing
the four translation operators and compressing to Ir. The remaining
terms have combined norm at most $t(4|\beta|+g/2)+|a-a_0|$
by the triangle inequality in the ensemble anticommutator seminorm
and $\|v\|\le1$. This proves both estimates.

For every $i\in{\cal F}$ with a Rh at Manhattan distance two,
choose one such $r_i$, preferring a diagonal displacement.
Take $v_i=I_R G|r_i\rangle/2$, orthogonal to K. The first moment
between $v_i$ and $|i\rangle$, divided by $t$, is
$$
 h_i=\tfrac12\#\{\text{axial two-step paths from } i \text{ to }r_i\}
     \in\{1,1/2\}.
$$
All intermediate sites are Ir. Diagonal hopping and on-site terms have
zero matrix element here. Denote the selected set of $i$'s by J.
By independence and the fixed-radius variance argument,
$$
 \frac1N\sum_{i\in J}h_i^2
  = f_*+o(1),\qquad
 f_*=q^5(1-q^4)(1+q^4/4)=0.239766229396\ldots . \tag{10}
$$
The two contributions are any diagonal Rh, then no diagonal but at least
one axial Rh at distance two. The program independently enumerates
the 256 masks of that shell.

Apply (8) at $a_0$ to the two parts separately. Use the second moment
on $v_i$ for ${\cal M}$ and on $|i\rangle$ for ${\cal N}$.
This gives
$$
 h_i\le \sqrt{C_v(0)\langle i|(1-Q)|i\rangle}
       +\sqrt{C_i\langle v_i,Qv_i\rangle}.
$$
Each $r$ is used at most eight times. The operator
$\sum_{i\in J}|v_i\rangle\langle v_i|$ is supported on $K^\perp$
and bounded by $2I_R GPG I_R$, of norm at most 32.
Taking Euclidean norms over J, using (9), gives the main bound
$$
 \boxed{\sqrt{f_*}\le
 \sqrt{C_v(0)(d_K-\theta+\ell)}
 +\sqrt{32 C_i\ell}+o(1).} \tag{11}
$$
In particular every exactly supported additive contribution satisfies
$$
 \theta\le 0.70+\delta-f_*/C_v(0)+o(1). \tag{12}
$$

| $\beta$ | $U/t$ | Upper bound from (12), rounded up before $o(1)$ |
|---:|---:|---:|
| 0 | 0 | 0.67474 |
| 0 | 6 | 0.68806 |
| 3/4 | 6 | 0.69605 |
| 3/4 | 8 | 0.69725 |
| 3/4 | 18 | 0.69981 |

For instance at $\beta=3/4,\ g=6$, a tag of weight at least 0.70
requires $\ell>10^{-4}$ with probability tending to one. For
$\ell\le10^{-4}$ the right side without the vanishing error is
at most $\sqrt{45(\delta+10^{-4})}+\sqrt{32(61/4)10^{-4}}$,
strictly below $\sqrt{f_*}$. The verifier checks the sign by
squaring with a positive remainder. This lower bound is small. It
cannot rule out weakly mixed states.

### 5.4 A finite energy interval

For a tag supported on K within $[a-w,a+w]$, let $\theta_W$
be its mass per site. One can simply restrict an existing exact tag
to this interval. Take every $i\in{\cal F}$ and now
$v_i=G|i\rangle/2$, a unit vector supported on Ir. The full first
moment between $v_i$ and $|i\rangle$ about $a$ equals $2t$.
The tagged part has magnitude at most $w$ by (8) and $Q\le1$.
The rest is bounded as above, so each untagged site weight on
${\cal F}$ is at least $(2-w/t)_+^2/C_v(|a-a_0|/t)$.
The fraction of these sites tends to $q^5$. Therefore
$$
 \theta_W\le 0.70+\delta-
 q^5\,\frac{(2-w/t)_+^2}{C_v(|a-a_0|/t)}+o(1). \tag{13}
$$
For $t=100$ meV, $\beta=3/4,\ g=6,\ |a-a_0|\le t$, any interval
of total width 30 meV has cap 0.67520 up to the vanishing error.
The centre condition is essential. A leading edge at 30 meV does
not mean the entire residual spectrum is in such an interval. This
bound concerns the trace across momenta and both signs of excitation
energy as available in the interval. It cannot be compared directly
with the normalized photoemission fractions of Section 2.


## 6. How to test a microscopic calculation against the data

There is a way to bound the separate contribution even in the presence
of correlations, without assuming a universal line shape. In a finite
system consider the **unbroadened** positive spectral matrix $S$ at
one energy, in the decomposition $K\oplus K^\perp$. Write
$$
 S=\begin{pmatrix}A&B\\B^*&C\end{pmatrix}.
$$
The largest positive part supported on K that can be subtracted while
leaving a positive matrix has upper block
$$
 S_{\rm sep}=A-BC^+B^*, \tag{14}
$$
and all other blocks zero. Here $C^+$ inverts the positive eigenvalues
and is zero on the kernel. Indeed positivity forces $B\ker C=0$ by
varying a vector in that kernel with arbitrary scalar coefficient.
Minimizing the quadratic form on $(x,y)$ over $y$ gives its value
at $y=-C^+B^*x$, namely $x^*S_{\rm sep}x$. This proves both
positivity and maximality by subtracting any candidate upper block
before minimizing. This is the positive operator Schur complement.
For a projection-valued spectrum it recovers Section 3.1.

Apply (14) per configuration and energy. Combining matrices before
applying (14) can inflate the estimate. The sum of the separately
admissible parts is admissible for the sum, and the latter may allow
more. For example two outer products of $(1,1)$ and $(1,-1)$
each admit zero weight on the first coordinate alone, whereas their
sum admits weight two. Energy binning, broadening and disorder averaging
can have this effect. If orthogonal local axes vary with configuration,
one must keep track of the coordinate embedding as well.

With calculated dipole vectors one can instead forward propagate the
maximal parts through nonnegative scalar measurements, Fermi weighting,
resolution and averaging. Call the resulting observable upper bounds
$U_{iA},U_{iB},U_{iC}$ in the same units as the measured triple.
For any positive separate contribution obeying metallic ordering,
necessarily
$$
 U_{iA}\ge(A_i-C_i)_+,\qquad U_{iB}\ge(B_i-C_i)_+ .
$$
These follow just by subtraction and positivity. For example, at the
nominal normalization X gold requires at least 130.95 of its 148.55
anchor units in a separate component, while F blue requires at least
70.50 of its 137.90 reflected B units. These are necessary tests even
for dispersive residuals. Passing them cannot identify the origin.

## 7. Scope of the evidence

The derivations use elementary finite-dimensional spectral decomposition
of Hermitian matrices, rank-nullity, Cauchy–Schwarz, the triangle
inequality, the finite root count for a nonzero polynomial, and the
elementary first- and second-moment probability inequalities
$\Pr(Z\ge b)\le {\mathbb E}Z/b$ for nonnegative $Z$, $b>0$,
applied also to squared fluctuations. The many-body inputs are the
specified Hamiltonian, canonical fermionic algebra and stationary spectral
representation given above. The curve analysis assumes a linear intensity
axis with trace-dependent constant offsets and gains. The verifier checks
the arithmetic and finite certificates. The analytic arguments, figure
transcription, and applicability of the assumptions require independent
review.

The small periodic calculation does not fix hopping parameters, the
chemical potential, or the many-body self-energy of the experimental
sample. Its parity-selected zero-energy peak is particularly sensitive
to finite size. The large-sample inequalities allow a substantial
residual sector smaller than the nominal count. The count itself was
proposed as an approximate scale. None of the bounds turns a few
percent discrepancy into a rejection of that qualitative scale.

The experimental curves may include several itinerant components,
energy-dependent orbital selection and background structure outside
the tested boxes. The model's K is a direct hopping kernel, while a
chemically unpaired Ir environment could produce mixed resonances.
No site-resolved spectral data are supplied to identify them. The
remaining task is to constrain the actual local hopping and interactions,
isolate the residual contribution with its matrix elements, and
reproduce the X and crossing line shapes with controlled comparisons
for disorder and for short-range antiferromagnetic correlations. We have
neither established such a contribution in the material nor excluded
those alternatives. The status is **Partial Result**.

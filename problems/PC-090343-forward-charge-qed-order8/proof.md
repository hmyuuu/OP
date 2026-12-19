# A charged active lepton in the forward-charge test

## Result and scope

I obtain a partial result for [PC-90343, Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/3169). Use unpolarized vector QED with distinct Dirac flavors $`A,B,C_1,\ldots,C_N`$, incident particles $A,B$ along the two beam axes in that order, and charges $a,b,c,\ldots,c$ in units of $`e>0`$. At fixed center-of-mass energy $Q$ set all pole masses to $Q\lambda^6$, with on-shell renormalization and Thomson $\alpha=e^2/(4\pi)$. For each event let

```math
 \mathcal T_3=\min_{n_1,n_2,n_3\in S^2}\sum_i E_i
  \min_{n\in\{\pm\hat z,n_1,n_2,n_3\}}(1-n\cdot\mathbf v_i),
 \qquad Y_j=\sum_i E_i g_j(\mathbf v_i)/Q ,
```

where $`\mathbf v_i=\mathbf p_i/E_i`$ and photons are included. For each outgoing positive-longitudinal-momentum $A$ use
$`z=2E_A'/Q,\ \mathbf r=\mathbf v'_{A,\perp}/\lambda,\ t=\mathcal T_3/(Q\lambda^2)`$.
Sum $W(z,\mathbf r,t,Y)$ over such tags. Let $C[W,g]$ denote the coefficient of $\alpha^8 a^3 b^9 c^4 N$ in $Q^2$ times the full weighted cross section, removing the soft regulator after combining cuts at fixed $\lambda$. The question asks whether some fixed allowed test gives a strictly positive limsup of its absolute value.

Write $L_\lambda=\log(1/\lambda)$. In the theory, scheme, mass limit and measurement of the question there are fixed allowed tests with

```math
\begin{split}
 C[W_2,g]&=-K_2\lambda^8 L_\lambda+o(\lambda^8 L_\lambda),\\
 C[W_+,g]-C[W_-,g]&=-K_1\lambda^4 L_\lambda+o(\lambda^4 L_\lambda),
 \qquad K_1,K_2>0 .
\end{split} \tag{1}
```

The second line uses identical velocity functions in both rates. Both powers with their logarithm are sharp within the classes of §6. In particular a bound $o(\lambda^4 L_\lambda)$ for every test is impossible. The proof also gives a nonzero leading-power density on an open, resolved part of the eight-particle tree cut, summed over particle labels at leading logarithmic order. It does **not** establish a nondecaying full rate. The powers in (1) come from moments used to eliminate the lower multiplicities. Removing those factors in the proof would reintroduce singular endpoints and virtual corrections.

There is a structural issue with the implication in §8 of the [pinned proposal note](https://github.com/DelicateNorman/forward-charge-test/blob/78180ac5cae455cd8128c4358615e8905c6e553c/proof.md). Conserving all flavors, with just one active particle from each beam, allows

```math
 A\longrightarrow A_{\rm tag}+ B+\gamma+\underbrace{\bar B}_{\text{active}},
 \qquad B\longrightarrow\gamma+\underbrace{B}_{\text{active}}.
```

The $B$ next to the tag is an untagged remnant. Crossing the charges in this beam gives a charged active particle. Conjugating the bath in that beam exchanges two *different* active species, whose hard rates against $B$ need not agree. This is exactly the mechanism in (1). A photon-only assumption still gives the proposal's evenness argument. The stated measurement and the absence of another $A$ do not imply that assumption. A related inclusive flavor asymmetry in splitting kernels is discussed by [Catani, de Florian, Rodrigo and Vogelsang](https://arxiv.org/abs/hep-ph/0404240). No inclusive splitting kernel is used below.

The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3169) proves a sharp bound at order four and gives a charge projector at order eight. Equation (1) concerns the full order-eight projection for a particular family. It has no bearing on the value of the virtual light-by-light integral in [Hager and Schwienbacher, Fig. 4](https://arxiv.org/abs/2611.26026v1), or on a generalization of the single-emission cancellations in [Buccioni, Fang and Yan](https://arxiv.org/abs/2603.27123v2).

## 1. Tests and exact removal of lower multiplicities

Use units $Q=2$, metric $+---$, $m=2\lambda^6$, $P=(1,0,0,1),\ D=(1,0,0,-1)$ for the limiting incident momenta. At nonzero mass use their massive versions of energy one. All sums denoted by brackets below are $`\langle f\rangle=\sum E_i f(\mathbf v_i)`$, hence are twice allowed moments. Use smooth cutoffs with plateaus, taking values in $[0,1]$. All angular cutoffs include a speed cutoff zero below a speed strictly above $0.9$, and one near speed one.

Use the three hard caps around the respective directions of

```math
 p_1=\tfrac3{20}(2,0,-2,0),\quad
 p_2=\tfrac3{40}(5,4,0,-3),\quad
 p_3=\tfrac3{20}(3,-2,2,-1).
```

Take $g_j$ equal to one on smaller caps. Use additional disjoint cutoffs $`G_+,G_-`$ around the positive and negative beams and $G_s$ in a small patch close to, but strictly separated from, the negative beam. The beam caps can be as small as needed. Take

```math
\begin{gathered}
 z\simeq 1/2,\quad \mathbf r\simeq (6/5,0),\qquad
 U=\langle G_+\rangle-z\simeq 1/8,\quad d=\langle G_-\rangle\simeq 1/4,\\
 e_\perp=(-r_y,r_x)/|\mathbf r|,\qquad l=e_\perp\cdot\widehat{\mathbf v}_\perp,\qquad
 V=U\langle G_+ l^2\rangle-\langle G_+ l\rangle^2,\qquad S=\langle G_s\rangle .
\end{gathered}
```

Here $\widehat{\mathbf v}=\mathbf v/|\mathbf v|$, used only under the speed cutoff so the products extend smoothly through zero velocity. Only the components of first and second moments are needed to form $V$. The tag has $l=0$ exactly and lies on the positive plateau. Put $t_0=z|\mathbf r|^2/4$. Let $\Phi$ be a product of smooth nonnegative bumps on the indicated neighborhoods, including the three hard slot energies near the displayed values (use slightly wider plateau functions for these energies), and enforcing $`Y_j>1/10`$. Choose it positive at the central point. Include compact cutoffs equal to one on all remaining physical moment ranges. Use

```math
 W_p=\Phi\,\chi((t-t_0)/\delta)\,(VS)^p,\qquad p=1,2, \tag{2}
```

where $\chi$ is a nonzero nonnegative smooth bump inside $(1,2)$, and $`\delta>0`$ is sufficiently small and fixed. The supports lie strictly inside $`1/3<z<2/3,\ 1<|\mathbf r|<3/2,\ 1/20<t<3/5`$, since $t_0=9/50$ at the center. All cutoffs can be extended smoothly by zero. $W_2$ is allowed even on the whole ambient argument space. For $p=1$ use a difference of two allowed functions by adding and subtracting a sufficiently large constant inside the common bump factor. On events $V\ge0$.

Every contributing amplitude interacts on both incident lines. A free spectator would leave a one-particle decay incapable of producing the caps. Since a pair requires two open $A$ lines on each side and a closed loop needs two extra vertices, the cubic coefficient has just one tag and is the interference of one and two $A$ vertices. The same count holds on expanding counterterms in their underlying vertices. For an amplitude with $n$ outgoing particles and $j$ loops the cubic valence and Euler formulas give $n+2j$ vertices. Thus $`n+j_L+j_R=8`$.

For nonzero $V$ at least **two** further particles in $G_+$ are required. With two, of energies $h,w$, the exact expression is

```math
 V=hwG_+(\mathbf v_h)G_+(\mathbf v_w)(l_h-l_w)^2 .
```

One particle in each hard cap, one in $G_-$, one in $G_s$ and the three in $G_+$ already make eight. Thus only trees on both sides survive. Any real photon becoming soft at fixed $\lambda$ either fails a cut or has its energy to at least the first power in the weight. The tree soft pole in a squared amplitude costs at most $dE/E$ including phase space per photon (also proved below). With the masses nonzero there is no need for a soft regulator in this combination. The cancellation for the difference of weights is taken at fixed regulator before removal. No rapidity regulator or decomposition into overlapping loop regions is involved.

Write $h\ge w$ for now, $\tau$ for the energy in $G_s$. The hard caps each require an axis within $O(\lambda)$ of their particle since the total cost is $O(\lambda^2)$. They stay separate. The forward and backward particles use their own respective beam axes. Consequently

```math
 \tau\le C\lambda^2,\quad
 \theta_d,\theta_h\le C\lambda,\quad
 w\theta_w^2\le C\lambda^2,\quad
 h+w=U+O(\lambda^2),\quad 0\le V\le C\lambda^2. \tag{3}
```

Angles here are from the corresponding beam. A particle outside the plateau but inside a cutoff has energy $O(\lambda^2)$ by the cost bound. This proves the energy assertion even with tapering. The recoiling hard slots have smooth bounded phase density on a compact patch, positive at its center. Indeed the limiting incoming hard momenta are $xP,yD$ with $x=1-z-U,\ y=1-d$, and $xP+yD=\sum p_i$ at the center. Solve for one energy using the last mass shell, whose derivative contains the nonzero dot product of two separated hard directions. This also gives local coordinates independent of the small beam angles. All constants below may depend on the fixed patches and on $\delta$ until the last sign calculation.

## 2. Uniform tree estimates for extracting the logarithm

Here are details of the power bounds used in taking the limit. They matter because the extra forward particle can be arbitrarily soft and the negative-beam collinear integral is unbounded. Suppress fixed constants, couplings, and bounded hard factors. Use angular distances on the sphere, and denote the incident positive and tag directions by $0,T$. Put

```math
 R=\theta_{hw},\qquad
 H_*=\min(\theta_{h0},\theta_{hT}),\qquad
 F_*=\min(\theta_{w0},\theta_{wT},R),\qquad
 b_d=(\theta_d^2+m^2)^{1/2}.
```

All angular estimates can ignore isolated zero distances. In a bounded spin norm the one- and two-vertex amplitudes obey

```math
 |M_1|\lesssim {1\over b_d\tau\,\lambda^2 w R},\qquad
 |M_2|\lesssim {1\over b_d\tau\,\lambda H_* w F_*}. \tag{4}
```

Here and below the two amplitudes have the *same external state*. Bounds for a fixed charge component suffice, since there are finitely many flavor identifications and assignments, independent of the mass. One can equivalently fix the number of copies at finitely many integers and interpolate. At this degree each closed chain of copy indices after sewing across the cut contributes one free sum and needs at least two vertices, so the degree in the number of copies is at most two. In the part $w$ sufficiently small, $R\gg\lambda$, one can multiply the bound for the **product** by

```math
 C\left(\sqrt w+\lambda+\lambda/R\right). \tag{5}
```

### Derivation of (4)

We give the tree power count explicitly. Use physical bounded external polarizations. On any internal photon edge with momentum $k$ one may use

```math
 -g^{\mu\nu}+(k^\mu n^\nu+n^\mu k^\nu)/(k\cdot n)
```

as numerator, with a null reference chosen away from the near-null direction, for instance $D$ for a positive jet. Indeed the two currents at a cut tree edge are conserved on summing the positions on each fermion line. Contracting with the photon momentum telescopes differences of inverse propagators. Choices on the other photon edges depending only on their momenta do not affect the telescoping. Hard off-shell edges can be left covariant.

Consider the hard-energy leaves $P,T,h,D,d$ and the three hard slots. The only other leaves are $w,\tau$. A small denominator separates either a cluster containing hard leaves in just one direction, possibly with $w,\tau$, or the pair $w,\tau$ alone. In this statement $w$ is treated as an extra leaf even when of order one. To see the classification, a pure outgoing invariant is a sum of nonnegative pair products and masses. For a partition with one incoming on each side use, at zero mass,

```math
 (P-P_J)^2=-P_{J^c}^+P_J^--|\mathbf P_{J\perp}|^2,\qquad p^\pm=p^0\pm p^3.
```

Unless the positive side has only positive-direction leaves and possible small extras, or the negative side has only negative-direction leaves and possible small extras, both factors have fixed lower bounds. In this argument an energetic $w$ is necessarily in the positive direction. The hard fractions left on both beams are bounded below. A cluster made of a single hard slot with soft extras is included. Edges bounded away from poles cost constants. Small edges can be oriented towards the remaining hard tree. Their leaf sets within each direction are nested or disjoint, as follows by cutting the edges of a tree.

For a branch with hard energy put $\Delta=|k^2-m_{\rm edge}^2|$. The virtuality dominates, up to fixed factors, $`E_iE_j\theta_{ij}^2`$ for each pair of leaves in the branch, including an incident leaf. It dominates the child virtualities as well. For an outgoing branch expand the invariant into the pair products, retaining at least one fermion mass if the parent is a fermion before subtracting $m^2$. For an incoming branch of remaining positive light-cone fraction $`k^+/P^+\ge c>0`$, the exact formula is

```math
 \Delta=k^+\sum_{\rm out} p_i^-+|\mathbf k_\perp|^2+
 m_{\rm edge}^2-(k^+/P^+)m^2 .
```

If the edge is a photon there is an outgoing massive fermion, with $p_i^+/P^+\le 1-c$, so the subtraction uses only a fraction of its mass term. For a fermion edge the last two mass terms together give $m^2\sum p_i^+/P^+$. Use the reversed coordinates for the other beam. These formulas prove the comparisons, including the mass cutoff $b_d$ for merging the two negative-beam leaves. For a single hard leaf plus soft photons the mass term need only be of order $m^2$ times the soft energy. This suffices for the hard line's angular error $m$ in that vertex.

For clarity, the following vertex rules bound the numerators as well as denominators.

* Split a hard fermion numerator into its on-shell spin sum at $\tilde k=k-(k^2-m^2)n/(2k\cdot n)$ and the remainder proportional to $\not n$. Reverse the momentum for negative energy when necessary. Split the above photon numerator into two transverse polarizations at $\tilde k=k-k^2n/(2k\cdot n)$ and the remainder proportional to $k^2 n^\mu n^\nu/(k\cdot n)^2$. The remainders cancel their propagator denominator.
* A vertex merging two hard branches into a hard parent gives $O(\sqrt\Delta)$ in its pole numerator. At common null direction the transverse vector current of the two collinear spinors vanishes. Varying normalized spinors and polarizations costs at most the angular spread and mass errors, bounded by $C\sqrt\Delta$ here. Equivalently insert the two good light-cone spinor projections on the transverse gamma matrix. With one extra leaf of energy $e=w$ or $\tau$ joining a hard branch, the bound is $C\sqrt{\Delta/e}$, times $\sqrt e$ for a fermion leaf. Indeed the hard-to-extra angle, the hard mass error and, for an extra fermion, $m/e$, are bounded by this quantity by the virtuality formulas. If the angle is large the same bound follows from bounded matrices. In particular a photon costs at most $C/(e\theta)$ after its parent denominator and a fermion gains $\sqrt e$. Here $\theta$ can be the distance to any hard leaf of the branch. A missing small parent edge costs just a constant vertex bound and satisfies the same upper estimate.
* For a canceled hard propagator allow both adjacent vertices to lose their small numerator factors. This still gives the preceding bound since $`\Delta_{\rm child}\lesssim\sqrt{\Delta_{\rm child}}\sqrt{\Delta_{\rm parent}}`$. At a hard endpoint use scale one. For multiple cancellations the same inequalities multiply, overcompensating any vertex counted twice. The external $\sqrt e$ spin normalization is retained throughout.
* If the two extras first join each other, put $E=\max(w,\tau)$, $e=\min(w,\tau)$. Their separation is bounded below, so the pair denominator has size $Ee$. A photon parent from a fermion pair has transverse current at most $C\sqrt{Ee}$, giving after its propagator a bound of $C/\sqrt{Ee}$. Its longitudinal remainder costs an additional $O(\sqrt{Ee}/E)$ relative to this bound, compensating the loss of the angular numerator at the next vertex since $\Delta\gtrsim e$ there. The latter inequality follows from separation of the two leaves and the hard direction. Equivalently for the pole term use the extra angle error $O(\sqrt{e/E})$ for the parent. A fermion parent has numerator $O(E)$ and external spinor $O(\sqrt{E_{\rm fermion}})$. Relative to a spinor of energy $E$ the propagating row costs at most $C\sqrt{E_{\rm fermion}/E}/e$. Its non-pole part loses at most the next-vertex angular gain, since its relative bound is $O(e/E)$. Thus compared with two photon costs $1/(w\tau)$ times the inverse distance of $w$ to the hard leaf, a photon parent gains $\sqrt{e/E}$ and a fermion parent gains at least $\sqrt E$ in the sense of an extra upper-bound factor $C\sqrt E$. To see the angular comparison directly, the next hard denominator dominates $w\theta_w^2+\tau$ for a positive branch and $w+\tau$ for the other branches, with $\theta_w$ now measured from the chosen hard leaf. The patch of $\tau$ stays separated from every hard direction.

There is at most one hard merge in the negative beam and at most two in the positive beam. For the latter the last three-leaf merge costs at most $C/\lambda$ since $0,T$ are separated by order $\lambda$. The earlier merge costs at most $C/\lambda$ or $`C/H_*`$ according to the pair. With one $A$ vertex the incident and tag spinors meet directly, so that neither $h$ nor $w$ can merge with either one alone. If $w$ joins after the two meet, the parent scale is already at least $c\lambda$, which dominates $\sqrt w R$ by (3). Otherwise use $h$ or a separated hard direction. This gives $R$ in the first bound and $`F_*`$ in the second. The wide extra always costs at most $C/\tau$. This proves (4), also for terms in which $w$ has fixed finite energy.

### Derivation of (5)

For $w$ small, separate soft fermion attachments give a gain $\sqrt w$ or $O(\lambda)$, and a soft fermion parent gives $O(\sqrt w+\lambda)$. We are left with photon attachments or a photon parent of the two extras. If the three hard positive leaves fail to merge to a single branch on either side, there is a gain $O(\lambda)$ from a missing hard merge in (4), since $`H_*\lesssim\lambda`$. With the three merged, erase the soft photon branches. A one-vertex $A$ line requires $h$ to be a fermion because two photons cannot merge by a cubic QED vertex. The hard-energy skeleton consists of $A$ giving $T$ and a photon, then the photon giving $h$ and the active fermion. On the two-vertex side the second $A$ attachment must therefore be a soft photon branch. Both orderings occur with the same rest of the tree.

Let $k$ denote this emission, $E=k^0$, and $\Theta^2=k^-/E$ with light-cone minus in the positive beam. Then

```math
 \Theta\gtrsim R,\qquad E\Theta^2\lesssim\lambda^2,\qquad
 |k_\perp|\lesssim E\Theta,\qquad |k^2|\lesssim E^2\Theta^2 .
```

For the wide photon alone $\Theta$ is bounded below. For a pair these statements follow by adding the two minus components. Use $R$ larger than a sufficiently large constant times $\lambda$. For a transverse emission polarization $\epsilon$ the two external-line diagrams, with other index $\mu$, give the one-current $J^\mu$ times

```math
 {2T\cdot\epsilon\over 2T\cdot k+k^2}
 -{2P\cdot\epsilon\over 2P\cdot k-k^2}
```

plus the two spin terms containing $\not k$ between the two matrices. Here momenta in the formula are massive. The difference is bounded by $C(\lambda/\Theta+E)/(E\Theta)$. To obtain the bound, divide each momentum by its energy and use an angular displacement $O(\lambda)$, denominators of order $E\Theta^2$, and $|P\cdot\epsilon|,|T\cdot\epsilon|\lesssim\Theta$. For a pair use the transverse projection at a null momentum as above, choosing a nonsingular reference. For the longitudinal remainder one may instead bound the difference with a bounded test vector by $C(\lambda/\Theta+E)/(E\Theta^2)$, accompanied by the relative factor $\sqrt{e/E}\lesssim\Theta$ from the pair.

For the transferred hard-energy photon $P-T-k$, its pole polarization is transverse up to $O(\lambda)$ in a beam-adapted basis. $J$ contracted with it is $O(\lambda)$. The spin-term numerators for transverse emission and transverse transfer are $O(E(\Theta^2+\lambda\Theta+\lambda^2))$. In detail the $k^+$ slash annihilates the limiting spinors on passage through a transverse matrix, with an error from each end of order $\Theta+\lambda$ and $\lambda$, respectively. A single transverse slash between two transverse matrices vanishes between the co-directed limiting spinors, giving $O(E\Theta(\Theta+\lambda))$, and $k^-$ already costs $O(E\Theta^2)$. For a bounded longitudinal emission vector allow the loss of one $\Theta$, compensated as above. Thus after the denominators the spin terms cost $O(1)$ compared to $\lambda/(E\Theta)$, gaining $E\Theta/\lambda\lesssim\sqrt E$. For the contact part of the transferred propagator allow a bounded transfer vector, so $J=O(1)$ and the spin terms cost $O(1/\Theta)$ compared with $1/(E\Theta)$, again with the same compensation for a longitudinal emission. The transferred virtuality is comparable to $\lambda^2$ since the tag is included. These estimates persist when the next hard propagator is replaced by its contact part, by the virtuality comparison in (4). This proves (5). Summing the orderings is essential in this step.

### Integrability and the negative-beam logarithm

Use transverse angular coordinates in units of $\lambda$ for $h,w$, called $H,F$, with tag coordinate $r=\mathbf r$. Use directional coordinates, with a uniformly bi-Lipschitz chart on the cap before scaling. For instance multiply the transverse component of every unit direction by the tag speed so that the tag coordinate stays fixed. This avoids moving poles in applying dominated convergence. Then $V/\lambda^2\lesssim w|H-F|^2$ exactly, including at unequal speeds.

Write $a_H=\min(|H|,|H-r|)$ and $a_F=\min(|F|,|F-r|,|F-H|)$. With the weights divided by $\lambda^{4p}$, (4) and phase space bound the absolute integral, up to bounded variables and constants, by

```math
 {d\theta_d\,\theta_d\over\theta_d^2+m^2}\,
 {d\tau\over\tau}(\tau/\lambda^2)^p
 {dw\over w}\ d^2H\,d^2F\
 { (w|F-H|^2)^p\over a_H\,|F-H|\,a_F}. \tag{6}
```

Here $|H|\lesssim1,\ |F|\lesssim w^{-1/2}$. The tag costs $\lambda^2$, and the two angular elements cost $\lambda^4$. On bounded sets the numerator removes the common $H=F$ pole, and the remaining inverse distances are integrable (bound a reciprocal minimum by a sum and integrate $F$ first). For $|F|$ large use (5) to insert $C(\sqrt w+\lambda+1/|F|)$. Since $\lambda|F|$ is bounded, radial integration then costs $O(\sqrt w)$ at small $w$ for either $p$. These majorants are integrable also when $w$ and $\tau$ vanish together. This gives a uniform integrable bound apart from the single displayed negative-beam logarithm. In particular no individual squared splitting singularity has been substituted for the interference in (6).

The regions $`\theta_d<m`$ and $`\lambda<\theta_d<C\lambda`$ cost $O(1)$ after the same division. In between put $\theta_d=\lambda^\beta$. On dividing also by $L_\lambda$, it suffices by dominated convergence to take $`1<\beta<6`$ fixed, $\tau=\lambda^2\sigma$, with $`w,\sigma>0`$ and the scaled positive angles fixed off coincidences. The endpoint constants in $m$ are immaterial. This procedure counts the entire integral once. In particular terms not contributing in this pointwise limit have integrated error $o(\lambda^{4p} L_\lambda)$.

## 3. The limiting tree and its charges

We detail how to read off the residue of (6). All the following statements concern trees in the interior just specified.

1. There must be the small edge containing just the two negative-beam leaves. Adding the wide soft particle to that merge gives a virtuality at least $c\lambda^2$ and loses the pole $1/\theta_d$. The propagating spin sum on the small edge gives the ordinary on-shell splitting of $B$ into $d$ and an active $B$ or photon. The contact term loses the pole. For active $B$, averaging its parent spin and summing the photon gives an unpolarized positive density. For example in transverse photon gauge with reference $P$, the numerator squared is proportional to the contraction of the two-spinor trace $2(p^\mu q^\nu+p^\nu q^\mu-g^{\mu\nu}p\cdot q)$ with the transverse polarization sum, $p=D$, $q$ the on-shell projection of $D-p_d$. The polarization normal to the splitting plane alone gives $`2p\cdot q>0`$ of order $\theta_d^2$. Chirality conservation gives a diagonal helicity density and reflection in the splitting plane makes the entries equal. Azimuth and $\beta$ integrations give positive factors.
2. The wide leaf is a photon, since a separate soft fermion costs $O(\sqrt{\tau})$. A fermion paired first with a finite-energy leaf in a fermion propagator also has this gain if the soft leaf is the fermion, by the explicit $E_{\rm fermion}$ factor in §2. For a photon parent of such a pair the gain is $O(\sqrt{\tau/w})$. The positive hard-energy leaves, now including both extras in $G_+$, must form one rooted jet with three hard-energy merges. Each missing merge loses a power of $\lambda$. This follows by applying the hard-branch rule to the now fixed positive energies. On its root edge the contact term loses at least one power since the next vertex is hard, after stripping soft emission. The remainder is an on-shell spin or polarization sum feeding the hard amplitude. Inside the jet one must keep contact terms.
3. The wide photon supplies the ordinary squared soft current of the two **active** incoming lines and the hard slots. Here its energy is comparable to positive-jet virtualities, so an external soft approximation on each individual graph would not suffice. To see the sum, partition attachments by the direction of the energetic line, assigning the root propagator to its jet. In a group of null direction $n$, replace the polarization by $`k_s(n\cdot\epsilon)/(n\cdot k_s)`$ at leading order. Indeed for the difference, orthogonal to $n$, the two adjacent propagating spinors give a current along $n$ to leading order, and the vertex loses $O(\lambda)$ in a positive jet. A contact term adjacent to the emission also loses a power because cancellation of a denominator of order $\lambda^2$ can save only one neighboring collinear numerator $O(\lambda)$ since the emission numerator was counted as order one. The same proof applies on the negative root after its much smaller pole is extracted, or directly to an external hard slot. Attachments inside the hard off-shell tree have no soft pole. For the longitudinal substitution, along each charged line $`S(p-k_s)\not k_s S(p)=S(p-k_s)-S(p)`$. The endpoint version follows from the on-shell Dirac equation. Summing insertion positions therefore cancels all shifted internal denominators. A line with both ends external in the group gives zero. A line going to the hard tree gives the unshifted jet times its signed endpoint charge, up to the negligible hard momentum shift. This argument can be applied before projecting the root spin sum. On the negative side one can include attachments before the two-leaf merge in this identity since they have zero residue by step 1. Thus, with $\omega$ the wide direction, the factor after stripping $e^2/\tau^2$ is

```math
 {\cal S}(\omega)=
 \left|\sum_i Q_i^{\rm signed}
 {\,n_i-(n_i\cdot\omega)\omega\over 1-n_i\cdot\omega}\right|^2 , \tag{7}
```

where $n_i$ here are spatial unit directions, incoming charges negated. No $a$ remains in (7).

These tree reductions can be performed on labeled momenta. A permutation interchanging identical fermions between groups is leading only if it has the same small-edge partitions. In that case it is already an ordinary permutation within the rooted currents or hard tree, since opening the unique root edge of each group fixes its flavor flow by its leaves. Relative Fermi signs are those of the factors, since rearranging the ordered external wave functions by groups supplies a common sign. The factorials for identical particles cancel the duplicate slot orderings, or equivalently one integrates over slots and sums distinct assignments once.

For the positive jet there are just the following choices. With two photons accompanying the tag the one-vertex side cannot produce the jet. With a conjugate pair and an active photon the odd interference cancels after exchanging pair labels. Indeed conjugate the non- $A$ fermions in that tree and reverse the photon field. The sign of each amplitude changes by $(-1)^{n_A}$ times the common external photon sign, at fixed active polarization. The pair sum and its weight are invariant and (7) sees zero charge there. With one fermion and one photon the active species is the conjugate of the remnant. A $C$ costs $c^3$ in the jet interference and at least two more powers in the hard rate. The only remaining positive jet has a $B$ or $\bar B$ and a photon, with interference $a^3 b^3$. These alternatives exhaust the one-line root flavors. If the other beam supplies an active photon, conjugating the active fermion and all hard fermions leaves the hard density and (7) unchanged, whereas the positive-jet interference changes sign. The two assignments cancel. These conjugations act on spin sums, so impose no assumption about an azimuthal average of the tag.

There remain $b^4 c^4 N$ to distribute between the hard tree square and (7), after the $b^2$ negative splitting. Only annihilation $`\bar B B\to C_i\bar C_i\gamma`$ works. Two incident $B$'s of the same sign cannot produce a $C$ pair in three slots, and no $C$ loop is possible. There is one copy sum. The hard and soft exponent pairs $(b,c)$ are respectively

```math
 ((2,4),(2,0)),\qquad ((3,3),(1,1)),\qquad ((4,2),(0,2)).
```

For the first hard term the real photon is radiated from the $C$ line on both sides. As the direction $\omega$ is chosen near the negative beam only the first combination has a double angular pole. In fact the $b^2$ coefficient of (7) is $`4/\theta_{sD}^2+O(1/\theta_{sD})`$. The other combinations are at worst $O(1/\theta_{sD})$. This comparison is after extracting the common positive energy integration factor. The hard amplitudes are smooth on our compact patch. The first hard spin average summed over the six label assignments is strictly positive there, as checked in §5. Even a fixed active helicity gives the same hard rate because the single helicity difference contains one $\gamma_5$ trace, imaginary with real tree coefficients, and there is no off-diagonal term after the opposite spin sum by massless chirality. Thus choose the wide patch sufficiently near the negative beam, then hold it fixed. The combined hard and wide factor after charge extraction is strictly positive. The remaining sign question is entirely in the positive jet.

## 4. Sign after integrating the unobserved forward particles

In this section take the $\lambda$ limit of §2 **first**. We vary a fixed bin parameter $\delta$ to prove existence. Relabel the positive extras so the $B$ has energy $h=u-v$, direction $H$ and the photon energy $v$, direction $F$, where $u=U$, $`0<v<u`$, and the directions are transverse displacements in units of $\lambda$. Neither energy is now required to be larger. The measured variables in the limit are

```math
 t-t_0={h|H|^2+v|F|^2\over4}+a_s\sigma,\qquad
 {V\over\lambda^2}\longrightarrow hv\,[(H-F)\cdot e_\perp]^2,\qquad
 {S\over\lambda^2}\longrightarrow \sigma G_s(\omega).
 \tag{8}
```

Here $`a_s=\tfrac12\min_i(1-n_i\cdot\omega)>0`$ includes both beams and the limiting hard axes. Indeed aligning with the hard particles is feasible, and their axes must tend to those directions. The possible decrease in the soft cost by this small displacement is $o(\lambda^2)$, while the hard costs are nonnegative. On the interior log interval the negative-beam contribution vanishes in (8). Putting

```math
 X=\sqrt{h/\delta}\,H,\qquad Y=\sqrt{v/\delta}\,F,\qquad Z=a_s\sigma/\delta
```

makes $\chi$ a function of $(|X|^2+|Y|^2)/4+Z$. The two moment powers give

```math
 \delta^{2p}\left[(\sqrt v X-\sqrt h Y)\cdot e_\perp\right]^{2p}
 (Z G_s/a_s)^p .
```

The angular and energy measure $`hv\,d^2H\,d^2F\,du\,dv`$ gives $`\delta^2 d^2X\,d^2Y\,du\,dv`$. The soft measure is $dZ/Z$. Up to positive constants the remaining factors are the smooth phase and patch factors, the negative-beam splitting and the hard and wide combination in §3, and the positive-jet spin interference $I$ with its collinear power removed. In $I$ each amplitude is multiplied by $\lambda^3$ before taking the limit. Use ordinary external spin normalization and an on-shell spin sum on the active leg.

We show that the coefficient of $\lambda^{4p}L_\lambda$ behaves for $\delta\downarrow0$ as

```math
 -k_p\,\delta^{2p+1}\log(1/\delta)+
 o(\delta^{2p+1}\log(1/\delta)),\qquad k_p>0. \tag{9}
```

This logarithm is from the photon of energy $v$ at angles between the spectator's angular scale and the tag's. It is important to integrate the whole allowed forward phase space.

For use in this calculation define $B_0(z,r,u)$ to be the squared, spin-summed azimuth-resolved jet $P\to T+B+\bar B_{\rm active}$, at $H=0$, with its factor $\lambda^{-4}$ stripped. It is strictly positive by §5. For $v=\delta^\xi$, $`0<\xi<1`$, at fixed $X,Y$ with $Y\ne0$ one has

```math
 \delta v I\ \longrightarrow\ -{8 B_0(z,r,u)\over |Y|^2} . \tag{10}
```

Here the hard density multiplying $I$ uses the same spin normalization as $B_0$.

To prove this, on the two-insertion side the real forward photon is emitted from the $A$ line in the two orderings. On the one-insertion side it is emitted on the $B$ line, from the spectator or between the pair vertex and the hard collision. These are all the trees of the rooted current. The exchanged photon and the active denominators in units of $\lambda^2$ stay separated from zero by the tag and the residual fraction $`x>0`$. So does $(P-T-p_h)^2/\lambda^2$ on the diagram with internal emission. In the hierarchy in (10),

```math
 v\to0,\quad |H|/|F|\to0,\quad |F|\to0 .
```

The only $1/(v|F|)$ residues are external poles, of the incoming $A$ and outgoing $B$. For example with a physical transverse polarization the spin-independent soft factors are $d(T)-d(P)$ and $d(p_h)$ divided by the photon energy, where $d$ is the spatial fraction in (7). Multiplied by $\lambda$ their leading transverse vectors are $2F/|F|^2$ and $-2F/|F|^2$. The outgoing tag term is bounded in these units. To check the soft expansion here, the pole spinor at the emitting vertex has direction shifted from its external direction by $O(v|F|)$ in scaled units for the incoming leg and $O(v|F-H|/h)$ for the outgoing leg. Replacing its vertex by $2p\cdot\epsilon$ times the spin identity has relative size of error $O(v)$ in the norm of the two-polarization vector, by the spinor projection or the Dirac anticommutator. The remaining collinear tree is smooth in these shifts, $v$, and the shift $v|F|^2$ of scaled minus momentum. A contact in place of the emitting pole has no inverse angular denominator. Internal emission has only the bounded scaled denominators just listed and bounded numerators in these variables. This proves the residue by taking twice the scalar product, with no use of a fixed-angle soft expansion outside its range.

For precision, the following bounds justify integrating (10). Constants are uniform in small $\delta$ with the other patches fixed. Put $D_F=\min(|F|,|F-r|)$. For $v\le u/2$,

```math
 |I|\lesssim {1\over v^2 D_F |F-H|}, \tag{11}
```

with an extra factor $C(\sqrt v+1/|F|)$ for large $|F|$. For $h\le u/2$,

```math
 |I|\lesssim {1\over |F|}\left({1\over\sqrt h}+{1\over h|F-H|}\right). \tag{12}
```

Indeed in (11) the $A$ emitter costs $1/(vD_F)$ and spectator emission costs $1/(v|F-H|)$ by the vertex rules of §2. For internal emission even the bound $C/\sqrt v$ from the parent denominator suffices since $\sqrt v |F-H|$ is bounded. The large-angle gain is exactly the two-ordering estimate of §2 for the single real photon. In (12) the $A$ pole is only near the incident direction, and merging a soft fermion of energy $h$ with the photon gives at most $C/(\sqrt h |H-F|)$. With no such merge the parent involving the soft fermion has scaled virtuality bounded below by the tag. The external $\sqrt h$ cancels even the $1/\sqrt h$ angular bound on the numerator there, giving $O(1)$. Contact terms preserve this bound. Thus the side with radiation from $A$ costs at most $C/|F|$, and the other side at most $C(1+1/(\sqrt h |F-H|))$. Relaxing by a factor $1/\sqrt h$ gives (12). The two possible noncommon denominators on the $B$ side are $`(p_h+p_v)^2`$ and $(P-T-p_h)^2$, besides the exchange and root.

On $h\le u/2$, (12) has integral $O(1/\delta)$ in $`d^2X\,d^2Y\,dv`$ on the bounded domain. For the relative pole the bound is $`C/(\delta\sqrt h\,|Y|\,|X-\sqrt{h/v}Y|)`$. The other term costs at most $C/(\sqrt{\delta h}|Y|)$. Both are integrable in $h$, so no second endpoint logarithm arises.

For $v\le C_0\delta$, choose $C_0$ fixed and large. In (11) use $d^2Y=(v/\delta)d^2F$. The numerator from the variance is $O((v/\delta)^p |F-H|^{2p})$. On a fixed disk the remaining angular poles are integrable uniformly in $H$. Outside it, radial integration up to $C\sqrt{\delta/v}$, with the gain in (11), bounds the integral after including the variance polynomial by

```math
 {C\over \delta v}\left[(v/\delta)^p+\sqrt v+\sqrt{v/\delta}\right].
```

This integrates to $O(1/\delta)$. Finally on $`C_0\delta<v\le u/2`$, take $C_0$ so large that $D_F=|F|$. The bound for $\delta v|I|$ times the variance polynomial is

```math
 C\, {|Y-\sqrt{v/h}X|^{2p-1}\over |Y|}.
```

It has an integrable common majorant. Use $dv/v$ in the form $`\log(1/\delta)\,|d\xi|`$. This proves (9) by (10) and dominated convergence, including the endpoints. In the limit the variance polynomial is $u^p(Y\cdot e_\perp)^{2p}$, positive on an open part of the bump. All remaining factors in the integral against $8B_0/|Y|^2$ are nonnegative and positive on a common open patch. In particular $`k_p>0`$. The construction uses only the existence of a sufficiently small *fixed* $\delta$. This proves (1) once the two finite positivity checks below are made.

A related consequence of the proof is that on a compact interior patch of the scaled variables of the eight-body cut one has a nonzero leading-power interference even with the factors $VS$ stripped. In fact choose $\delta$ small and restrict around an interior point of (10), with the soft direction and hard momenta as above. The opposite-beam logarithmic residue has a definite negative sign there. The restriction on the separate scaled directions and energies in this observation is a restriction on the integrand. It is not an additional allowed test in the problem.

## 5. Exact finite checks

All spin traces below use $`\{\gamma^\mu,\gamma^\nu\}=2g^{\mu\nu}`$ and $\overline M=\gamma^0M^\dagger\gamma^0$. Write

```math
 L^{ij}(p,q)=2(p^iq^j+p^jq^i-g^{ij}p\cdot q),\qquad s_i=g^{ii}.
```

For $B_0$ use $T=z(1+s^2,2s,0,1-s^2)$, $`p_h=uP,\ q=P-T,\ K=q-p_h`$, and the current

```math
 R^i=\gamma^i\not K-D^i K^2/(q\cdot D).
```

The second term follows from using the axial photon numerator of §2, $q\cdot J_A=0$ and $`\bar u(p_h)\not q\not K=K^2\bar u(p_h)`$. Squaring the active row against $\not D$ gives

```math
 \sum_{i,j}s_i s_j L^{ij}(P,T)
 \mathrm{tr}\big(\not p_h R^i\not D\,\overline R^j\big)
 =\tfrac{85}{4}(P\cdot T)^2 P\cdot D\qquad(z=1/2,\ u=1/8). \tag{13}
```

This projection measures the leading spinor components feeding the hard tree because the on-shell spinors along $P$ have $`\bar v_\sigma(xP)\not D v_{\sigma'}(xP)=2xP\cdot D\,\delta_{\sigma\sigma'}`$. Equivalently project the active propagator numerator on shell along $D$ first, since its change is proportional to $\not D$ and drops out in (13). Divide by $(q^2 K^2)^2$, where $K^2=(1-u)q^2$, $q^2=-2P\cdot T$. This gives strictly positive leading strength of order $\lambda^{-4}$ for $s/\lambda\to |r|/2$. Holding plus momentum instead of energy fixed changes the fraction by $O(\lambda^2)$ and leaves the leading coefficient unchanged since the trace is smooth in the plus fraction, with overall fourth power in $s$ by the transverse vertex count. Both sides of (13) are polynomials of degree at most six in $s$, since $q\cdot D$ is constant. Thus seven distinct rational evaluations suffice.

For the hard check set $`A_0=xP,\ B_0'=yD`$ and let $`(c_1,c_2,k)`$ run over permutations of the displayed hard momenta. The annihilation current for radiation from the pair is

```math
 M^{ij}=\gamma^j{\not c_1+\not k\over 2c_1\cdot k}\gamma^i
 -\gamma^i{\not c_2+\not k\over 2c_2\cdot k}\gamma^j .
```

The initial-spin average for this term, stripped of charges and coupling, is

```math
 {\sum_{i,l,j}(-s_j)s_i s_l L^{il}(A_0,B_0')
       \mathrm{tr}(\not c_1 M^{ij}\not c_2\overline M^{lj})
 \over 2[(A_0+B_0')^2]^2}.
```

The six values in lexicographic slot order are $(80,208,80,208,208,208)/9$, summing to $992/9$. Both photon Ward contractions vanish between the external spin sums. Deleting the second term fails the real-photon Ward test. No flavor labeling enters the measurement.

As a direct check on (10), choose the fixed-plus four-vectors of (13) at $s=3/5$ and replace the spectator by $p_h=(u-\eta^2)P$. Add a photon
$k=\eta^2(1+\eta^2,0,2\eta,1-\eta^2)$.
These are rescaled jet coordinates. The common transformation $`(p^+,p_\perp,p^-)\mapsto(p^+,\lambda p_\perp,\lambda^2 p^-)`$ is a boost and dilation, so scalar products in the jet scale as $\lambda^2$. The polarizations can be taken as $(0,1,0,0)$ and $(\eta,0,1,-\eta)$. For clarity, put $q=P-T,\ \ell=q-k,\ K=\ell-p_h$, and $G^i(p)=\gamma^i-p^i\not D/(p\cdot D)$. With spinors and common factors omitted the one-insertion amplitude uses the rows

```math
 G^i(q),\qquad
 \left[\not\epsilon{\not p_h+\not k\over 2p_h\cdot k}\gamma_i+
 \gamma_i{\not p_h-\not q\over(p_h-q)^2}\not\epsilon\right]\not K
```

divided by $q^2 K^2$. The two-insertion rows are

```math
 \not\epsilon{\not T+\not k\over2T\cdot k}G^i(\ell)-
 G^i(\ell){\not P-\not k\over 2P\cdot k}\not\epsilon,\qquad
 \gamma_i\not K
```

divided by $\ell^2 K^2$. The projection on the active row again uses $\not D$. At $\eta=0$ the would-be $\eta^{-4}$ numerators vanish against the external spin sums. The $\eta^{-3}$ coefficients come from differentiating the second polarization, with derivative $D$, since the momentum shifts start quadratically. The spin trace gives the scaled ratio $4\eta^6 I/B_0\to-8$ in these coordinates, with $v=\eta^2,\ F=(0,2\eta)$. The exact ratios are between $-9$ and $-7$ at both $\eta=1/8,1/32$. Transposing the one-sided subtraction in $G^i$ incorrectly gives $-64/85$ in the limit with the same normalization.

The accompanying Python verifier uses rational matrices to check the Clifford algebra, (13), the recoil, the hard spin sums and Ward identities, the radiative trace, two negative controls, sample variance identities and the final charge arithmetic. It does not automate the analytic tree estimates, limiting integrations or completeness arguments.

## 6. Sharp upper bounds for a class of weights

The same powers and logarithm give upper bounds for more than the products in (2). Keep the separated patches and the compact hard, tag, $U,d$ localization of §1. For the positive patch use any finite list of moments

```math
 M=\langle G_+ f(\widehat{\mathbf v})\rangle,
```

with $f$ a vector of smooth angular functions including the constant one. Use only $S$ for the wide patch and the usual variables $z,\mathbf r,t$. Other moments here are confined to the hard and negative patches. Impose two zeros on the smooth test as a function of its arguments, with the other arguments free.

* It vanishes at $S=0$.
* It vanishes at $M=z f(n_T)+U f(n)$, for any positive cap direction $n$ and any positive plateau direction $n_T$ whose transverse component is parallel to $\mathbf r$.

These conditions may be imposed just on the ranges used in the argument, with the zeros taken for independent arguments, including $t$. An arbitrary signed smooth test of this class gives $O(\lambda^4 L_\lambda)$. An ambient nonnegative smooth test gives $O(\lambda^8 L_\lambda)$. The examples above satisfy the corresponding zeros. For signed tests the claim concerns the linear extension by differences of allowed weights.

Indeed the same multiplicity argument leaves eight outgoing particles. Write $`a_1=hG_+(\mathbf v_h),\ a_2=wG_+(\mathbf v_w)`$, so $`a_1+a_2=U`$. In a convex coordinate disk for the positive cap replace the two untagged directions by their barycenter with weights $`a_1,a_2`$. Call the resulting vector of moments $`M_*`$. Taylor's formula, with the first-order terms canceling, gives

```math
 |M-M_*|\le C{a_1a_2\over U}\,R^2\le CwR^2 .
```

This keeps the constant moment, the actual tag, and the remaining arguments fixed. For a signed test integrate the mixed derivative in $S$ and the segment from $`M_*`$ to $M$. Its value is bounded by $C S wR^2$. For a nonnegative test the first derivatives at either zero vanish. Divide out $S^2$ by the second-order Taylor formula in $S$. The resulting smooth quotient and its first derivative along the moment segment still vanish at $`M_*`$, by the other zero for every $S$ and continuity. Taylor expansion along that segment gives $C S^2 w^2 R^4$ for the original weight. These are precisely the bounds used in (6), giving the conclusions. Sharpness follows from (1).

## Unresolved issue

The second line of (1) rules out extending the first line’s order of suppression to every allowed test. Neither line excludes a much larger, even unsuppressed, answer for other tests. In particular, where the energy and variance factors are absent, the regions with fewer forward particles and unresolved wide radiation must be combined with virtual interferences. The calculation does not control that sum. No inference about the limsup for some allowed test being strictly positive follows from the cut density alone.


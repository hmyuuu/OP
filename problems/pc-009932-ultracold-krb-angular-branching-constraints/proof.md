# Which angular channels can supply the two excesses in ultracold KRb exchange?

**PC-9932 (PC-009932) · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

The enhanced product pairs \(A=(8,15)\) and \(B=(12,5)\) have almost the same recoil energy and exactly the same minimum coupled rotational angular momentum. Other observed pairs contain their angular channels at higher recoil. This permits a test of **any** common nonnegative channel intensities that increase or stay constant with recoil, even with different functions for every coupled rotation and partial wave. The smallest allowed multiplicative violation of monotonicity for the central table is 2.66748 under a conservative model of within-pair escape losses. It remains 1.49436 in a simultaneous deterministic error box of twice the reported error scale.

There is a constructive alternative within a restricted class. Suppose just one probability-conserving interaction between two product pairs follows a common monotone source. The data then force transfer from \((6,17)\) to \((12,5)\). The high population of \((8,15)\) must already be present before that interaction. A single angular-channel exchange attains both measured centers, conserves the full table total and fits all remaining nonthreshold pairs within 1.433 error scales plus a small digitization allowance. At twice the error scale, at least 66.30% of the central \((8,15)\) signal must have \(L\ge20\) in this model. We give the angular matrix element and a necessary strength test for a direct coupling. The source is inferred and highly flexible. The construction demonstrates compatibility and gives discriminating predictions. The actual microscopic mechanism remains open.

## 1. Experimental inputs and conventions

The data reference throughout is [Precision test of statistical dynamics with state-to-state ultracold chemistry](https://arxiv.org/pdf/2012.15842v1), especially Fig. 3, Tables S2–S4, Fig. S4 and §§S3–S9. The journal version is [Nature 593, 379–384 (2021)](https://doi.org/10.1038/s41586-021-03459-6). All quantitative inputs below use the preprint version. The [review, §4.2 and Fig. 9](https://arxiv.org/pdf/2107.01088) distinguishes these two unexplained pairs from the near-threshold pair \((12,7)\). The [full-dimensional potential and quantum statistical study](https://doi.org/10.1021/acs.jpca.1c04506) is relevant prior work on overall distributions. We do not infer a new potential or a pair-specific resolution from its abstract.

For \(i=(a_i,r_i)=(N_{\rm K_2},N_{\rm Rb_2})\) put \(j=N_{\rm prod}\) and \(L=L_{\rm prod}\). Use the experimental counting assumptions, including spectator nuclear spins, even \(a_i\), odd \(r_i\), total mechanical \(J=1\), and negative parity. At fixed total projection the set of labels is
\[
 S_i=\{(j,L): |a_i-r_i|\le j\le a_i+r_i,\quad L\ge0\ {\rm even},\quad
 |j-L|\le1\le j+L\}.
\]
This follows by the two angular momentum additions and parity. The \(j\) endpoints are odd. Each odd \(j\) has two \(L\)'s and each even \(j\) one. Thus \(d_i=|S_i|=3\min(a_i,r_i)+2\). A label shared by two rows describes two distinct physical channels with the same \(j,L\). The equality of their source laws below is a hypothesis. Projection averaging can be absorbed into the intensity for a label.

The 57 pairs in Table S3 have total dimension 711. We keep \((12,7)\) for normalization and set it aside in the tests, leaving 56 rows of total dimension 688. There are no data for the two energetically forbidden rows in our fit. From Eq. S.3 and Table S2 we use, in \({\rm cm}^{-1}\),
\[
 T_i=9.7711-0.05478155u+0.000000078641u^2
             -0.02188943v+0.0000000129507v^2,\qquad
 u=a_i(a_i+1),\quad v=r_i(r_i+1).
\]
Only recoil order enters the main certificates. A common exoergicity shift cancels. These are central spectroscopic inputs.

### Reproducing the table

The plotted normalized probabilities contain corrections for ionization, geometry, cycles and drift. Dividing Table S4 coincidences by run lengths alone would give a different observable. We use the *unbroadened* blue markers in Fig. S4. The following describes the extraction in enough detail to audit the embedded inputs.

* The public PDF retrieved from [arXiv](https://arxiv.org/pdf/2012.15842) had SHA-256 `8090cea607816d55b15a1e5552ad303a8dc2e32a198a90715764bbae88741290`. In that file inflate object 891's Flate stream on PDF page 28. For the 57 filled blue circles in drawing order take the last two numbers of the affine transform immediately before `0 0 1 rg`. The initial point is at the right of the circle. Its center has the same \(y\) and an \(x\) smaller by \(4(0.5003362)\). The red diamond's left vertex also has the center's \(y\). Use the analogous red fill transforms.
* The reference grid starts at \((37.5989646,47.0597371)\) with spacings \(76.8943\) horizontally and \(48.27555\) vertically. The blue abscissa in energy units after centering agrees with \(T_i+0.0075\) to within \(7\times10^{-6}\) for every row. The offset is an empirical registration of the displaced markers. The red heights agree with \(100d_i/711\) within \(2\times10^{-6}\) percentage points. This checks row assignment independently of the blue heights.
* Round \((y_i-47.0597371)/48.27555\) to \(10^{-4}\) percentage points, giving \(p_i\). The sum is 100.0036. Throughout, use these common intensity units, called pp below. To convert to probabilities divide by 100.0036. The small discrepancy from 100 is retained so the arithmetic is reproducible. The verifier embeds the transforms and the Table S4 triples \(n_i,m_i,s_i\) of screened count, background and background fluctuation. It does not certify the transcription against a remote PDF.

The important rows are as follows. The indices are zero-based in the verifier.

| Symbol | Index | Pair | \(j\) interval | \(T\) | \(p\) (pp) | \(h\) (pp) |
|---|---:|---|---|---:|---:|---:|
| A | 46 | (8,15) | 7–23 | 0.574519 | 6.6825 | 0.7815 |
| B | 55 | (12,5) | 7–17 | 0.570421 | 3.9562 | 0.4917 |
| C | 48 | (10,3) | 7–13 | 3.483410 | 0.8237 | 0.2096 |
| D | 38 | (6,17) | 11–23 | 0.773461 | 1.9302 | 0.2793 |
| E | 36 | (6,13) | 7–19 | 3.486966 | 1.6489 | 0.3010 |
| H | 53 | (12,1) | 11–13 | 1.183313 | 0.7930 | 0.1172 |
| I | 9 | (0,19) | 19–19 | 1.454987 | 0.4040 | 0.0998 |
| F | 17 | (2,15) | 13–17 | 4.189696 | 0.9355 | 0.1967 |
| G | 39 | (8,1) | 7–9 | 5.783457 | 0.6786 | 0.1590 |
| J₁ | 47 | (10,1) | 9–11 | 3.702302 | 0.3103 | 0.0704 |

Thus the two ratios to counting are 1.82734 and 1.65456. With the §S5 error prescription take
\[
 h_i=\left\lceil10^4p_i
 \sqrt{\frac{n_i+s_i^2}{(n_i-m_i)^2}+0.11^2}\right\rceil/10^4,\qquad
 [l_i,u_i]=[\max(0,p_i-\delta-bh_i),\ p_i+\delta+bh_i].
\]
Central calculations use \(b=\delta=0\). The error-box family uses \(\delta=0.001\) pp as a digitization sensitivity allowance and varies \(b\). These are simultaneous tolerance tests, with no independence assumption and no assigned confidence level. They are homogeneous fits to relative intensities up to the common scale of the reported plot. Unless specified, imposing a separate total on a varied table is unnecessary. The explicit dynamical fits below also preserve the nominal total exactly. The appendix gives a separate model-dependent statistical diagnostic.

## 2. A test of channel-dependent escape and formation laws

Let \(x_{ic}\ge0\) be the intensity in label \(c\in S_i\) before any final within-pair loss. Test the hypothesis
\[
 x_{ic}\le \rho\,x_{kc}\quad
 (c\in S_i\cap S_k,\ T_i<T_k),\qquad \rho\ge1. \tag{1}
\]
At \(\rho=1\), this permits arbitrary nonnegative nondecreasing functions \(w_c(T)\), one for each \(j,L\). Examples include arbitrary angular propensities followed by a different monotone centrifugal filter in every partial wave. Step functions are allowed. At a finite set of distinct energies one can interpolate continuously between knots. No Lipschitz bound is imposed. A large \(\rho\) means a large decrease somewhere when comparing the same label at higher recoil. It can also measure dependence on the two individual rotations beyond \(j,L,T\).

Write \(Q_i=\sum_c x_{ic}\) and let the observed model intensity \(y_i\) obey
\[
 \eta_i Q_i\le y_i\le Q_i,\qquad \eta_i=1-\epsilon d_i. \tag{2}
\]
We study unit escape (\(\epsilon=0\)) and a conservative relaxation (\(\epsilon=0.001\)). To see its scope, assume a pair-preserving escape operator with probability matrix \(0\le M_i\le1\) on the angular multiplicity space and average transmission \(\operatorname{tr}(M_i)/d_i>0.999\). Then \(\|1-M_i\|\le\operatorname{tr}(1-M_i)<0.001d_i\), so (2) holds even for an anisotropic or coherent input in that block. This uses a closed bound for convenience. The same argument applies to a diagonal filter. We optimize over the entire scalar relaxation (2). Sharpness below refers to that relaxation. The reverse-capture calculation of §S9 alone does **not** establish pair preservation, identify the short-range inputs, or bound a unitary rotation between pairs. Equations (1) and (2) are a deliberately testable class.

### Lemma 1. Reduction to cumulative steps

For each label, let \(f_{ic}\) be the minimum of \(x_{kc}\) over all rows containing the label at \(T_k\ge T_i\), including row \(i\). It is nondecreasing and \(f_{ic}\le x_{ic}\le\rho f_{ic}\). Conversely, any choice in these intervals satisfies (1). With \(V_i=\sum_c f_{ic}\), a fit exists exactly when one can find nonnegative nondecreasing \(f\) with
\[
 l_i/\rho\le V_i\le u_i/\eta_i. \tag{3}
\]
Indeed \(Q_i\) can range from \(V_i\) to \(\rho V_i\) by a rowwise scalar multiplication, and the union of reachable outputs under (2) is \([\eta_i V_i,\rho V_i]\). Zero rows cause no division problem.

The allowed \(L\)'s at any fixed \(j\) are the same wherever \(j\) occurs. Thus it suffices to work with the sum over \(L\), assigning it to the smaller allowed \(L\) for a realization. The cone of \(V\)'s is generated by columns
\[
 K_{i,jr}={\bf1}\{j\in[|a_i-r_i|,a_i+r_i],\ T_i\ge T_r\}, \tag{4}
\]
where \(j\) occurs in row \(r\). The first \(r_i\) in this formula is the Rb rotation, while \(r\) indexes a recoil knot. This follows by taking successive differences of each nondecreasing sequence.

### Lemma 2. Angular coverage

For multisets \(P,N\) of rows, suppose that for each label the recoil list on \(P\) can be matched injectively to equal or greater recoils on \(N\) containing that label. Equivalently, sort both lists in descending order and compare elementwise, requiring enough entries on \(N\). Every column in (4) then has at most as many ones on \(P\) as on \(N\). Summation with nonnegative coefficients and (3) gives
\[
 \boxed{\quad \rho\ \ge\ \frac{\sum_{i\in P}l_i}
               {\sum_{i\in N}u_i/\eta_i}.\quad} \tag{5}
\]
The matching can depend on the angular label. This freedom lets several low-population pairs constrain a much larger one.

Write \(P\preceq N\) for this matching property. Two disjoint comparisons are decisive.
\[
  A+H\preceq C+D,\qquad B+I\preceq E. \tag{6}
\]
For the first, the union of the two right intervals is exactly \(A\) and their overlap is \(H\). On the overlap assign \(H\) to \(C\), which has higher recoil, and \(A\) to \(D\). Elsewhere either available row covers \(A\). For the second, \(B\) and \(I\) are disjoint subintervals of \(E\), both at lower recoil. The \(j=18\) slack is harmless. The extra rows \(H,I\) consume capacity even though neither is one of the named anomalies.

### Theorem 1. Sharp size of the required departure

| Fit | Rows omitted from the 56 | \(\epsilon\) | Minimum \(\rho\) | Binding comparison |
|---|---|---:|---:|---|
| Centers | none | 0 | 2.714514 | \(A+H\preceq C+D\) |
| Centers | none | 0.001 | 2.667484 | same |
| Centers | A | 0.001 | 2.591422 | \(B+I\preceq E\) |
| \(b=2\) | none | 0.001 | 1.494360 | \(A+H\preceq C+D\) |
| \(b=2\) | A | 0.001 | 1.381809 | \(B+I\preceq E\) |

The exact fractions are printed by the verifier. For example, the unit result is \(7.4755/2.7539\). With both centers included and the loss relaxation the result is \(724540411/271619380\). These lower bounds come from (5). To certify attainability, `BASES` in the verifier specifies step columns from (4) and active rows of (3). For each basis solve for the column weights and \(z=1/\rho\) by exact rational elimination, using equalities \(V_i=u_i/\eta_i\) or \(V_i=z l_i\). Check nonnegativity, **every** retained inequality and exact equality of \(z\) to the reciprocal of the lower bound. This is a short primal certificate independent of the search that found the bases. No assertion about global optimization relies on convergence of a numerical optimizer.

At \(b=2,\rho=1,\epsilon=0.001\), the largest values allowed by the right sides of (6) after paying for \(H,I\) are at most 3.24075 pp for A and 2.09446 pp for B. Their observed lower edges are 5.1185 and 2.9718. These comparisons remain meaningful even if the rest of the table is ignored.


## 3. How many exceptional pairs are needed?

In this section set \(\rho=1\) and \(\epsilon=0.001\). An omitted row is unconstrained. For a comparison \(W=(P,N)\) write \(b_W\) for its crossing, where the lower numerator of (5) equals the upper denominator. For the following rows none of the left lower edges are clipped at the crossing, so
\[
 b_W=\frac{\sum_P(p_i-\delta)-\sum_N(p_i+\delta)/\eta_i}
              {\sum_P h_i+\sum_N h_i/\eta_i}.
\]
All comparisons are checked directly on \(j,L,T\) in the verifier. In the fourth comparison \(F=(2,15)\). In the third, numbers are row indices from the data array.

| \(P\) | \(N\) | Crossing |
|---|---|---:|
| \(A+H\) | \(C+D\) | 3.345450439 |
| \(B+I\) | \(E\) | 2.976297592 |
| \(4+6+30+43\) | \(13+15+17+21\) | 1.410888438 |
| \(B\) | \(C+F\) | 2.414051063 |
| \(A\) | \(C+D\) | 3.032634861 |
| \(A\) | \(G+J_1+D\) | 2.864192161 |
| \(B\) | \(E\) | 2.843648849 |

### Theorem 2. Exact trimming thresholds and the ambiguity at A

The minimum \(b\) admitting a fit after omitting at most zero, one, or two rows is, respectively, the first, second, or third crossing above. With one omission at its optimum, the possible omissions are **A, C or D**. From the third crossing inclusive up to the fourth exclusive, the complete list of feasible two-row omissions is
\[
             \boxed{\{A,B\},\quad\{D,B\}}. \tag{7}
\]
At the fourth crossing an additional solution omits \(D,E\).

**Proof.** Every violated comparison must lose a row. The first two comparisons are disjoint. At the second crossing the first and fifth still fail, so a single omission must belong to their intersection \(\{A,C,D\}\). Below the fourth crossing the last four comparisons all fail. If B is retained, the last and fourth require deleting E and one of C or F. The sixth would survive intact. Hence B must go. The fifth and sixth now require A or D. Neither allowed deletion set touches the third comparison, proving its lower bound. For the reverse implications, the bases named `r0`, `r1A`, `r1C`, `r1D`, `r2A`, `r2D`, `new` certify feasibility by the same full-row test as in Theorem 1. A feasible fit persists in any wider box. This proves the assertions, including the endpoint where (7) ceases to be exhaustive.

This result localizes the source of the ambiguity. If the common law is kept for A and released for D, D would need at least 4.32999 pp under that law at \(b=2\), whereas its upper edge is 2.4898 pp. Conversely, keeping D severely constrains A. The data select B more directly than they select A.

## 4. A flux-conserving dynamical construction and an inverse test

Here we impose **unit transmission** for the 56 rows and apply one unitary transformation supported on the outgoing channels of at most two different rows after a common monotone source. All other row totals remain fixed. The threshold row is a spectator with its observed intensity. All intensities are flux normalized at the same total energy. Different kinetic energies do not prevent on-shell coupling. The initial angular weights can be realized by an incoherent diagonal density or as squared moduli of amplitudes. The examples use permutation of modes so phases do not affect the resulting populations.

Such a transformation need not reflect any flux. In a two-sided representation its transmission matrix \(U\) can be embedded as
\[
 \begin{pmatrix}0&U^{\mathsf T}\\ U&0\end{pmatrix}.
\]
This matrix is symmetric and unitary. Thus near-unit reverse capture does not exclude the construction. A source proportional to the identity would be unchanged by any such transformation. A strongly structured common source is essential here.

### Theorem 3. Unique pair of interacting blocks

For \(b\le2\), if this model fits, the only possible transfer is **from D to B**. The proof also covers any nonnegative conservative reassignment supported on just two rows. Indeed, deleting the affected rows leaves a fit in the enlarged loss class, so by (7) and its lower-bound proof they must be A and B or D and B. In the first case (6) requires *both* totals to rise relative to the source, impossible by conservation. In the second, the second comparison requires B to rise. The first makes D the donor.

Let \(q_i\) denote the row total before interaction, \(y_i\) after, and \(\Delta=q_D-y_D=y_B-q_B\). Reapplying (6) at unit escape gives
\[
 \Delta\ge y_A+l_H-u_C-u_D. \tag{8}
\]
Furthermore E at higher recoil covers \(7\le j\le19\) in A. The complementary part of A is therefore constrained by
\[
 y_A(j\ge20)\ge y_A-u_E. \tag{9}
\]
Every such channel has \(L\ge20\). This statement concerns the outgoing A distribution, since A is untouched. At \(b=2\) the permitted lower edge on A already forces \(\Delta\ge1.9424\) pp. If A and B take their centers, (8) requires \(\Delta\ge3.5064\) pp and (9) requires at least 4.4306 pp in high \(j\). These are 88.63% of B and 66.30% of A, respectively. Pair \((4,19)\) contains every one of these high labels at smaller recoil and has upper edge 3.4290 pp. Thus even this transfer model requires the shared high-\(j\) weight to rise by at least 1.0016 pp from 0.35939 to 0.57452 \({\rm cm}^{-1}\) for the centered targets.

**Single-mode restriction.** Suppose only one basis channel in D mixes with one in B. A donor with \(j\le19\) cannot work. In that case every \(j\ge20\) label of A survives in D at higher recoil with at least the same intensity, requiring \(u_D\ge l_A-u_E\), which fails at \(b=2\). A donor with \(j=20,21\) has intensity at most the entire upper edge of \((2,19)\) at higher recoil, 1.6484 pp, below (8) even with free target positions. The only remaining donor labels are
\[
 (j,L)=(22,22),(23,22),(23,24).
\]
Every receiver in B has \(j'\le17,L'\le18\). Hence a single basis-channel explanation of this type needs \(|\Delta L|\ge4\) and \(|\Delta j|\ge5\). The restriction to one basis channel on each side matters here. It cannot be inferred for an arbitrary unitary between whole blocks.

### Theorem 4. Exact realization and simultaneous sharpness

Hold A and B at their centers. At unit transmission the least feasible \(b\) in the one-interaction model is
\[
 b_*=\frac{7332}{5117}=1.4328708\ldots .
\]
For **every** \(b\in[b_*,2]\) there is a single-mode swap attaining equality in both (8) and (9), preserving the nominal total including the spectator. The following values are in pp.

| \(b\) | D before | B before | Transfer | D after | A with \(j\ge20\) |
|---|---:|---:|---:|---:|---:|
| \(b_*\) | 6.181538 | 0.106063 | 3.850137 | 2.331401 | 4.601306 |
| 2 | 5.996200 | 0.449800 | 3.506400 | 2.489800 | 4.430600 |

**Proof and construction.** At \(b\le2\) Theorem 3 leaves the third comparison of §3 untouched. Putting \(\eta_i=1\) in its crossing gives exactly \(b_*\). For the matching upper bound, `SWAPS` gives two explicit lists of nonnegative weights. For a triple \(j.r.n\) add \(n/\mathrm{den}\) to \((j,j-(j\bmod2))\) on **every** retained row containing it with \(T_i\ge T_r\). All other weights begin at zero. This is a common monotone function by construction. Swap \((22,22)\) of D with \((17,18)\) of B, which initially has zero weight. The verifier evaluates every row before and after, checks the two centers, both equalities, all boxes and the total. A second construction exchanges the names of the \((22,22)\) and \((23,24)\) source labels everywhere, then swaps the latter into B. Their incidence is identical in this table since every \(j\) interval has odd endpoints. It gives the same fit. Linear interpolation of either construction's endpoint weights preserves monotonicity, the fixed permutation, both equalities and the total. The constraints \(p_i-\delta-bh_i\le y_i\le p_i+\delta+bh_i\) are affine and \(y_i\ge0\). This proves the continuous claim.

The construction uses many fitted source weights, with jumps allowed between closely spaced recoils. Its real content is the unique transfer support, the minimum amount and the forced angular distribution **conditional on the specified model**. The nearly degenerate A and B cannot produce the effect by mixing only with one another. Agreement of an inverse construction with the same observations that constrain it provides no independent evidence of that interaction.

## 5. Direct angular coupling and a strength test

A formal exchange of two channels still leaves the question of whether an angular potential can couple them. Use normalized spherical harmonics \(C^a_m=\sqrt{4\pi/(2a+1)}Y_{am}\) and the scalar operator
\[
 W_{abk}=[C^a(\widehat r_{\rm K})\otimes C^b(\widehat r_{\rm Rb})]^k
                     \cdot C^k(\widehat R),\qquad
 X^k\cdot Y^k=\sum_q(-1)^qX^k_qY^k_{-q}.
\]
Here \(a,b,k\) are tensor ranks, with \(b\) local to this section. A term in the potential is \(v_{abk}(R)W_{abk}\), after vibrational projection. For a direct D to B matrix element the two rotor triangle and parity rules force even \(6\le a\le18\) and even \(12\le b\le22\). Also \(k\) is even with \(|a-b|\le k\le a+b\), and must couple both \(j\) to \(j'\) and \(L\) to \(L'\). A truncation below either required rotor rank removes the direct matrix element. Multistep processes can evade this test.

For the three possible donor modes of Theorem 3, all 17 B modes and all these ranks, there are 19,740 triangle-allowed terms. The largest squared magnitude at fixed \(J=1\) is
\[
 g_{\max}^2=\frac{87741990336}{43065710046875}\simeq0.002037397973
\]
attained for \((23,24)\to(17,18)\) and \((a,b,k)=(6,12,6)\). This is precisely the second possible realization in Theorem 4. For the first realization the same ranks give \(6592858272/1791350279609375\). Thus neither transition is angularly forbidden. This is a matrix element calculation, with no claim that a local potential isolates a single transition.

**Calculation.** We specify the recoupling identities used so that the result is independent of software conventions. Write \(c(x,m;y,n|z)\) for the real Condon–Shortley Clebsch–Gordan coefficient with final projection \(m+n\). Set \(t=j'\), \(l=L'\), and \(r=w-u,\ s=t-w-j+u\). Compute
\[
 R=\frac{\sum_{u,w}
 c(6,u;17,j-u|j)c(12,w;5,t-w|t)c(a,r;b,s|k)
 c(6,u;a,r|12)c(17,j-u;b,s|5)}
 {c(j,j;k,t-j|t)} .
\]
The stretched projections make the denominator nonzero whenever the triangle holds. This is the change of coupling order for the four momenta \(6,17,a,b\), found by expanding the states in magnetic substates. In particular
\[
 R^2=(2j+1)(2k+1)25\cdot11
 \left\{\begin{matrix}6&17&j\\a&b&k\\12&5&t\end{matrix}\right\}^2 .
\]
The rotor harmonic matrix element between \(N,m\) and \(N',m+q\) is
\(\sqrt{(2N+1)/(2N'+1)}c(N,0;a,0|N')c(N,m;a,q|N')\).
Inserting twice and using the Wigner–Eckart theorem gives the squared reduced two-rotor element
\[
 Z=(2t+1)R^2\frac{13\cdot35}{25\cdot11}
       c(6,0;a,0|12)^2 c(17,0;b,0|5)^2 .
\]
The scalar product rule in a coupled basis then gives
\[
 |g|^2= Z(2L+1)c(L,0;k,0|l)^2
 \left\{\begin{matrix} j&L&1\\ l&t&k\end{matrix}\right\}^2 .
\]
These are standard angular momentum identities. See [the scalar product rule, §7.1](https://ndl.ethernet.edu.et/bitstream/123456789/33100/1/36.pdf.pdf#page=117) and the [DLMF definitions](https://dlmf.nist.gov/34.2), [Gaunt coefficients](https://dlmf.nist.gov/34.3), [6j](https://dlmf.nist.gov/34.4) and [9j](https://dlmf.nist.gov/34.6) sums. The verifier uses factorial formulas and adds signed square roots exactly after checking that all ratios to one nonzero radicand are rational squares. For \(a=6,b=12\) it also computes the 9j independently via three 6j symbols.

**Necessary pulse area in an isolated two-state reduction.** For diagonal initial populations in the two modes and a two-state unitary, the net transfer is the transition probability times the difference in initial populations. At \(b_{\rm box}=2\) with centered targets this implies
\[
 P_{\rm tr}\ge\Delta/q_D\ge 1-2.4898/5.9962>0.58477 .
\]
If the waves are modeled by an isolated time-dependent Hermitian two-state Hamiltonian with off-diagonal energy \(V(t)\), a pure donor's receiver probability obeys
\(|\dot P|\le2|V|\sqrt{P(1-P)}/\hbar\) by the Schrödinger equation. Integration gives \(\int |V|\,dt/\hbar\ge\arcsin\sqrt{P_{\rm tr}}>0.87\), using the sine series upper bound at 0.87. If the coupling is solely through the above angular expansion, then
\[
 \sum_{abk}\int |v_{abk}(t)|\,dt/\hbar>19.274 .
\]
The triangle inequality gives this conservative number in the specified harmonic normalization. It is a test for a proposed isolated-channel effective trajectory. No radial trajectory, detunings or potential coefficients are extracted here. This argument does not bound general stationary multichannel scattering.


## 6. Implications and open work

Two checks for a dynamical calculation follow. First, resolve A by orbital angular momentum. At centered targets and two error scales, a fraction below 0.6630 in \(L\ge20\) rules out the entire unit-escape single-interaction model. Second, in a calculation that can switch the putative coupling off while keeping its source fixed, D must recover to at least 5.9962 pp and B must fall to at most 0.4498 pp. A general fit that removes the pair selectivity of both rotations can instead be tested directly by (6), without estimating any channel functions.

The original experiment tested counting and removed outliers sequentially. The comparisons here derive from angular support and recoil order. They test a larger functional class and show why the two rows occupy different positions in a conservative account. We did not find these inequalities, sharp fits, or the single-interaction alternative in the cited experimental and statistical work. This is a limited priority assessment.

There is no derivation of the fitted source from complex formation. Spin changes, energy-dependent resonances, coherent recapture, angular interactions involving several pairs and unmodeled efficiency errors could violate different assumptions. In particular, a high angular rank is a reason to check the potential carefully. The explicit swap is an effective on-shell example. Its required strength and isolation remain unverified. Establishing the actual cause requires physical entrance amplitudes and propagation or new discriminating measurements. The result is partial.

## Appendix. A finite-count diagnostic with selection over angular covers

This section checks sensitivity to a particular noise model. It is logically separate from the deterministic certificates. It uses the *simpler* comparisons \(A\preceq C+D\) and \(B\preceq E\). Error-bar multiples above are not Gaussian significances.

### Diagnostic assumptions

For each row let \(e_i\) be a fixed relative exposure, \(\lambda_i=e_i y_i\) the nominal signal count, and \(\beta_i\) the background mean. Model independent gains \(Z_i\sim N(0,1)\), with conditionally independent screened counts
\[
 N_i\mid Z_i\ \sim\ {\rm Poisson}\big(\beta_i+\lambda_i(1+0.11 Z_i)_+\big).
\]
Take the true background in \([m_i-0.05,m_i+0.05]\) and allow the relative exposures, up to a common scale absorbed into \(y\), to lie within 0.5% of \(\widehat e_i=(n_i-m_i)/p_i\). This is a reconstruction of the plot's effective offsets based on the linear normalization of §S6. The extra margins are sensitivity choices. We have no experimental guarantee that they bound calibration error. In particular the gain-correction factors used in the plotted data are themselves estimated. The model treats exposures as fixed design information. Its numerical result is conditional on that idealization and the nuisance intervals containing their true values. There is no claim of conditional independence given fitted corrections. A full reanalysis would require the original offsets and their joint uncertainties.

### Test and validity under the model

For a cover with target \(i\) and controls \(K\), test \(y_i\le\sum_{k\in K}y_k/\eta_k\). For a candidate signal \(s\ge0\), background \(\beta\) and signed tilt \(u>-1\), use
\[
 M(n;s,\beta,u)=(1+u)^n\exp[-(s+\beta)u-(0.11su)^2/2].
\]
At the true parameters its expectation is at most \(1+10^{-15}\). The Poisson generating function leaves an exponential in the random gain. Without clipping, its Gaussian integral cancels the compensation exactly. For negative \(u\) the clipping only decreases the integral. For positive \(u\) its increase after compensation is at most \(\Pr(Z<-1/0.11)\le\exp[-1/(2\cdot0.11^2)]<10^{-15}\).

For each candidate mean use \(u=0\) and the two tilts
\[
 u=\pm\min\{1/2,z/\sqrt{\beta+s+0.11^2s^2}\},\quad z=2,4
\]
with plus on targets and minus on controls. Divide the sum of the three \(M\)'s by \(3(1+10^{-15})\). For fixed true parameters these choices are independent of the observed count. Multiply the factors for disjoint rows, and take the infimum over means satisfying the cover. The result is bounded above by the product evaluated at the true parameters under the null. Its expectation is therefore at most one, the defining property of an e-value. This nuisance infimum is important. Plugging fitted means directly into the factors could invalidate the argument.

The verifier bounds the infimum from below. Set \(e^+=1.005\widehat e_i\) on the target and \(e^-_k=0.995\widehat e_k\eta_k\) on each control. Then a necessary condition is \(s_i/e^+\le\sum_k s_k/e^-_k\). Work in those scaled coordinates. Because this enlarges the feasible region, even an interval reconstruction suffices **if it contains the true offsets**. For fixed true exposures the bound on the observed event follows by domination by the true-parameter product. If interval containment can fail in repeated sampling, its failure probability must be accounted for separately.

### Details of the enclosure

* Partition each coordinate from 0 to 16 with step 0.01. Enclose each tilt using integer square roots and a \(10^{-7}\) outward grid. For fixed values of the other variables, \(\log M\) is separately concave in \(u,s\), and affine in \(\beta\). The minimum over the enclosing rectangular box is bounded from below by the smallest vertex value on the box. At positive \(u\) it suffices to take the upper \(s\). The tilt and means are allowed to vary independently in this enclosure.
* For \(x=u/(2+u)\), bound \(\log(1+u)=2\operatorname{atanh}x\) from below by \(2(x+x^3/3+x^5/5)\) for \(x\ge0\). For \(x<0\) replace the last term by \(x^5/[5(1-x^2)]\), bounding the negative remainder geometrically. Bound \(\exp(t)\) below by repeated squaring of \(1+t/2^{26}\) with floors. Smaller \(t<-20\) can use zero, larger \(t>24\) can use the bound at 24. Products of these lower enclosures remain lower bounds.
* Beyond the grid, retain at least the zero-tilt term. For a control with signal \(s\ge S=16 e^-\), the verifier checks \(S>80\) and \(0.11^2+1/S+\beta_{\max}/S^2\le1/64\). Thus for \(z=4\), \(32\le |u|s\le40\). From \(\log(1-x)\ge-x/(1-x)\), the log factor before mixing is at least \(32-40n/(S-40)-(40\cdot0.11)^2/2\).
* For each combination of control bins minimize the target bound over a prefix reaching the sum of the upper endpoints, including the upper boundary or the tail if necessary. If a control is already in the tail use just the other rows' zero-tilt guarantees. The minimum bounds the entire continuous region.

The two lower e-values exceed or equal 13,399 and 260 respectively. We enumerated all 139 single-control covers and 440 irreducible two-control covers among the 56 pairs, requiring control recoil above the target and no redundant member in a double. There are 53,863 disjoint single/double combinations. For a **fixed** scan of this form, independence within a combination, Markov's inequality and a union bound over combinations give a family tail bound of at most 0.015435 at the achieved product, using the unrounded enclosures. Independence between combinations is unnecessary.

This is an exploratory, model-based sensitivity check. The enumeration covers selection of rows within this scan. It cannot correct for choosing the class of models, tilts or diagnostics after inspecting the data. It is neither a preregistered significance result nor evidence selecting the particular swap.

## Certificate scope

All embedded intensities, scales, crossing calculations, finite angular scan, step solutions and nuisance enclosures use integer or rational arithmetic. Printed decimals are rounded unless a floor or ceiling is identified. The verifier checks necessary and sufficient sides separately and exercises nine mutations. It depends on the public measurements, angular momentum identities, the assumptions stated for each class and ordinary elementary probability and calculus. It does not propagate a four-body wavefunction, certify the experimental calibrations or determine a potential. No numerical search or network access is needed to run it.

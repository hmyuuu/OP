# Resolving molecular pair order with momentum transfers

**Partial Result for PC-8935 (PC-008935)**  
Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

Can the internal orbital and occupation of a condensate of pairs of identical fermionic dimers be determined without assuming a gap function? Consider a box, one occupied internal species, and an interferometer that in one setting compares momenta separated by one displacement, in parallel across the image. We give a two-sided answer for universal designs in this measurement model. At any fixed filling strictly between zero and one and sufficiently small fixed additive error in units of half the dimer number, **order $\log |W|$ displacements suffice and are necessary** for uniform recovery of the pair spectrum on a momentum box $W$. The upper bound also recovers the matrices themselves in operator norm, simultaneously for every center-of-mass momentum. The lower bound constructs two physical fixed-number states giving identical exact one- and two-particle data on any undersized design. Only one has an extensive pair eigenvalue. The exchange of the two legs of a pair is essential to this lower bound.

We give finite-shot and cutoff bounds, a way to track orbital extent, angular structure and bound-channel weight, and a separate four-dimer test for an ambiguity that survives even the full three-body density matrix. No molecular preparation or measured signal is assumed successful. The results address identifiability and measurement design for [the problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008935/). They leave its experimental existence question open.

## 1. What the experiment would have to measure

The elementary fermion below is one polar **dimer**. A pair is a candidate tetramer. A two-dimer bound state appearing in vacuum and an extensive occupation in the gas are distinct observations. The [electroassociation experiment](https://arxiv.org/abs/2306.00962) imaged dissociation anisotropy and reported a tetramer phase-space density of $0.040(3)$. [Fermi-surface imaging](https://arxiv.org/abs/2602.22447) resolves interaction-induced deformation. Both effects can be present without establishing a condensate orbital in the initial gas. The [experimental program](https://www.quantum-munich.de/experiments/molecules.html) identifies chiral versus nematic order and tetramer condensation as targets.

### Conventions and scope

Use a periodic real-space box, discrete momenta in lattice units, and $N=2n$ dimers, $n\ge1$. Work at a specified microwave setting **before** any binding sweep used for detection. The input can be mixed, interacting and number conserving. Require repeatable independent preparations at that setting for statistical statements. For each total momentum $K$ orient each unordered pair of distinct momenta exactly once,

$$
 i=(p_i,r_i),\qquad p_i+r_i=K,\qquad b_i=c_{r_i}c_{p_i},\qquad
 G^K_{ij}=\langle b_j^\dagger b_i\rangle,\qquad R^K=G^K/n .
$$

Thus $B_u=\sum_i\bar u_i b_i$ gives $\langle B_u^\dagger B_u\rangle/n=u^\dagger R^K u$. Reversing an orientation changes the sign of that basis vector. Within a sector the pairs have disjoint one-particle supports. Consequently

$$
 G^K\succeq 0,\quad G^K_{ii}=\langle n_{p_i}n_{r_i}\rangle\le1,
 \quad \operatorname{tr} G^K\le n .
 \tag{1}
$$

Indeed $2n_p n_r\le n_p+n_r$. These bounds hold for a compression to any measured window. With translation invariance, the full pair matrix is the direct sum of the sectors by momentum conservation. Without it the results concern the sector compressions. Their Rayleigh quotients still lower-bound the full maximum, but coherences between different $K$'s can change the full spectrum. We use pair off-diagonal long-range order (ODLRO) in the spectral sense of a pair eigenvalue proportional to $n$ along a size sequence. The finite-size quantity $\lambda_1(R^K)$ is a normalized pair occupation. It need not count asymptotic bound objects. A stiffness measurement is a separate test of superfluidity.

Let $W$ be a rectangular window of $m$ momentum modes in fixed dimension $d$, and $G^K_W$ the compression to pairs with both legs in $W$. Take a finite abelian padding group $H$ of order $D$ into which differences $W-W$ inject by reduction modulo the side lengths. For width $w_l$ in direction $l$, periods $2w_l-1$ suffice, giving $D\le 2^d m$. Extra padding is allowed. An element $q$ is implemented as the unique **ordinary** difference it represents, with an empty mask if no difference exists. Padding never makes the gas periodic in momentum. The dimension summed over the compressed pair sectors is $P=\binom m2$, with $m\ge2$.

### Measurement model and headline theorem

One displacement $q$ gives all one-mode counts and two-mode coincidences from output ports whose occupied inputs in each port are at most two momenta separated by $q$ or $-q$. One may vary phases, repeat, and measure direct populations. Additional input ports are in vacuum. An exact design has access to the means of these observables. A shot gives a mode-resolved array of outcomes. Assume coherent single-particle routing, phase calibration, and negligible interaction evolution during the readout, or separately bounded errors. These are proposed capabilities. The number of displacements does not count pixels, digital processing, auxiliary paths, or repeats.

**Theorem 1.** For fixed $d$, $n=\Theta(m)$, and fixed accuracy $\epsilon>0$, there are preselected designs with $O(\log m)$ displacements giving simultaneous error at most $\epsilon$ in operator norm for all $R^K_W$, for **every** input, from exact means. For any one fixed input, $O(\log(m/\delta))$ independent shots suffice with probability at least $1-\delta$ at fixed accuracy and filling under the ideal readout. Constants and separate interpretations of these statements are given below.

Conversely, on sufficiently large odd cubes of $m$ modes with $n=\lfloor\nu(m-1)/2\rfloor$, fixed $0<\nu<1$, every fixed list of $t\le(\log_2 m)/12$ displacements admits two translation-invariant states with the same entire momentum occupation distribution and identical exact data as above. For one, $\lambda_1(R^0)>(1-\nu)/8$. For the other, $\max_K\lambda_1(R^K)=O(m^{-1/2})$. Thus even estimating the largest normalized occupation uniformly to any fixed error below $(1-\nu)/16$ requires $\Omega(\log m)$ settings for large $m$. This is a lower bound for nonadaptive universal lists and first and second output moments. It does not lower-bound arbitrary quantum measurements, higher coincidences, or the success probability for a fresh random list against a state fixed in advance.

## 2. A displacement reads entire matrix diagonals

Split each occupied mode coherently into four paths of equal amplitude using three empty paths. Group them into two interferometers A and B. Shift one path of each by opposite recoils and recombine each group on a balanced splitter. In terms of occupied input operators, the outputs have components

$$
 a_{p,\pm}=\frac{c_p\pm e^{i\alpha} c_{p+q}}{\sqrt8}+\text{vacuum terms},
 \qquad
 d_{r,\pm}=\frac{c_r\pm e^{i\beta} c_{r-q}}{\sqrt8}+\text{vacuum terms}.
 \tag{2}
$$

This is an isometry on input columns. Summing over both signs cancels cross terms and the four paths supply unit total squared norm. Include all recoiled outputs in this argument even if some are discarded. The phases are independent uniform fourth roots through $e^{i\alpha},e^{i\beta}$. Define output count differences $X_p=n_{a_{p,+}}-n_{a_{p,-}}$ and $Y_r=n_{d_{r,+}}-n_{d_{r,-}}$. Each has magnitude at most one. For every $p,r$,

$$
 {\mathbb E}\left[16 e^{-i(\alpha+\beta)} X_p Y_r\mid q\right]
 =\langle c_p^\dagger c_r^\dagger c_{r-q} c_{p+q}\rangle .
 \tag{3}
$$

**Proof.** The A and B outputs are distinct orthogonal modes, so first put their number product in normal order. Then discard vacuum terms. The signed sum in A selects cross terms of amplitude $1/4$ with phases $e^{\pm i\alpha}$, likewise in B. The phase average keeps only both positive harmonics. Creation order $p,r$ gives annihilation order $r-q,p+q$. Normal ordering after discarding vacuum components could give spurious contractions. The identity includes $q=0$, overlapping paths and Pauli zeros. No subtraction of a factorized normal background or assumption of Gaussianity occurs. $\square$

For column $j=(p,r)$, put (3)'s random quantity in row $i=(p+q,r-q)$ **only when that is the chosen orientation** of a retained pair. Otherwise put nothing. This conservative convention discards redundant reversed data. The resulting raw matrix $Z_q^K$ has at most one nonzero in each row and column. Thus its operator norm is at most 16 regardless of correlations among the pixels. The union of these masks over $H$ covers each ordered within-sector entry once. Both facts also hold for the direct sum $Z_q$. Denote Hermitian part by ${\cal H}(A)=(A+A^\dagger)/2$.

## 3. Error bounds and a deterministic certificate

For a multiset $S=(q_1,\ldots,q_t)$ use

$$
 \widehat R=\frac{D}{nt}\sum_{q\in S}{\cal H}(Z_q),\quad
 b(S)=\max_{\chi\ne1}\left|t^{-1}\sum_{q\in S}\chi(q)\right|,\quad
 g=\max_{K,i}G^K_{ii}\le1 .
$$

Characters are those of $H$. Write $R_W=\bigoplus_K R_W^K$. A direct image may provide a certified upper bound on $g$. Otherwise use 1.

**Design error.** Conditional on the list and averaging over the phases and counts,

$$
 \left\|{\mathbb E}[\widehat R\mid S]-R_W\right\|
 \le g D b(S)/n .
 \tag{4}
$$

To see this, on $H$ take the convolution matrix $L_{xy}=D\,\#\{q=x-y\}/t$. The constant character has eigenvalue $D$, and all other eigenvalues have modulus at most $D b(S)$ by character orthogonality. Subtracting the all-ones matrix leaves norm at most $D b(S)$. Compress to the distinct $p_i$'s of a sector and take the Hermitian part. Its entrywise product with $G^K_W/n$ is exactly the error. For $G_{ij}=\langle v_i,v_j\rangle$, the product $G\circ A$ is $V^\dagger(A\otimes I)V$ with $Ve_i=e_i\otimes v_i$, hence norm at most $g\|A\|$. Take the maximum over sectors. This proves (4) even for a design chosen before specifying a state.

For uniform independent $q$'s, scalar bounded-variable concentration applied to real and imaginary parts gives

$$
 \Pr\{b(S)>b\}\le4(D-1)\exp(-t b^2/4).
 \tag{5}
$$

In detail, a mean-zero variable in $[-1,1]$ has exponential moment bounded by $\cosh s\le e^{s^2/2}$ by convexity and the power series. Apply the exponential Markov bound at threshold $b/\sqrt2$ and union bound. This proves existence with the advertised logarithmic size. One can check a proposed list by a Fourier transform before acquiring data. With an absolute systematic error at most $\eta$ in each retained demodulated mean, add $D\eta/n$ by the partial-permutation norm bound. This assumes an error on the recovered complex entries, including gain and phase uncertainties.

**Shot error.** For fresh independent uniform displacements, phases and shots, the estimate is unbiased without conditioning. Put $B=16D/n$, and let $\mu\le m/2$ be the maximum number of slots in one compressed sector. Then

$$
 \Pr\{\|\widehat R-R_W\|\ge e\}
 \le 2P\exp\!\left[-\frac{t e^2}{2(v+2Be/3)}\right],
 \qquad v=64g(D/n)^2\mu/D .
 \tag{6}
$$

For a predetermined list and independent shots, replace $\mu/D$ by 1 and bound deviations from the conditional mean, to which (4) must be added. Repetitions of the whole list preserve $b(S)$.

Here is the variance calculation. In a retained entry all four leg momenta are in $W$. Pointwise $X_p^2\le n_{a_{p,+}}+n_{a_{p,-}}$, and likewise in B. The expected product of these two count **sums** is

$$
 \frac{1}{16}\sum_{u\in(p,p+q)}\sum_{w\in(r,r-q)}
       \langle c_u^\dagger c_w^\dagger c_w c_u\rangle
 \le g/4,
$$

where pairs of labels are lists with multiplicity. Normal order as in (3) and sum signs to cancel cross terms. Thus each retained squared modulus has mean at most $64g$. Both $Z_q^\dagger Z_q$ and $Z_q Z_q^\dagger$ are diagonal. Each column or row is retained for at most $\mu$ distinct displacements. Use ${\cal H}(Z)^2\preceq (Z^\dagger Z+ZZ^\dagger)/2$ to get the stated $v$ for the scaled summand $T=(D/n){\cal H}(Z_q)$. Its norm is $\le B$, centered norm $\le2B$, and centered second moment ${\mathbb E}T^2-({\mathbb E}T)^2\preceq v I$. Apply the self-adjoint matrix Bernstein inequality to both signs of the centered sum ([Theorem 6.1, bounded case](https://arxiv.org/abs/1004.4389)). This concentration inequality is the substantive external probabilistic input. Entry independence is unnecessary. This refinement assumes ideal counts. For bounded scores with uncertain variance one can always use $v=B^2$ if the same norm bound holds and account separately for bias.

The bounds have large constants. For example, take $m=2000$ in one dimension, $D=4000$, $n=500$, $g\le1$, $e=0.1$, $\delta=0.05$. With the conservative $\mu=1000$, (6) gives a sufficient count of $3{,}757{,}810$ independent shots. The logarithmic statement is a scaling result. Neither this sufficient count nor the number of exact settings predicts a practical shot requirement. Very small condensate fractions or a large unoccupied momentum window can be expensive. A fixed target $u^\dagger R^K u$ can instead use the scalar bounded-variable estimate on $u^\dagger{\cal H}(Z_q^K)u\,D/n$, with tail $2\exp[-te^2/(2B^2)]$, independent of $P$. For this scalar bound with arbitrary mean, the log moment-generating function of a centered score has zero value and slope at zero. Its second derivative is a tilted variance at most $B^2$, since the original support lies in $[-B,B]$. Integrating twice gives the exponential-moment bound and optimizing gives half the displayed tail for a one-sided deviation. Choosing $u$ from the same data requires the uniform matrix guarantee or independent validation.

## 4. Exact obstruction with physical fermion states

A small graph degree alone does not prove the converse. A connected graph can determine unknown phases under a rank-one promise with nonvanishing amplitudes. We need two admissible many-body states, no promise of purity, and equality even if the reader uses every reversed pair. We construct a function equal to one on every tested transfer, with small individual Fourier coefficients. Reflection symmetrization will preserve this plateau on both orientations. Splitting a signed expansion into two positive ensembles then gives the obstruction.

### 4.1 Fixed-number states and the observable edges

Use an odd cube $W=[-L,L]^d$ and now use the **auxiliary** group $F=(\mathbb Z/(2L+1))^d$ of size $m$ only to build states. The physical gas still has ordinary momenta. Occupy no zero mode. Pick one representative $x$ of each pair $\{x,-x\}\ne\{0\}$ and let their set be $X$, of size $M=(m-1)/2$. For $n=\lfloor\nu M\rfloor$ and arbitrary unit phases $w_x$ define

$$
 |\Psi(w)\rangle=\binom Mn^{-1/2}\!
 \sum_{\substack{T\subset X\\|T|=n}}
 \left(\prod_{x\in T} w_x\right)
 \prod_{x\in T} b_x^\dagger |0\rangle,\quad b_x=c_{-x}c_x .
 \tag{7}
$$

The order of disjoint pair creators is immaterial. All configurations have physical total momentum zero. Every phase choice has the same occupation law. With $\rho=n/M$ and $c=n(M-n)/(M(M-1))$,

$$
 G^0_{xx}=\rho,\qquad G^0_{xy}=c\, w_x\bar w_y\quad (x\ne y).
 \tag{8}
$$

This follows by selecting $n-1$ common slots out of $M-2$. All other off-diagonal two-body entries vanish. Removing legs from different pairs leaves two unmatched partners that uniquely force the replacement. For a pair from distinct occupied slots the diagonal is $n(n-1)/(M(M-1))$. These statements also hold for phase mixtures with (8) averaged.

Let $Q$ contain zero and the reductions of every tested $q,-q$ modulo $2L+1$. A coincidence, normally ordered, changes each detected leg by $0$ or $\pm q$. A surviving off-diagonal transfer in (8) must therefore obey

$$
 x-y\in Q\quad\text{or}\quad x+y\in Q.
 \tag{9}
$$

This condition may include extra edges from modular reduction, which only makes the construction harder. The one-body matrix is diagonal in both states. Matching (8) on (9) suffices even for arbitrary output phases and weighting of the measured moments.

### 4.2 A short plateau with economical Fourier expansion

Assume $t\ge1$. For no displacements one may pad the list with zero. Let $B_j$ be the word ball of sums of at most $j$ signed tested generators, with $B_0=\{0\}$. Its size satisfies

$$
 |B_{8t}|\le2^t\binom{9t}{t}\le(18\,\mathrm e)^t<2^{6t}.
$$

Count the signs of $t$ integer coefficients and the absolute values with sum at most $8t$. The binomial bound follows from $(1+1/8)^{9t}8^t$ or $t!\ge(t/\mathrm e)^t$. There exists $j<8t$ with $|B_{j+1}|\le2|B_j|$, since otherwise growth would exceed $2^{8t}$. Write $A=B_j,\ B'=B_{j+1},\ h=|B'|$. Then $h\le\sqrt m$ for our stated range of $t$.

Define

$$
 f(s)=\frac1{|A|}\sum_{z\in A}{\bf1}_{B'}(z+s)
      =\sum_a d_a\cos_a(s),\qquad \cos_a(s)=\operatorname{Re}\chi_a(s).
$$

Here and below sum over **all** character indices, including both signs. Since both sets are centrally symmetric, their character sums are real and even. The coefficients are $d_a=(\sum_A\chi_a)(\sum_{B'}\chi_a)/(m|A|)$. By inclusion $A+Q\subset B'$, and by orthogonality and Cauchy–Schwarz,

$$
 f|_Q=1,\qquad \|d\|_\infty\le h/m,\qquad
 \|d\|_1\le\sqrt{|B'|/|A|}\le\sqrt2 .
 \tag{10}
$$

### 4.3 Handling reflection and constructing the two mixtures

On $X$ form the real symmetric kernel

$$
 U_{xy}= f(x-y)+f(x+y)-f(x-y)f(x+y).
 \tag{11}
$$

It is exactly one on (9). Simply adding the first two terms would double-count some edges. Write $C_a=(\cos_a(x))_{x\in X}$. The sum in (11) is $2\sum_a d_a C_a C_a^T$. The product is

$$
 \sum_{a,b} d_a d_b\, C_{a+b} C_{a-b}^T
 =\sum_{a,b} d_a d_b
   \bigl(z^+_{ab}(z^+_{ab})^T-z^-_{ab}(z^-_{ab})^T\bigr),
 \qquad z^\pm_{ab}=(C_{a+b}\pm C_{a-b})/2 .
 \tag{12}
$$

For the first equality with the product, multiply the complex Fourier series for $f(x+y)$ and $f(x-y)$. Exchanging $a,b$ cancels the sine in $y$, and simultaneous negation cancels the sine in $x$. Negating $b$ symmetrizes the outer products, giving the last equality.

Split the resulting signed sum for $U$ as $P_+-P_-$ by coefficient sign. Both are sums of $zz^T$ with nonnegative masses, $|z_x|\le1$, and **combined** mass bounded by
$2\|d\|_1+2\|d\|_1^2\le2\sqrt2+4<7$.
It is important that the positive side has no extensive eigenvalue. In fact

$$
 \|P_+\|\le (2+\sqrt2)h .
 \tag{13}
$$

To prove it, majorize by the sum of both sides. For real test vectors $v$, extending by zero from $X$ gives $\sum_a |v^T C_a|^2\le m\|v\|^2$ by Parseval. Thus the first sum contributes at most $2h\|v\|^2$. The two squares from $z^\pm$ add to half the sum of the squares from $C_{a+b},C_{a-b}$. At each resulting frequency the convolution of absolute weights is bounded by $\|d\|_\infty\|d\|_1$. This gives at most $\sqrt2 h\|v\|^2$ for the product, proving (13).

Use the following literal sampling instructions to define density operators as convex mixtures of (7).

* **Low occupation.** Take the atoms $z$ of $P_+$, each with its mass divided by 8.
* **High occupation.** Take the atoms of $P_-$ with the same division, plus the vector of all ones with probability $1/8$.
* In each mixture fill the remaining probability with the zero **mean vector**. Conditional on $z$, independently draw signs with $\Pr(w_x=+1)=(1+z_x)/2$. Even the zero vector gives normalized $2n$-particle states.

For $x\ne y$ the resulting uncentered sign moments are $(P_+)_{xy}/8$ and $((P_-)_{xy}+1)/8$. They coincide on (9) by (11). The diagonal is always one for the sign variables. Consequently all the promised data agree exactly. In the low state,

$$
 \lambda_1(G^0)\le \rho+c\|P_+\|/8 ,
$$

by dropping the subtracted positive diagonal of $cP_+/8$. Other sectors have norm at most one. In the high state, the all-ones component alone contributes at least $c M/8$ to the leading eigenvalue since $\rho\ge c$. Dividing by $n$ gives $(M-n)/(8(M-1))>(1-\nu)/8$. The low bound divided by $n$ vanishes as $O(m^{-1/2})$. This proves the converse in Theorem 1. Multiplying both ensembles by the same prescribed slot phases preserves all conclusions and allows the extensive component to carry a specified phase texture.

### 4.4 An explicit sparse finite design

For a reproducible scale test use a one-dimensional window $[-265998,265998]$, $D=1063993$, $n=132999$. This is an algebraic benchmark, with no mapping of the integer modes to a particular trap. Starting from $(x,y,z)=(1,0,0)$, for $j=0,\ldots,D-1$ retain $j$ if $z=0$, then update to $(3z,x+z,y)\bmod 1031$. Use centered representatives of the retained residues. The verifier counts exactly 1032 retained shifts and checks **every** nonzero residue appears exactly once as an ordered difference between two distinct retained shifts. Thus for each nontrivial character the squared magnitude of its sum over the list is $1032-1=1031$. No assumption about the recurrence or finite fields is needed.

On input (7) with all nonzero opposite slots at half filling, $g=1/2$. It suffices to know this upper bound, e.g. from the single-mode means, to use (4). The squared design error is bounded by

$$
 \frac{D^2\,1031}{4 n^2\,1032^2}
 =\frac{1132081104049}{73089917519616}<\frac1{64}.
$$

By (8) the true top two normalized occupations across all sectors are $a=66500/132999$ and $b=66499/35377335003$. Even allowing error once to bound the synthetic readout and again to infer from it, the lower bounds $a-2/8>1/4$ and $a-b-4/8>0$ certify a single isolated extensive-scale mode. This particular calculation uses exact means. It is a finite example of the sufficient criterion, separate from the asymptotic random construction.

## 5. Inferring size, orbital symmetry and bound-channel occupation

### 5.1 What falls outside the image

The full relative wavefunction is needed for interpreting the cutoff. In each $K$ sector write the true normalized matrix as

$$
 R^K=\begin{pmatrix} A&C\\ C^\dagger&E\end{pmatrix}
$$

on retained and omitted pairs. Suppose $\langle N_{\rm out}\rangle/n\le\tau$ is independently bounded for dimers outside $W$. In a fixed sector each omitted pair uses a distinct outside mode, so $\|E\|\le\operatorname{tr}E\le\tau$. For $K=0$ and inversion-symmetric $W$ both legs are outside and one can replace $\tau$ by $\tau/2$. Positivity gives $\|C\|\le\sqrt{a\tau}$ for $a\ge\|A\|$, by testing any two unit vectors, one on each block. A valid choice is $a=1$ or a smaller certified upper bound. For the zero extension of $A$,

$$
 \|R^K-(A\oplus0)\|\le T(a,\tau)
 =\frac{\tau+\sqrt{\tau^2+4a\tau}}{2}.
 \tag{14}
$$

Indeed the absolute quadratic form is bounded by that of the scalar matrix with rows $(0,\sqrt{a\tau})$ and $(\sqrt{a\tau},\tau)$ on the two component norms. Equality is possible for a scalar rank-one positive completion, even for a pure single pair. Charging only $\tau$ for the cutoff misses cross-window coherence. With translation invariance the maximum of these bounds controls the full direct sum, including unobserved $K$'s. Without an outside bound, report the compression and its variational lower bounds.

### 5.2 Post-selection of the leading orbital

Add applicable design, shot, calibration, cutoff and numerical errors to get a simultaneous operator bound $e_*$ for the desired matrix $R$ versus a zero-extended Hermitian estimate $\widehat R$. Use common units throughout. For one sector or the translation-invariant direct sum write $\hat a,\hat b$ for its two leading estimated eigenvalues, including any padding zeros. By the variational principle the corresponding true eigenvalues are within $e_*$. If $\hat g=\hat a-\hat b>2e_*$, a unique leading orbital is certified. For true and estimated leading unit vectors $u,\hat u$,

$$
 s=\sqrt{1-|\langle u,\hat u\rangle|^2}
 \ \le\ s_*=\frac{e_*}{\hat g-e_*}.
 \tag{15}
$$

Project the true eigenvector equation onto the complement of $\hat u$, where the largest estimated eigenvalue is at most $\hat b$, and invert at the true top eigenvalue $\ge\hat a-e_*$. The difference of the two rank-one projectors has eigenvalues $\pm s$ on their span. Thus **every** effect $0\le F\le I$ on the orbital has probability error at most $s_*$, including choices made after seeing the data. If the gap fails, template occupations remain valid with error $e_*$, but assigning a unique shape may be impossible.

### 5.3 Relative size and the angular question

For $K=0$ let the box volume be $V$ and now use physical wavevectors $k$ in the exponents. The isometry to odd relative-position waves is

$$
 ({\cal F}_- u)(r)=\frac1{\sqrt{2V}}
 \sum_{i}u_i\left(e^{i k_i\cdot r}-e^{-i k_i\cdot r}\right).
$$

Here $k_i$ corresponds to the first oriented leg. Set $F_R={\cal F}_-^\dagger{\bf1}_{|r|_{\rm per}\le R}{\cal F}_-$, using minimum-image distance. The resulting cumulative probability $C(R)=u^\dagger F_R u$ has a simultaneous band $\hat C(R)\pm s_*$ by (15). For example, $\hat C(R_1)+s_*<1/2$ and $\hat C(R_2)-s_*>1/2$ bracket the median pair separation between $R_1$ and $R_2$. This avoids amplifying small tail errors by the squared box size as in an rms radius. For comparison across densities one can take $R$ in units of the dimer spacing $\ell=(V/N)^{1/d}$.

A useful consistency check uses a symmetric momentum shell comprising $l$ opposite slots. If its orbital mass is at least $1-\xi$, then for a region of volume $v$

$$
 C_{\rm region}\le \min\{1,(\sqrt{2lv/V}+\sqrt{\xi})^2\}.
 \tag{16}
$$

The restricted odd transform has squared Hilbert–Schmidt norm at most $2lv/V$, by bounding the modulus of each basis function. Apply the triangle inequality to shell and complement. Also $\lambda_1(R^0)(1-\xi)\le l/n$ from (1) and the diagonal bound. Thus a very thin measured shell constrains both compactness and allowed occupation, without a gap model.

For angular tests on that shell, fix real orthonormal odd templates $X,Y$, for example orthonormalized samples of a common radial envelope times $k_x,k_y$. Use the actual pixel inner product, retaining any separate radial bins. The matrix

$$
 M_{\alpha\beta}=\alpha^\dagger R^0\beta,\quad \alpha,\beta\in\{X,Y\}
$$

has operator error at most $e_*$. With $u_\pm=(X\pm iY)/\sqrt2$, the helicity contrast is

$$
 u_+^\dagger R^0u_+ - u_-^\dagger R^0u_-=-2\,\operatorname{Im}M_{XY}
 \tag{17}
$$

with error at most $2e_*$. Real rotations use the two diagonal entries and $2\operatorname{Re}M_{XY}$. For an isolated leading orbital one can report its weight in each template, the missing orthogonal weight, and complex relative phases via projector contrasts, using (15). In particular $X+iY$ and $X-iY$ have identical pointwise intensities but opposite contrasts. Orthogonal higher odd harmonics, out-of-plane components and distorted radial profiles must be included or left as residual weight. No symmetry of the interaction alone identifies the result. These statements concern the condensed **pair wavefunction**. To infer the angular dependence of an excitation gap one also needs dynamical information or a justified relation between the gap and the pair orbital.

### 5.4 A tetramer-channel test and the Pauli scale

Assume independent spectroscopy and a calibrated two-body model supply a normalized bound orbital $\phi$ in this dressed channel on the side with a bound state. A dissociation intensity lacks the relative phases needed for this test. Define

$$
 f_\phi=\langle B_\phi^\dagger B_\phi\rangle/n=\phi^\dagger R^0\phi .
$$

The empirical Rayleigh quotient has error at most $e_*$ even without a spectral gap. If calibration supplies $\hat\phi$ with projector distance $\sqrt{1-|\langle\phi,\hat\phi\rangle|^2}\le s_\phi$, add at most $s_\phi$ since $0\le R^0\le I$. In particular the certificate tests coherent occupation of the actual bound channel available at that setting. A different internal channel, unknown closed-channel weight, or a ramp that changes the gas requires an explicit readout model.

Two elementary facts explain the interpretation and limits of $f_\phi$. Write $w_i=|\phi_i|^2$, $w_*=\sup_i w_i$. The canonical anticommutation relations (CAR) give

$$
 [B_\phi,B_\phi^\dagger]=I-\sum_i w_i(n_{p_i}+n_{r_i}),
 \tag{18}
$$

where $p_i,r_i$ are the momenta of slot $i$. On the $2n$-particle space the deviation from the ideal boson commutator is bounded by $2nw_*$. A small value is a sufficient kinematic dilution check. It is not a binding or stability condition.

For a benchmark of $n$ identical projected composites $|\Phi_n\rangle\propto(B_\phi^\dagger)^n|0\rangle$, assume the norm is nonzero. With $e_j(w)=\sum_{|S|=j}\prod_{i\in S}w_i$, the norm before normalization is $n!\sqrt{e_n(w)}$. Project $B_\phi|\Phi_n\rangle$ on $|\Phi_{n-1}\rangle$ to obtain

$$
 1\ge f_\phi\ge n\,e_n(w)/e_{n-1}(w)
 \ge 1-(n-1)w_* .
 \tag{19}
$$

The last ratio is the mean unused probability mass $1-\sum_{i\in S}w_i$ under the product weights on $(n-1)$-subsets. This reference state calculation makes no assumption about how a gas is prepared. For arbitrary preparations the **measured** $f_\phi$ itself has a useful implication. From (1), the second eigenvalue in the zero sector is at most $1-f_\phi$. If $f_\phi>1/2$, the leading orbital obeys

$$
 |\langle u,\phi\rangle|^2 \ge f_\phi .
 \tag{20}
$$

Indeed let $p=|\langle u,\phi\rangle|^2$ and $\lambda=\lambda_1(R^0)\ge f_\phi$. Then $f_\phi\le\lambda p+(1-\lambda)(1-p)$ by the trace bound. The right side is at most $1/2$ if $p\le1/2$, and at most $p$ otherwise. This turns a high-fidelity scalar channel measurement into a shape certificate without fitting a rank-one matrix.

**Lower-cost measurement of a fixed bound channel.** For a unit template supported on $s$ slots, set $L_\phi=(\sum_i|\phi_i|)^2\le s$. With selective splitters, sample $(i,j)$ with probability $|\phi_i\phi_j|/L_\phi$. For $i=j$ take the direct double count as score $Z$. Otherwise mix each leg of slot $i$ with the corresponding leg of slot $j$ on two disjoint balanced splitters with phases as in §2, without the initial four-way split. The product of count differences times $e^{-i(\alpha+\beta)}$ now gives $|Z|\le1$ and conditional mean $\langle b_i^\dagger b_j\rangle$. Thus

$$
 \frac{L_\phi}{n}\operatorname{Re}\left[\frac{\phi_i\bar\phi_j}{|\phi_i\phi_j|} Z\right]
$$

is unbiased for $f_\phi$ by direct summation. With $s/n\le2$, error $0.1$ and failure probability $0.05$, the scalar bound of §3 gives 2952 shots. This example targets one predeclared orbital and assumes mode-selective mixing. It has different control requirements and a narrower inference goal than (6).

A **tetramer condensate fraction among bound molecules** needs more information. For example, suppose a calibrated isometry $U$ into a space resolving asymptotic tetramers, annihilator $t_0$, and independently bounded transfer error satisfy

$$
 \|(t_0 U-U B_\phi)\rho_{\rm gas}^{1/2}\|_{\rm HS}\le\gamma\sqrt n .
$$

Here $U$ is defined on both number sectors, with spectator modes retained. The triangle inequality gives

$$
 (\sqrt{f_\phi}-\gamma)_+^2
 \le\langle U^\dagger t_0^\dagger t_0 U\rangle/n
 \le(\sqrt{f_\phi}+\gamma)^2 .
$$

Divide by the measured total tetramer number in the same units to bracket a zero-mode fraction. A two-body association probability alone does not establish this many-body error bound. A destructive ramp could create the apparent condensate. A direct independent tetramer coherence and number measurement would bypass this particular transfer assumption.

## 6. Vanishing average handedness can hide angular order

A gas with no preferred sign from shot to shot presents a distinct problem. We give an exact ambiguity and a way to measure a resolving observable. This section uses four-dimer coincidences and thus goes beyond the information model of Theorem 1.

**Theorem 2.** There are two fixed-number ensembles with identical reduced density matrices through order three, identical direct momentum counting laws, and zero helicity contrast. Their squared normalized helicities differ by a nonvanishing amount in the thermodynamic limit. For the two-lobe model below, that difference can be read by a bounded single-preparation statistic at fixed filling, assuming selected mode splitters.

**Construction.** Use (7) with $M=2r$ slots, $r\ge2,\ 2\le n\le 2r-2$, divided into two disjoint sets $\mathcal X,\mathcal Y$ of size $r$. Take $X,Y$ to be the normalized constant vectors on the respective sets, extended by odd parity to their opposite momenta. For example, these model two orthogonal pairs of lobes on a shell with a quarter-turn interchanging them up to orientation sign. They are discrete templates, with no claim that their full continuum angular expansion is purely $l=1$. Set $w=1$ on $\mathcal X$ and $w=z$ on $\mathcal Y$. Mix $z=\pm1$ equally in ensemble R and $z=\pm i$ equally in ensemble C. The first mixes two real orientations and the second mixes the two handed orbitals. By (8) all cross terms between the sets average to zero, all within-set terms coincide, and **all** other pair data agree. In each pure component the leading orbital is $(X+zY)/\sqrt2$.

Put

$$
 A=B_X^\dagger B_Y,\quad J=-i(A-A^\dagger),\qquad
 p_4=\binom{2r-4}{n-2}\Big/\binom{2r}{n}.
$$

The operator $J$ is the difference between the pair occupations in $u_\pm$, so $\|J\|\le n$ on this number sector by (1). Then

$$
 \begin{split}
 \operatorname{Re}\langle A^2\rangle_{\mathrm R,\mathrm C}/n^2
    &=\ \pm (r-1)^2 p_4/n^2\quad\text{respectively},\\
 \langle J^2\rangle_{\mathrm R}/n^2
    &=\frac{2r-n}{n(2r-1)},\\
 (\langle J^2\rangle_{\mathrm C}-\langle J^2\rangle_{\mathrm R})/n^2
    &=4(r-1)^2 p_4/n^2 .
 \end{split}
 \tag{21}
$$

**Proof.** In $A^2$ both target and both source slots must be distinct by Pauli exclusion. There are $r^2(r-1)^2$ ordered choices with coefficient $1/r^2$. Each moves two pairs with expectation $z^2p_4$. The two terms $AA^\dagger,A^\dagger A$ have zero net transfer between the two sets, hence their expectations are independent of $z$. This proves the difference formula. For the real orientations, consider an output configuration with $l$ occupied $\mathcal X$ slots and $v=n-l$ occupied $\mathcal Y$ slots. The two incoming sums have multiplicities $l(r-v)$ and $v(r-l)$, with amplitude ratios $z,\bar z$ relative to the configuration. For real $z$, after division by $r$ the squared difference is $(2l-n)^2$. Under uniform subsets this has mean $n(2r-n)/(2r-1)$, by summing the single- and double-slot probabilities in §4.1. This yields the middle equation. $\square$

As $n/(2r)\to\nu\in(0,1)$ the real second moment in (21) vanishes and the chiral one tends to $(1-\nu)^2$. Already for $r=n=3$ they are $1/5$ and $17/45$ while all $66^2$ complex pair matrix entries coincide. In fact **all three-body entries agree as well**. For any occupation configuration $T$ in (7), the phase of its amplitude is $z^{|T\cap\mathcal Y|}$. Two configurations connected by a monomial with at most three annihilations and three creations can exchange at most one whole slot, since a change of two slots on each side requires removing four fermions. The exponent difference is therefore $0$ or $\pm1$, and the phase average is identical in R and C. This proves equality even after arbitrary one-particle basis changes for all count moments up to order three. Equation (21) proves order four is minimal in this class for these ensembles.

**Measurement.** To distinguish these two ensembles it suffices to estimate $\operatorname{Re}\langle A^2\rangle/n^2$. Choose two ordered distinct slots $i,k$ uniformly in $\mathcal X$ and two $j,l$ similarly in $\mathcal Y$. Mix the first and second legs of $i$ with their counterparts in $j$, and those of $k$ with those of $l$, on four disjoint balanced splitters with independent phases $\theta_a$. For a target leg $p$ and source $p'$ use outputs $(c_p\pm e^{i\theta_a}c_{p'})/\sqrt2$ and record the count difference $D_a$. With the same fourth-root phases as (3), the statistic

$$
 \frac{(r-1)^2}{n^2}\operatorname{Re}\!\left[e^{-i\sum_a\theta_a}
                 \prod_{a=1}^4 D_a\right]
 \tag{22}
$$

is unbiased for this normalized observable for **any** input. The filter picks the four directed bilinears. Normal ordering puts the four creations first and the annihilations in reverse order, giving $b_i^\dagger b_k^\dagger b_l b_j$. The paths here are already disjoint, with no initial four-way splitting and hence no factor 16. Sampling the distinct tuples supplies the prefactor. Its absolute value bounds the statistic. Thus the scalar estimate of §3 applies with $B=(r-1)^2/n^2$, with no volume penalty at fixed filling. Selective splitters are an additional control requirement.

For a concrete discrimination bound, suppose one of the two ensembles in Theorem 2 is promised and $n=r$. Divide (22) by its prefactor. The result lies in $[-1,1]$ with mean $\pm p_4$, where

$$
 p_4=\frac{r(r-1)}{4(2r-1)(2r-3)}>1/16 .
$$

Classifying by the sign of the sample mean has error at most $\exp(-t/512)$ under either hypothesis by the one-sided scalar concentration bound. **1,534 independent shots suffice for error below 5 percent** at every such size under ideal readout. This binary promise is essential to the classification claim.

### Exact estimator for overlapping angular templates

The fluctuation test also works for general orthonormal templates on $M$ slots, including overlapping $p_x,p_y$ samples. Define

$$
 H=u_+u_+^\dagger-u_-u_-^\dagger,\qquad L=\sum_{ij}|H_{ij}|.
$$

Then $J=\sum_{ij}H_{ij}b_i^\dagger b_j$ and $L\le\sqrt2 M$ by the Frobenius norm. Independently draw $(i,j)$ and $(k,l)$ with probabilities $|H_{ij}|/L$ and $|H_{kl}|/L$. For the ordered product $b_i^\dagger b_j b_k^\dagger b_l$ produce a complex score $Z$ as follows.

1. Commute distinct slots together, retaining the order within each slot. Adjacent equal creators or equal annihilators on a slot give zero. Use $b^\dagger b^\dagger=b b=0$, $b^\dagger b b^\dagger=b^\dagger$, $b b^\dagger b=b$.
2. Each remaining $b^\dagger b$ is a direct both-filled projector and $b b^\dagger$ a both-empty projector. Count them directly. Unpaired single occupations fail both projectors.
3. Match the remaining lone pair creations to the remaining lone annihilations arbitrarily. Use the disjoint splitter filter of (22) on these legs, with the complex phase factor retained and no prefactor. Multiply by the direct projector outcomes and take an empty product as one.

Each step follows from the two-mode CAR or the phase projection in (22). No leg is measured twice. Thus $|Z|\le1$ and its conditional mean is the desired ordered product expectation, **including** terms with repeated indices. The single-shot real statistic

$$
 \frac{L^2}{n^2}
 \operatorname{Re}\left[\frac{H_{ij}H_{kl}}{|H_{ij}H_{kl}|}Z\right]
 \tag{23}
$$

has mean $\langle J^2\rangle/n^2$ and absolute bound $2M^2/n^2$. This uses at most four detected dimers per coincidence. The scalar tail bound of §3 applies to preselected templates or independent validation data.

A nonzero limiting value proves macroscopic fluctuations or a nonzero macroscopic mean. For instance if this value at finite $n$ is at least $d_0$, the spectral probability of $|J|/n>x$ is at least $(d_0-x^2)/(1-x^2)$ for $x^2<d_0,\ 0\le x<1$. An arbitrary state with such a signal need not be a classical domain mixture or a topological superfluid.

## 7. How this would test a sweep

1. **Calibrate the coordinate independently.** At each field setting determine the two-body threshold and, where present, the binding energy and bound-state orbital in the same internal channel. Use signed detuning to label both sides, since positive binding energy alone does not label the unbound side. A [spectroscopy result in a different dressing configuration](https://arxiv.org/abs/2509.23634) cannot supply an unqualified transfer calibration. [Two-body dissociation dynamics](https://arxiv.org/abs/2405.13645) also motivate testing for readout distortion.
2. **Measure the state before projection.** Use the same species and controlled density, temperature and preparation history at several sizes. Check translation invariance or restrict the inference to measured sectors. Register the microwave axes and a common mode basis. Record loss, equilibration, the outside population, and an independent measure of superfluid response. Repeat on both sweep directions. The matrix estimator does not assume equilibrium.
3. **Compare sides.** On the unbound side, seek a size-stable positive normalized pair eigenvalue, shell concentration, spatially overlapping pairs, angular contrasts and superfluid response. On the bound side, seek persistent pair order in the bound orbital, a median separation below the spacing if a compact regime is claimed, and calibrated tetramer condensation. Near threshold a weakly bound state can be large. No universal numerical separation threshold is assumed. For example, if the upper band for $C(\ell)$ lies below $1/2$ at one setting and its lower band exceeds $1/2$ at another, the ordering of their median sizes in spacing units is certified. Changes of shape alone do not prove a thermodynamic phase transition.
4. **Track connectivity.** Allocate failure probability across settings and sizes by a union bound. In a common basis, let $d_{ij}=\sqrt{1-|\langle u_i,u_j\rangle|^2}$ for isolated orbitals. The estimated distance has error at most $s_{*,i}+s_{*,j}$ by the projector norm triangle inequality. If an independent operator Lipschitz bound $L_R$ for $R$ in detuning is justified, covering the path by sampled points within distance $h$ permits replacing $e_*$ by $e_*+L_Rh$ in §5.2. Uniform positive lower bounds on occupation and gap would then certify continuous isolated pair order on that path, by (15) applied locally. Without such control only the sampled points are certified. Even continuity of this orbital would not exclude gap closings in the excitation spectrum.

These tests can fail separately. A persistent signal confined to a nonzero $K$, disappearance of the leading occupation, or an unresolved pair of leading modes changes the physical interpretation. A local channel fit should not override the sector spectrum.

## 8. Prior work, dependencies and remaining gaps

The starting ideas of [two-particle phase interferometry](https://arxiv.org/abs/1001.4358), [Ramsey–Bragg pair measurements](https://arxiv.org/abs/2312.13960), and [pair-condensate eigenvalues across a crossover](https://arxiv.org/abs/cond-mat/0507483) predate this work. So do [fermionic reduced-state estimation](https://arxiv.org/abs/2010.16094), [universal positive-matrix sparsification](https://arxiv.org/abs/2305.05826) and [small-bias group sampling](https://arxiv.org/abs/1304.5010). The Schur-product and Fourier estimates were proved here for clarity. Standard finite-dimensional spectral and fermionic algebra and the matrix concentration theorem in §3 are used. We make no priority claim for the composite-product formulas.

The proposed contributions are the displacement-restricted simultaneous recovery theorem, its matching **physical-state** obstruction including reflected edges, and the exact fixed-number angular ambiguity through third order with a resolving fourth-order count measurement. A graph spectral lower bound by itself would only constrain a class of linear reconstructions. The two mixtures in §4 obstruct any processing of the specified means. These are proposed research results subject to independent review.

No experiment, fitted NaK Hamiltonian, attainable coherence time, many-body stability window or pairing transition temperature is supplied. In particular a [correlated quasi-two-dimensional phase calculation](https://arxiv.org/abs/2609.07744) does not by itself put the relevant field-linked bound branch in a stable superfluid. The readout assumes resolved momentum modes, independently controllable phases, the stated splitting operations and a single active dressed species. Traps, unresolved spin channels, collisional evolution after release and significant losses require additional analysis. The existence of both many-body regimes in the same gas, the nature of the intervening path and its actual angular order remain open.

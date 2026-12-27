# When discarded labels suffice to turn EFI pairs into classical one-way puzzles

**Partial result for [PC-90551](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90551).** I prove two sufficient conditions in the plain model. Theorem 1 allows arbitrary output rank when both generators admit private labels that are well localized by measurements and the corresponding conditional states have small spectral tails. Theorem 3 needs labels on just one side when the other state is sufficiently diffuse. In particular, an expanding single-copy pseudorandom state generator with superlogarithmic expansion suffices if an efficient measurement places its key in a polynomial-size list with inverse-polynomial probability. The list can be computationally unbounded. I do not prove that every EFI pair admits either representation.

## 1. Statement

Use the security convention of the question. Write $`D(A,B)=\|A-B\|_1/2`$ for trace distance and $\mathrm{TV}$ for classical total variation. An EFI pair has uniform polynomial-time quantum generators for $`\rho_0,\rho_1`$, distance at least $d=1/\mathrm{poly}(n)$, and negligible absolute acceptance gap for each nonuniform polynomial-size quantum circuit family with polynomial-qubit advice independent of the experiment. Suppress $n$ in formulas. Take $`0<d\le1`$, decreasing it to a computable inverse polynomial if necessary.

We use the standard circuit conventions of the problem, with computable gates and efficient synthesis of elementary rotations and inverses to the precisions used below. Ideal fair coins and elementary gates can be compiled to negligible total error. One may analyze the sampler with these ideal operations, since a negligible change of its joint law changes both target probabilities negligibly, even for a fixed unbounded predicate. The verifier simulates that specified ideal law to finite precision, even in the presence of ties. All polynomial bounds and inverse-polynomial tolerances needed by the algorithms are fixed efficiently computable functions, for instance integer polynomials and their reciprocals. An existential lower bound can be decreased to such a bound and an upper bound increased. Logarithms without subscripts are natural.

**Theorem 1.** Suppose for each $b$ a uniform QPT procedure produces a classical label $Z$ and a quantum register $Q$ with law

```math
 \sum_z w_{bz}|z\rangle\langle z|\otimes\sigma_{bz},
 \qquad \sum_z w_{bz}\sigma_{bz}=\rho_b .
```

The label is private. It may, for example, be obtained by measuring discarded wires. A uniform QPT measurement on $Q$, allowed to depend on $b$ but given no label, produces $I$. Let $r,L\ge1$ be polynomials and put

```math
 h=d^2/1024,\qquad \nu=(h/16)^2 .
```

Assume for each $b$, eventually,

1. In decreasing eigenvalue order, $`\sum_z w_{bz}\sum_{j>r}\lambda_j(\sigma_{bz})\le h/4`$.
2. There are sets $\mathcal L_b(i)$ of at most $L$ labels with $`\Pr[Z\notin\mathcal L_b(I)]\le\nu`$.

Then there is a uniform QPT sampler of polynomial-length classical $(X,K)$ and a single total, deterministic, advice-free classical verifier $V$ such that

```math
 \Pr[V(1^n,X,K)=0]\le\mathrm{negl}(n),\qquad
 \Pr[V(1^n,X,A_n(X))=1]\le\mathrm{negl}_A(n)
```

for every family in the same adversary class with classical output. The probabilities include all coins and measurements. Each negligible bound eventually falls below every inverse polynomial. The sampler and verifier are given in Sections 3 and 7. The parameter stays $n$.

In particular, for efficient purifications $`\sum_{i,z} a^b_{iz}|i\rangle|z\rangle`$, it suffices that in efficiently accessible local bases all but $\nu$ of the **squared mass** lies on at most $L$ entries per row. Here $r=1$, the selected positions can be unknown, and the columns can be dense. The number of rows and the rank of the output can be exponential. The theorem also applies with a coarse classical label and mixed residual states. For classical-output EFI one can copy the output as the label. These are sufficient conditions, with no assertion that the numerical tolerances are optimal.

**Why the conditions help.** The proof extracts one efficiently sampled classical bit prediction problem. If it were easy to reproduce its conditional probabilities, three operations would be possible coherently. One could identify likely labels without enumerating the label space, encode the states attached to them including their phases, and compute a replacement weight distribution close in total variation, with stable evaluation even at exponentially small weights. A regularized matrix inverse combines these operations into a measurement on the original EFI challenge. The regularization acts on the *individual label weights*. A single inverse-polynomial cutoff on the eigenvalues of the output itself would discard the entire signal of many high-rank pairs.

**Route through the proof.** Section 2 gives the matrix argument. Sections 3–6 derive a hard classical conditional bit sampler. Section 7 converts it into an ordinary puzzle by hashing and comparing the sampled bits in the security proof. No oracle is used in either algorithm.

## 2. A measurement from weighted sums of positive operators

Let $A$ have columns $a_j$, $W=\mathrm{diag}(w_j)\ge0$, and $S=\mathrm{diag}(s_j)$ with signs $s_j=\pm1$. The index may include a multiplicity. Suppose, for $`\Delta=\rho_0-\rho_1`$,

```math
 \|AWSA^\dagger-\Delta\|_1\le 2h,\quad
 \mathrm{Tr}(AWA^\dagger)\le 2+2h,\quad
 \mathrm{Tr}W\le 2R
 \tag{1}
```

for polynomial $R\ge1$. Set $\eta=h^2/(64R)$. Define for $`t>0`$

```math
 M_t=A\frac{W}{t+\eta W}A^\dagger,\quad
 N_t=AS\frac{tW}{(t+\eta W)^2}A^\dagger,\quad
 J_t=(1+M_t)^{-1}N_t(1+M_t)^{-1}.
 \tag{2}
```

Identity matrices are implicit in scalar shifts. All scalar coefficient magnitudes in the two sums are at most $1/\eta$. Assume all dimensions are at most exponential in a polynomial.

**Lemma 2.** For some $t$ with polynomial-length binary description,
$\mathrm{Tr}(\Delta J_t)\ge 1/\mathrm{poly}(n)$. The choice can depend on $n$.

*Proof.* Extend the space by one coordinate per column and put

```math
 B=\binom{A}{\sqrt\eta\,1}\sqrt W,\quad G=BB^\dagger,\quad E=BSB^\dagger .
```

Let $P$ select the original space. Then $-G\le E\le G$, $\mathrm{Tr}G\le3$, and

```math
 \|E-P^\dagger\Delta P\|_1
 \le 2h+2\sqrt{(2+2h)2R\eta}+2R\eta\le3h .
 \tag{3}
```

For the off-diagonal blocks use $`\|UV^\dagger\|_1\le\|U\|_F\|V\|_F`$, by trace duality and Cauchy–Schwarz. In particular $`\|E\|_1\ge d`$.

Consider $H_t=t(G+t)^{-1}E(G+t)^{-1}$. Its compression $PH_tP^\dagger$ equals $J_t$. Indeed solve $(G+t)Y=B$ by eliminating the bottom block, giving

```math
 PY=(1+M_t)^{-1}A\frac{\sqrt W}{t+\eta W}.
```

This elimination is valid also at zero weights. Moreover $\pm H_t\le tG/(G+t)^2$, whose norm is at most $1/4$ and whose integral against $dt/t$ is the support projector of $G$. The integral of $H_t$ on any interval is thus a contraction.

In an eigenbasis of $G$ with eigenvalues $g_i$, $E$ vanishes on its kernel. On the positive support,

```math
 \int_0^\infty\mathrm{Tr}(E H_t)\frac{dt}{t}
 =\sum_{ij}|E_{ij}|^2\int_0^\infty\frac{dt}{(g_i+t)(g_j+t)}
 \ \ge\sum_{ij}\frac{2|E_{ij}|^2}{g_i+g_j}
 \ \ge\frac{\|E\|_1^2}{\mathrm{Tr}G}.
 \tag{4}
```

The first inequality uses the arithmetic mean bound on the product. The second applies weighted Cauchy–Schwarz to $\mathrm{Tr}(\mathrm{sign}(E)E)$, since the row and column squared norms of the sign matrix are at most one.

For $`D_*`$ the extended dimension, use $`a=2^{-n-\lceil\log_2 D_*\rceil}`$ and $c=2^n$. The two omitted tails in (4) sum to at most $`D_*a+9/c`$. Integrate the positive majorant and apply the following trace inequality. If $-G\le E\le G$ and $-T\le H\le T$, then $|\mathrm{Tr}(EH)|\le\mathrm{Tr}(GT)$, by expanding the traces of $(G\pm E)(T\mp H)$ and the same-sign products. For the lower tail take $T=a/(G+a)$ on the support, for the upper take $T=G/(G+c)$.

By (3) and the contraction bound, the integral of $\mathrm{Tr}(\Delta J_t)$ on $[a,c]$ with measure $dt/t$ is at least $d^2/4$ eventually. The logarithmic interval has polynomial length. A positive inverse-polynomial value therefore occurs. To round $t$, differentiate with respect to $\log t$. The derivative of $H_t$ is $`H_t-t(G+t)^{-1}H_t-H_t t(G+t)^{-1}`$, of norm at most $3/4$. Polynomially many bits of mantissa suffice. This proves the lemma. $\square$

The auxiliary coordinates are useful even for dependent columns. They bound the coefficients in (2) while changing the signed operator by only a small trace norm.

## 3. The uniform classical bit sampler

For a joint classical sampler $(Y,U)$, $`U\in\{0,1\}`$, write $`p(y)=\Pr[U=1\mid Y=y]`$, with arbitrary values at null inputs. Error for a circuit outputting one bit with probability $q(y)$ means

```math
 \mathbb E_Y|p(Y)-q(Y)|=\mathrm{TV}((Y,U),(Y,\mathrm{Bernoulli}(q(Y)))) .
```

The distribution on the right uses the same marginal of $Y$. We will specify a single sampler and $\alpha\ge1/\mathrm{poly}(n)$ such that every allowed circuit family has error at least $\alpha$ eventually.

Implement the measurement of Theorem 1 by an isometry $V_b$ followed by reading a register. Retain the workspace and refine the outcome to the entire computational basis string $i$ of the isometric output. The same lists still work by ignoring the extra bits. Write $`\omega_z=V_b\sigma_{bz}V_b^\dagger`$, suppressing $b$ locally. Pad lengths with zeroes. Let $m\ge1$ be an efficiently known polynomial upper bound on all label and basis lengths.

Choose $b$ fairly and one of eight tags uniformly. Include $b$, the tag, and all the stated public data in $Y$. For a prefix task of length $l\le m$, choose a position uniformly from a power-of-two range between $m$ and $2m$, reveal the position and preceding bits, and use the selected bit as $U$. Out-of-range positions and unused tags give fixed data and bit zero. Use unambiguous fixed-length encodings.

* Tag 1 uses a prefix of $Z$, sampled from the ensemble.
* Tag 2 measures the isometric output, reveals $i$, and uses a prefix of $Z$.
* Tag 3 reveals $z$ and a random seed $s$ described below. Apply $F_s$ to the isometric output and use a prefix of the measured string.
* Tags 4–6 reveal $z,s$ and an ordered pair $u,v$. They give conditional statistics of the $X,Y,Z$ Pauli measurements of a single qubit respectively. Here $Y$ as a Pauli matrix is distinct from the public string. The bit is one on eigenvalue $+1$.

For a register of dimension $D=2^l$, take $`F_s=H^{\otimes l}\mathrm{diag}((-1)^{f_s(x)})`$ with independent uniform binary coefficients of multilinear monomials of degree at most three in $f_s$. The signs are four-wise independent. On any at most four distinct inputs one can isolate each input by multiplying at most three affine bit tests, one separating it from each other input. Thus evaluation on them has full binary rank. This family has polynomial-size circuits.

Write $`\tau=F_s\omega_z F_s^\dagger`$, $`d_u=\tau_{uu}`$. To implement the pair tags choose a uniform shift $a$, append a control in $|+\rangle$, XOR the shift into the state on control one, measure the state register as $u$, and set $v=u\oplus a$. The law of the pair and the residual control density are

```math
 \pi_{uv}=\frac{d_u+d_v}{2D},\qquad
 \frac1{d_u+d_v}
 \begin{pmatrix}d_u&\tau_{uv}\\\tau_{vu}&d_v\end{pmatrix}.
 \tag{5}
```

The conditional state is required only when the pair has positive probability. This includes $u=v$ when $`d_u>0`$. The phases of different labels need never be aligned. All six tasks use a fresh run of the joint generator, without postselecting on any specified value.

Let $q$ achieve error below $\alpha$ at a length. Each individual task, fixing also the bit position where appropriate, has mean absolute error at most $e=32m\alpha$ under its true input distribution. We give the remaining parameters here to make the quantifiers explicit. Choose

```math
 \theta=h/(4r),\quad R=\lceil\theta^{-2}\rceil,\quad
 \beta=\nu/L,\quad B_0\ge 2^{18}/(h\theta)^2
```

with $B_0$ the next power of two. Choose $\alpha$ an inverse power of two small enough that

```math
 2me\le h\theta/16,\quad me\le\nu,\quad
 2\sqrt{2me}+\sqrt{32/B_0+256B_0^4 e}\le h\theta/16 .
 \tag{6}
```

For example halve until these hold with the two terms of the last sum each at most $h\theta/32$. This stops at inverse-polynomial size and can use squared rational comparisons. The constants do not depend on the adversary.

## 4. Reconstructing operators from the six tasks

In this section $q$ is the exact acceptance probability function of the putative circuit. Section 5 implements the resulting formulas to inverse-polynomial precision.

**Prefix rule.** Use predicted next-bit probabilities sequentially. The total variation error of the resulting law is at most the sum of mean absolute errors on true prefixes. To see this, replace the last transition first and continue backwards. The prefix reaching each replacement is genuine, and subsequent stochastic maps do not increase the error. This argument also holds averaged over public data.

For tag 1 clip each prediction into $[e,1-e]$ before multiplying, obtaining a normalized law $\widehat w_z$ with $\mathrm{TV}(w,\widehat w)\le2me$. Clipping ensures relative stability of prefix products. For tag 2 denote the generated conditional law by $l_i(z)$. If $p_i(z)$ is the true law of $Z$ given $i$, then

```math
 \mathbb E_i\mathrm{TV}(l_i,p_i)\le me,\qquad
 \Pr[l_I(Z)<\beta]\le\nu+L\beta+me\le3\nu.
 \tag{7}
```

Indeed inside the list the mass under $l_i$ of that event is at most $L\beta$. Define diagonal matrices $D_z$ on the isometric output by

```math
 D_z(i)=\min(1,\sqrt{l_i(z)/\beta}),\qquad
 \sum_z D_z^2\le \beta^{-1}1 .
 \tag{8}
```

In average trace norm,

```math
 \sum_z w_z\|\omega_z-D_z\omega_z D_z\|_1\le 2\sqrt{3\nu}.
 \tag{9}
```

For a density $\omega$ and positive contraction $D$, expand the difference as $(1-D)\omega+D\omega(1-D)$. Factoring through $\sqrt\omega$ bounds its trace norm by $2\sqrt{\mathrm{Tr}((1-D)^2\omega)}$. Apply Cauchy–Schwarz and (7).

**Reconstructing low-rank density matrices.** Tag 3 yields a law $\widehat d$ with mean TV error at most $me$. By (5), the true tag 6 probability is $`p_Z=d_u/(d_u+d_v)`$, and the other two probabilities satisfy

```math
 (2p_X-1)-\mathrm i(2p_Y-1)=2\tau_{uv}/(d_u+d_v).
```

Let $`c_{uv}=\tau_{uv}/\sqrt{d_ud_v}`$ where defined, zero otherwise. Positivity gives $|c_{uv}|\le1$. Compute

```math
 c'_{uv}=\mathrm{clip}_{\{|x|\le1\}}
 \frac{(2q_X-1)-\mathrm i(2q_Y-1)}
 {2\sqrt{\max(q_Z(1-q_Z),1/(4B_0^2))}},
 \quad
 \widehat c_{uv}=(c'_{uv}+\overline{c'_{vu}})/2,
 \quad T_{uv}=\sqrt{\widehat d_u\widehat d_v}\,\widehat c_{uv}.
 \tag{10}
```

Clipping is radial projection onto the closed complex unit disk. The Hermitian $T$ always has Frobenius norm at most one, even on bad labels and seeds.

We claim

```math
 \mathbb E_{z,s}\|T-\tau\|_F
 \le 2\sqrt{2me}+\sqrt{32/B_0+256B_0^4 e}.
 \tag{11}
```

First, $`\mathbb E_s\sum_u d_u^2\le3/D`$. For a pure state with unit vector entries $a_j$, each squared probability has expectation $`D^{-2}\mathbb E|\sum_j\epsilon_j a_j|^4\le3/D^2`$ by the three pairings of four independent-sign positions. The same holds with the fixed Hadamard signs included, and convexity proves it for a mixture. Thus the mean $d$-mass outside $`[1/(B_0D),B_0/D]`$ is at most $4/B_0$, using counting at the low end and the second moment at the high end. For two independent $d$ draws the bad mass is at most $8/B_0$, costing at most $32/B_0$ in squared phase-factor error.

On good pairs $`p_Z(1-p_Z)\ge1/(4B_0^2)`$ and $`d_ud_v\le B_0\pi_{uv}`$. Substitution of the true probabilities in (10) gives $c_{uv}$. The unclipped quotient with its denominator floor is Lipschitz with constant at most $16B_0^3$ in the sum of the three absolute errors, by differentiating the inverse square root above the floor. Projection onto the disk does not increase distances. Squaring costs at most twice the absolute difference since both values lie in the disk. Averaging under the pair law and then over $z,s$ costs at most $96B_0^4e$. Symmetrization preserves this bound by convexity and exchange symmetry. Finally replacing the outer product of $\sqrt d$ by that of $\sqrt{\widehat d}$ costs at most $`2\|\sqrt d-\sqrt{\widehat d}\|_2`$ in Frobenius norm, even after entrywise multiplication by $\widehat c$. Its expectation is at most $2\sqrt{2me}$. This proves (11) with slack.

For each $b$ fix a seed $s$ achieving the mean bound over $z$ in (11). This is used only by the nonuniform EFI distinguisher. Define

```math
 f(x)=(x-\theta)_+,\qquad C_z=F_s^\dagger f(T) F_s .
```

For every $z$, $0\le C_z\le1$, $\mathrm{rank}(C_z)\le R$, and $\mathrm{Tr}C_z\le1/\theta$ since each retained eigenvalue before shrinking exceeds $\theta$ and $`\|T\|_F\le1`$. For Hermitian $T,\tau$, $`\|f(T)-f(\tau)\|_F\le\|T-\tau\|_F`$. Expand both squared norms in their two eigenbases with weights the squared overlaps, and use scalar Lipschitz continuity. The difference has rank at most $2/\theta^2$. Shrinking the true density costs at most $r\theta$ plus its rank- $r$ tail. Hence

```math
 \sum_z w_z\|C_z-\omega_z\|_1
 \le h/4+r\theta+(\sqrt2/\theta)(h\theta/16).
 \tag{12}
```

Define the positive operator on the original challenge space

```math
 A_{bz}=V_b^\dagger D_z C_z D_z V_b .
```

It has rank at most $R$, trace at most $1/\theta$, and $`\sum_z A_{bz}\le\beta^{-1}1`$ by (8). These bounds include labels with zero true weight. For those labels set the undefined true state arbitrarily and construct $T,C_z$ from the circuit predictions exactly as elsewhere. Equations (6), (9) and (12) give

```math
 \left\|\sum_z\widehat w_{bz} A_{bz}-\rho_b\right\|_1
 \le h/2+\sqrt2\, h/16+2\sqrt{3\nu}+4me/\theta .
 \tag{13}
```

By (6) the right side of (13) is at most $`h(1/2+\sqrt2/16+\sqrt3/8+1/8)<h`$ per side. Thus the error in approximating the signed difference is at most $2h$.

Factor each $A_{bz}$ into a sum of at most $R$ column outer products, assign each such column weight $\widehat w_{bz}$ and sign $(-1)^b$. This is solely a mathematical factorization. It gives the stated trace bounds in (1) and $\mathrm{Tr} W\le2R$, irrespective of the number of labels. All that remains is to implement (2) without a list, an eigendecomposition, or direct access to the columns.

## 5. Coherent implementation and advice

We include implementation details because average classical error cannot in general be applied to the query law of a later quantum circuit. All average-error replacements above were made in constructing the *mathematical operators*. Implementation below is uniformly accurate for those operators, including at unlikely addresses.

A block encoding of a contraction $K$ is a unitary with its all-zero workspace to all-zero workspace block equal to $K$. Such blocks multiply by using disjoint workspaces. They can be averaged with nonnegative coefficients summing to one by preparing the square roots of the coefficients, controlling the unitaries, and reversing the preparation. Signs can go inside controlled branches. A scalar of modulus at most one is encoded by a one-qubit rotation with phases. Projections onto zero or nonzero workspace can themselves be encoded by testing membership into a fresh flag. These observations follow by taking the indicated matrix elements. We first describe ideal circuits using $q$, then bound the cost of implementing them.

**The block $T$.** A sequence of controlled rotations, each conditioned on the preceding bits, prepares $`\sum_i\sqrt{\widehat d_i}|i\rangle`$. With input $|v\rangle$ append this state, apply a diagonal block with coefficient $\widehat c_{uv}$ on $|v,u\rangle$, swap the registers, and undo the preparation on the second register. The resulting block is (10). It is controlled by $z$.

**Shrinking the spectrum.** Here is an elementary polynomial-cost implementation of a block for $f(T)$ to any inverse-polynomial operator error. If $U_T$ encodes the Hermitian $T$, form the Hermitian unitary

```math
 J=\begin{pmatrix}0&U_T\\ U_T^\dagger&0\end{pmatrix}
```

and let $\Pi$ project onto its additional qubit in $|+\rangle$ and the original zero workspace. Thus $\Pi J\Pi$ on that subspace is $T$. For an embedded eigenvector $v$ of eigenvalue $\lambda$, $`Jv=\lambda v+\sqrt{1-\lambda^2}\,v'`$ for a perpendicular workspace vector $v'$. Since $J^2=1$, the walk $(2\Pi-1)J$ on this plane has eigenphases with cosine $\lambda$, including the one-dimensional endpoints by continuity. Planes from an orthonormal eigenbasis are orthogonal, as follows by taking inner products with $J$.

On an eigenphase $\phi$ of the walk, a Hadamard control, controlled walk, and final Hadamard produce outcome zero with probability $(1+\cos\phi)/2$. Use $k$ fresh controls coherently, compute the zero fraction $a$, encode $f(2a-1)$, and reverse the computation and controls. The resulting block on the eigenvector is the expectation of $f(2a-1)$, within $1/\sqrt k$ of $f(\cos\phi)$ by variance and Lipschitz continuity. Compressing to $\Pi$ gives the promised approximation. Conjugation by $F_s$ gives $C_z$.

**Summing labels.** For any real coefficients $|g_z|\le1$ computable as below, there is a block for

```math
 \beta\sum_z g_z A_{bz}.
 \tag{14}
```

Apply $V_b$ and coherently prepare a label with amplitudes $\sqrt{l_i(z)}$ controlled by the basis index $i$ using tag 2. Apply an additional diagonal block

```math
 \sqrt{\beta/\max(\beta,l_i(z))}
```

so the successful amplitudes become $\sqrt\beta D_z(i)$. Between this map and its adjoint use the controlled block $`g_z C_z`$ on the isometric space. Project the intermediate success flags in the block product. This gives (14). The operation requires no enumeration of labels. In particular the loss in scale is polynomial even for an exponentially large hidden ensemble.

**Weights and inverses.** The coefficients for $`M_t,N_t`$ in (14) are, respectively, $x/(1+x)$ and $(-1)^b x/(1+x)^2$ for $x=\eta\widehat w_z/t$. Averaging over $b$ gives blocks for $`M_t/C,N_t/C`$, where $C=2/(\beta\eta)$. For the positive block $M_t/C$ we need its complement as well. The construction of (14) is a compression of a positive operator, with the first coefficient nonnegative. To factor it as $F^\dagger F$, let $F$ prepare a fair branch $b$, apply the successful map of (14) up to the middle factor, and apply the square roots of the positive coefficient and of $C_z$. Keep $b,z$ as output registers of this rectangular map. For $\sqrt{C_z}$ use $\sqrt f$ in the walk. The walk estimate for $\sqrt f$ has error at most $k^{-1/4}$ by the square-root modulus of continuity. For an encoding unitary $U_F$, conjugating the projection off the successful workspace by $U_F$ and taking the original zero block gives $1-F^\dagger F$.

Thus we can encode $D=(C1-M_t)/(1+C)$ by multiplying the complement by $C/(1+C)$. It is positive with norm at most $C/(1+C)$. The inverse $(1+M_t)^{-1}$ is the block sum

```math
 \frac1{1+C}\sum_{j=0}^{k-1}D^j
```

up to operator error $(C/(1+C))^k$. To keep all coefficients normalized, encode the average of the $k$ powers and account for the scale $k/(1+C)$ externally. Choose $k\ge 1+C$ large enough for the desired inverse-polynomial accuracy. Using this block twice around $N_t/C$ encodes $J_t$ divided by a known polynomial $C(k/(1+C))^2$, to any desired inverse-polynomial error. For clarity, the unscaled error in the sandwich from exact truncated sums is at most $2C(C/(1+C))^k$, since each truncated inverse is a contraction. Errors of individual implemented blocks add under products of contractions. All precisions here can be chosen inverse polynomial.

**Removing the formal access to $q$.** Purify the putative bit circuit's operations, keeping its input address intact. Its possibly mixed advice can be analyzed with an untouched reference. For any address, run the circuit on $k'$ independent copies of its advice, coherently compute the empirical mean of output bits, use it to control a gate, then undo the mean and the runs. If the ideal gate is $U(q)$, the norm difference on the initial work and advice state, also for an arbitrary target with reference, is bounded by

```math
 \left(\mathbb E\|U(\widehat q)-U(q)\|^2\right)^{1/2}.
```

Indeed subtract the ideal gate before undoing the runs. Orthogonal records give the sum of squares. The mean has variance at most $1/(4k')$. The same estimate holds for superposed addresses by orthogonality, with the worst bound over addresses. For a gate using polynomially many parameters keep separate estimates, applying the same argument and a union bound. The estimates are used as controls, never as replacements for the target register.

For completeness, all scalar operations used here have a polynomial modulus of continuity, meaning inverse-polynomial input accuracy suffices for any inverse-polynomial gate accuracy. Prefix rotations and scalar blocks can use the continuous dilation of $z$ with diagonal entries $z,-\bar z$ and off-diagonal entries $\sqrt{1-|z|^2}$. The square root is Hölder of exponent $1/2$. The phase quotient has the floor in (10), and the extra routing factor has floor $\beta$. Products of at most $m$ probabilities have additive error at most the sum of errors. In the weight formulas only, relative error matters. Clipping gives each factor at least $e$, so perturbing all predictions by at most $\epsilon$ changes $\log\widehat w_z$ by at most $m\epsilon/e$. Both coefficient functions of $x$ have derivative in $\log x$ bounded by one. The product and $t$ have polynomial logarithmic range. Ordinary reversible binary arithmetic with polynomially many bits thus suffices, including square roots by bisection and qubit rotations to the prescribed norm accuracy. One can synthesize rotations by choosing angle bits and using fixed controlled elementary rotations, with negligible compilation error.

Chebyshev's inequality applied to the means, and the bound two on unitary differences on the exceptional event, therefore give arbitrarily small inverse-polynomial norm error with polynomial $k'$. In the overall hybrid replace gates on ideal prefixes, which keep the advice intact. Allocate fresh independent advice for each such implementation, including inverses. This works for controlled operations as well, and avoids projecting onto any unknown advice state. Only polynomially many advice qubits are needed. All seed choices, scale bits and advice copies are independent of the challenge and its bit.

## 6. Consequence for the bit sampler

Take the scale from Lemma 2. A Hadamard test of the controlled block unitary on the unknown challenge, workspace zero, accepts with probability $`(1+\mathrm{Re}\,\mathrm{Tr}(\rho_b K))/2`$ for the implemented block $K$. This follows by expanding the two control branches. The inverse-polynomial gap for $J_t$ loses only the polynomial scale and the factor two, plus arbitrarily small inverse-polynomial implementation error. This is a one-challenge circuit.

If a polynomial-size advised family had bit error below $\alpha$ infinitely often, choose the good seeds and $t$ separately at those lengths and a trivial circuit elsewhere. The resulting nonuniform family would have inverse-polynomial distinguishing gap infinitely often. This contradicts EFI security. We have proved the claimed eventual error bound for **each** family with the same $\alpha$.

## 7. A direct conversion to an ordinary puzzle

This section applies to any bit sampler as in Section 3 with the conclusion of Section 6. We give the details to preserve quantum advice, total verification, and the quantifier over all accepted answers.

### 7.1 A computable reference law and the construction

At length $n$, replace the finite joint distribution of $(Y,U)$ **for analysis and verification only** by a rational law $P$ at TV distance at most $2^{-n}$. One fixed algorithm enumerates the padded strings, simulates their probabilities to absolute error at most $2^{-n-3}$ divided by the alphabet size, clips negative entries to zero and normalizes. This is a terminating calculation. Write $p(y)=P(U=1\mid y)$, zero at null inputs. For any bit circuit the error changes by at most $2^{1-n}$ by contraction and the triangle inequality. Thus each allowed family has error at least $\delta=\alpha/2$ eventually under $P$.

Let $H$ be binary entropy in bits with $0\log 0=0$ and $`h_0=\mathbb E_{P_Y} H(p(Y))`$. Define

```math
 \gamma=\delta^2/8,\quad B_1=2n+8,\quad
 M=\lceil64 n B_1^2/\gamma^2\rceil .
```

For finite exceptional parameters use $n\ge1$ in these formulas. The verifier computes a rational $\widehat h_0$ within $\gamma/8$ of $h_0$, by rational approximations to logarithms of positive rationals, and sets

```math
 \ell_*=\min(M,\max(0,\lceil M(\widehat h_0+2\gamma)\rceil)).
 \tag{15}
```

All precisions, rounding and enumerations are deterministic. For example use binary range reduction and the convergent series for $\log x=2\sum_{j\ge0} ((x-1)/(x+1))^{2j+1}/(2j+1)$ on $[1,2]$, with the geometric tail bound. No comparison of arbitrary computable reals is needed.

**Sampler on $1^n$.** Independently for every $\ell=0,\dots,M$, draw $M$ fresh pairs from the actual uniform bit sampler, with strings $\mathbf y_\ell$ and bit vector $\mathbf u_\ell$. Choose a uniform $\ell\times M$ binary matrix $F_\ell$, independently. Output the two classical strings

```math
 X=\big((\mathbf y_\ell,F_\ell,F_\ell\mathbf u_\ell)\big)_{\ell=0}^M,\qquad
 K=(\mathbf u_\ell)_{\ell=0}^M
```

using arithmetic over $\mathbb F_2$. This is polynomial time with fixed polynomial output lengths. It never uses $`\ell_*`$ or $P$.

**Verifier.** Reject malformed parameters, lengths and encodings. At level $`\ell_*`$ reject a null public tuple under $P_Y^{\otimes M}$ or an empty hash fiber. Enumerate the fiber, choose the vector of greatest conditional probability under $P^{\otimes M}$ with lexicographic tie breaking, and accept exactly when the submitted field at $`\ell_*`$ is this vector. Other well-formed answer fields are unrestricted. This is a single total predicate. One can reject the empty unary parameter separately.

In the remaining analysis of this section use $P$ throughout. The TV change for all levels together is at most $M(M+1)2^{-n}$, negligible even after applying a solver or the verifier.

### 7.2 Correctness and what success implies

For any conditional bit law $q$ with the same $Y$-marginal, put $h_q=\mathbb E H(q(Y))$. The self-information $`T=-\log_2 P_q(U\mid Y)`$ under this law satisfies $`\Pr[T>s]\le 2^{1-s}`$ by counting the two bit values. Truncating at $B_1$ changes the mean by at most $2^{2-B_1}$ by integrating the tail. In $M$ samples any truncation occurs with probability at most $M2^{1-B_1}$. Consequently, except with negligible probability uniformly in $q$, the average is within $\gamma$ of $h_q$. Indeed, the two-sided bounded-variable bound at tolerance $\gamma/2$ is $2\exp(-M\gamma^2/(2B_1^2))$. To derive it, the second derivative of the log moment generating function of a bounded variable is its variance under exponential tilting, at most $B_1^2/4$ by comparison with the interval midpoint. Integrate twice, multiply for independent samples and optimize the exponential Markov bound.

For the honest law the realized vector has conditional probability at least $2^{-M(h_0+\gamma)}$ except with negligible probability. If (15) is uncapped, at most $2^{M(h_0+\gamma)}$ vectors have probability at least this value, and each distinct one collides with probability $`2^{-\ell_*}`$ since each row has a fair inner product with their difference. The union bound is negligible.

There is no upper cap for all sufficiently large $n$. The fair-bit circuit gives $\mathbb E|p-1/2|\ge\delta$ eventually. For $a,b\in[0,1]$ the binary relative entropy in bits satisfies

```math
 \mathrm{KL}(a\|b)\ge 2(a-b)^2 .
 \tag{16}
```

Here $`\mathrm{KL}(a\|b)=a\log_2(a/b)+(1-a)\log_2((1-a)/(1-b))`$, using the usual limits for zero probabilities. On the interior its second derivative in $a$ is $1/(\ln(2)a(1-a))\ge4$, and it and its first derivative vanish at $a=b$. Limits handle the endpoints. Taking $b=1/2$ yields $1-h_0\ge2\delta^2$, as required. Thus eventually

```math
 M(h_0+15\gamma/8)\le\ell_*\le M(h_0+5\gamma/2).
 \tag{17}
```

This proves overwhelming correctness. In particular for **any** solver, its acceptance probability is bounded by its probability of recovering the actual $`\mathbf u_{\ell_*}`$ plus the honest decoding error. This follows by intersecting with the event that honest decoding is correct, without requiring the solver to reproduce the rest of $K$.

### 7.3 A prediction argument for security

Fix an advised solver. Suppose its recovery probability is at least $\epsilon=n^{-c}$ on infinitely many lengths for some fixed positive integer $c$. At these lengths use the following conceptual test on $M$ pairs. Hash their bit vector at the selected level, supply independent honest other public fields, and test equality of the solver's selected field to that bit vector. Missing fields count as failures. This test has expectation at least $\epsilon$ on $P^{\otimes M}$.

For **every** conditional law $q$ with $`h_q\ge h_0+4\gamma`$, the expectation with that level drawn instead from $P_q^{\otimes M}$ is negligible uniformly in $q$. By the preceding tail bound, except with negligible probability the realized vector has conditional probability at most $2^{-M(h_0+3\gamma)}$. For fixed public prefixes, matrix and independent other fields, sum over the $`2^{\ell_*}`$ hash values. At each value the solver's output probabilities over the vectors in that fiber sum to at most one. Thus the success contributed by such vectors is at most $`2^{\ell_*-M(h_0+3\gamma)}`$, negligible by (17). This counting also holds for arbitrary independent quantum advice.

We show how the gap would produce accurate bit predictions. The argument works at a fixed length. Start with the function $q=1/2$, and maintain a function into $[0,1]$. As long as $\mathbb E|p-q|\ge3\delta/4$, we find a direction $g:Y\to[-1,1]$ with

```math
 \mathbb E[(p-q)g]\ge \zeta,\qquad
 \kappa=\delta^2/64,\quad L_0=\lceil 2/\kappa\rceil,\quad
 \zeta=\min(\epsilon/(2M),\delta^2/(8L_0)).
 \tag{18}
```

* If $`h_q\ge h_0+4\gamma`$, telescope the test between $M$ honest and $M$ replacement pairs, changing one pair at a time. At one position the signed difference is at least $\epsilon/(2M)$ for large $n$. Average over all other pairs and independent other public fields, then fix a realization with at least that signed difference. The matrix may also be fixed. The remaining test $T(y,u)$ runs the solver and checks equality to the resulting vector. Set $`g(y)=\Pr[T(y,1)=1]-\Pr[T(y,0)=1]`$. The fixed data have polynomial length and can be hardwired. No ability to sample from $q$ or $P$ is used by this test.
* If $`h_q<h_0+4\gamma`$, put $r_y=\min(1-\kappa,\max(\kappa,q(y)))$. The entropy identity

```math
 \mathbb E[(p-q)H'(r_y)]
 =\mathbb E[\mathrm{KL}(p\|r_y)-\mathrm{KL}(q\|r_y)]-(h_q-h_0)
 \tag{19}
```

follows by expanding both logarithms. By the condition for continuing the iteration, $\mathbb E|p-r_y|\ge3\delta/4-\kappa$, while $`\mathrm{KL}(q\|r_y)\le-\log_2(1-\kappa)\le 3\kappa`$, by convexity on each clipped interval. Equations (16) and (19) then bound the correlation below by $2(3\delta/4-\kappa)^2-3\kappa-\delta^2/2\ge\delta^2/8$. Use $`g=H'(r_y)/L_0`$, bounded by one since $H'(u)=\log_2((1-u)/u)$.

For either direction update

```math
 q\ \longleftarrow\ \mathrm{clip}_{[0,1]}(q+\zeta g).
```

Projection cannot increase distance to $p$. The potential $\mathbb E(p-q)^2$ decreases by at least $2\zeta^2-\zeta^2=\zeta^2$. Within $1+\lceil1/\zeta^2\rceil$ steps the error is below $3\delta/4$.

All branch choices, positions and auxiliary data are nonuniform classical information of polynomial length. To evaluate the final $q(y)$, each direction of the first kind can be estimated by repeated runs with independent solver advice. The second kind is a scalar update of the current estimate. There is no recursion through approximate additional samplers. Explicitly, the clipped-logarithm direction is nonincreasing and Lipschitz with constant at most $1/(\ln(2)\kappa(1-\kappa)L_0)\le2$. Thus $u\mapsto u+\zeta g(u)$ in this branch is nonexpansive for $\zeta\le1/2$, as is clipping. First-kind updates with exact directions are also nonexpansive. If the step bound is $J_0$, use arithmetic and sampling accuracies giving additive update error at most $\delta/(32J_0)$ per step except with joint probability $\delta/32$. Polynomially many repetitions suffice by the variance bound and a union bound, for every fixed input. Rounding the final Bernoulli probability to a dyadic within $\delta/32$ then gives a bit circuit with mean error strictly below $\delta$. Advice copies can be supplied as a tensor product independent of $Y$.

Doing this on the infinite subsequence and using arbitrary circuits elsewhere contradicts the eventual lower bound for that family. Recovery is negligible for each solver. Sections 7.1–7.2 transfer this to the required any-answer security and complete Theorem 1. $\square$

## 8. A one-sided criterion with small list success

A diffuse comparison state allows much smaller list success, and only one side needs a decomposition. Write $x_+=\max(x,0)$, using eigenvalue calculus for Hermitian matrices.

**Theorem 3.** Suppose one EFI state, say $\rho_0$, has a uniform efficient joint generation as in Theorem 1, with arbitrary private label weights $w_z$ and conditional states of rank at most $r=\mathrm{poly}(n)$ on all positive-weight labels. A uniform QPT measurement on this state admits lists of size $L=\mathrm{poly}(n)$ with success probability $`s=\Pr[Z\in\mathcal L(I)]`$. The lists themselves can be arbitrary. Suppose for some $\lambda\ge0$ and computable inverse polynomial $`0<g\le1`$, eventually

```math
 s\ge \sum_z\min(w_z,r\lambda)+g,\qquad
 \mathrm{Tr}(\rho_1-\lambda 1)_+\le \frac{g^3}{1024 Lr}.
 \tag{20}
```

Then the same puzzle conclusion holds. Neither $\lambda$ nor the lists are needed by the sampler. The first threshold charges at most the mass of a rare label, regardless of how many such labels there are.

For a uniform label on $N$ values, the sum is $\min(1,Nr\lambda)$. In particular, consider an expanding single-copy pseudorandom state generator on $k$ uniform key bits and $m'$ output qubits, whose key-averaged pure outputs are computationally indistinguishable from the maximally mixed state in the stated advice model. Taking $r=1$ and $\rho_1=2^{-m'}1$ gives the threshold

```math
 s\ \ge\ 2^{k-m'}+g .
 \tag{21}
```

The rank bound on the key average gives distance at least $1-2^{k-m'}$ by testing its support. For $m'-k=\omega(\log n)$, any eventual inverse-polynomial lower bound on list success suffices. The criterion is information-theoretic after the prescribed efficient measurement. A key recovery algorithm is unnecessary.

*Proof.* Use the bit sampler of Section 3 with both branches sampling the first ensemble. Set

```math
 \beta=g/(8L),\qquad \xi=g^2/(4096r),\qquad B=16/g .
```

Choose the remaining prediction parameters by (6) with $h=\xi$, $\theta=\xi/(4r)$ and $\nu=(\xi/16)^2$, retaining the present $\beta$. Suppose an advised circuit beats the resulting $\alpha$. Use the weights, conditional label laws, masks, good phase seed and shrunken operators $C_z$ of Section 4. By (6), the prefix rule and (12),

```math
 \sum_z|\widehat w_z-w_z|\le4me\le \xi\theta/8,\qquad
 \sum_z w_z\|C_z-\omega_z\|_1\le \xi.
```

For null labels choose any $\omega_z$. Set $`a_z=\mathrm{Tr}(D_z^2\omega_z)`$, $`a=\sum_z w_z a_z`$. On the list the true mass where $`l_i(z)<\beta`$ is at most $L\beta+me$ on average, and the mask equals one everywhere else on the list. Thus $a\ge s-g/4$.

**Choosing coefficients.** Choose a positive dyadic $u$ with $`0<u-r\lambda\le 2^{-m}g/16`$ and polynomial bit length, where $m$ bounds the label length. This is possible by rounding strictly upwards on a sufficiently fine binary grid, since $`r\lambda<1`$ by (20). Hardwire $u$ in the distinguisher. Then

```math
 a-\sum_z\min(w_z,u)\ge11g/16,\qquad
 \phi(x)=\min(1,x/(Bu))\,\mathrm{clip}_{[0,1]}(B(x/u-1)).
 \tag{22}
```

The function vanishes at $x\le u$. It increases smoothly enough to tolerate approximate weights. The following scalar bound is the reason for this choice. For $0\le v\le1$ and $x\ge0$,

```math
 \phi(x)(xv^2-uv)
 \ge \frac{xv-\min(x,u)}{B}-\frac{x}{B^2}.
 \tag{23}
```

For $x\le u$ the right side is nonpositive. For $`u<x\le Bu`$, replacing $\phi$ by $x/(Bu)$ gives the bound even without the last term, by $(xv-u)^2\ge0$. The extra clipping only changes this on $`x<(1+1/B)u`$, where zero also satisfies (23), so interpolation is valid. For $`x>Bu`$, use $\phi=1$, $u\le x/B$, and $x(v-1/B)^2\ge0$.

Form the positive contraction

```math
 K=\beta\sum_z\phi(\widehat w_z) V_0^\dagger D_z C_z D_z V_0
```

by (14). This avoids the matrix inverse of (2). The function $\phi$ is $2/u$-Lipschitz in $x$ and $4$-Lipschitz in $\log x$ for $`x>0`$. Indeed in the transition interval $`1<x/u<1+1/B`$ the derivative in $x/u$ is at most $1+2/B$, and elsewhere the bounds follow from the capped linear function. Hence Section 5 implements these coefficients even for exponentially small $u$. We also have

```math
 x|\phi(x)-\phi(y)|\le8|x-y|
```

by the log bound when $`y\ge x/2>0`$, and boundedness otherwise.

**The distinguishing gap.** In $\mathrm{Tr}(\rho_0 K)$ retain only terms where the generating label equals the tested label. All are nonnegative. For each positive-weight label,

```math
 \mathrm{Tr}(\omega_z D_z\omega_z D_z)
 =\mathrm{Tr}\big((\sqrt{\omega_z}D_z\sqrt{\omega_z})^2\big)
 \ge (\mathrm{Tr}(\omega_z D_z))^2/r\ge a_z^2/r .
```

Replacing the coefficients by $\phi(w_z)$ in these retained terms costs at most $`8\sum_z|\widehat w_z-w_z|`$ after division by $\beta$, because $C_z$ is a contraction. Replacing $C_z$ by $\omega_z$ then costs at most $\xi$. Thus

```math
 \mathrm{Tr}(\rho_0K)/\beta
 \ge \sum_z\phi(w_z)w_z a_z^2/r-2\xi .
```

For the other state use $`\mathrm{Tr}(\rho_1K)\le(u/r)\mathrm{Tr}K+\mathrm{Tr}(\rho_1-\lambda 1)_+`$. Drop the isometry compression in the trace of $K$. The resulting bound is

```math
 \frac{u}{r\beta}\mathrm{Tr}K
 \le \sum_z\phi(w_z)u a_z/r
       +\frac{2}{r\theta}\sum_z|\widehat w_z-w_z|
       +\frac{\xi}{rB}
 \le \sum_z\phi(w_z)u a_z/r+2\xi .
```

Here the weight replacement uses $\mathrm{Tr}C_z\le1/\theta$ on **every** label, including unused encodings. The state replacement uses $`u\phi(w_z)\le w_z/B`$. Combining with (22)–(23) gives

```math
 \mathrm{Tr}((\rho_0-\rho_1)K)/\beta
 \ge \frac{11g/16-1/B}{rB}-4\xi-\frac{g^2}{128r}
 \ge \frac{g^2}{64r}.
```

The Hadamard test, advice argument and quantifiers of Sections 5–6 apply unchanged. Section 7 gives the puzzle. $\square$

**A boundary example for the estimate.** Take dimensions $N$ and $c$ with $c\ge2$, and pure states $`\sqrt{1/c}\,|z,0\rangle+\sqrt{1-1/c}\,|z,1\rangle`$ for $N$ distinct labels. Use a measurement that identifies $z$ on the zero branch and gives no label information on the other branch. The masks supported only on $(z,0)$ yield $a=1/c$. With true columns, the unscaled sum of masked projectors is $\sum_z |z,0\rangle\langle z,0|/c$. Its expectations on the key average and on the maximally mixed state of dimension $Nc$ are both $1/c^2$. This saturates the comparison at $a=N\lambda$, even though the states differ. This example concerns that choice of masks and that test only. The ensemble is easy to distinguish by other means and is no EFI counterexample.

## 9. Uniform choice, limitations and comparison

**Unknown good index.** The two theorems extend to a uniform menu of polynomially many candidate joint samplers and measurements with common polynomial bounds. At each sufficiently large length it suffices that one index works, possibly a different index at each length, with the same underlying EFI pair. Sample an index from a padded power-of-two range of size $J$, reveal it in $Y$, and run its bit sampler. Use fixed dummy data for padding. If the mixture error is below $`\min_j\alpha_j/J`$, the conditional error at every index is below its threshold. The nonuniform EFI distinguisher can hardwire a good index at each length where this occurs. Invalid candidates need only be bounded-time circuits with well-defined encodings. The selected index is never needed by the puzzle generator or verifier. Thus a logarithmic classical hint choosing among these decompositions can be removed completely.

**Examples and remaining gap.** For Theorem 1, if a uniform generator has output-label law satisfying $H(Z\mid I)\le C\nu\log_2 n$, take the labels of conditional probability at least $n^{-C}$ for each $i$, using a fixed integer $C\ge1$. There are at most $n^C$, and Markov's inequality on conditional self-information bounds failure by $\nu$. For Theorem 3, if $H(Z\mid I)\le C\log_2 n$, the best single guess has success at least $2^{-H(Z\mid I)}$ by the maximum probability bound for each conditional entropy and Jensen's inequality.

The two-sided result can cover cases where reading the indicated measurement directly gives zero statistical gap. For example consider the two ensembles with conditional columns $(|z,0\rangle\pm|z,1\rangle)/\sqrt2$ and the same uniform $z$. The computational-basis transcripts are identically distributed, the row lists are singletons, and the states have orthogonal supports. This example illustrates the role of conditional phases. It has an easy Hadamard distinguisher, so it supplies no unconditional cryptographic assumption.

The obstruction left by this proof is concrete. When the conditional label distribution is spread nearly uniformly over exponentially many labels, (8) may suppress almost all the mass at every inverse-polynomial $\beta$. Taking $\beta$ exponentially small loses the polynomial normalization of (14). For example, a maximally entangled purification measured in mutually unbiased local bases has uniform independent outcomes. It admits better bases, so this calculation diagnoses a poor choice of representation only. I have no argument producing a good menu for general EFI, nor a proof that a general EFI pair cannot have one. The simple count of hidden keys in an expanding state generator alone gives no lower bound of the form (21) for an efficient measurement.

**Relation to the literature.**

* [Brakerski, Canetti and Qian, ITCS 2023](https://doi.org/10.4230/LIPIcs.ITCS.2023.24), [full version](https://arxiv.org/abs/2209.04101), Definition 3.1 and Theorem 4.6, give the EFI framework and commitment equivalences. [Khurana and Tomer, STOC 2024](https://doi.org/10.1145/3618260.3649654), [full version](https://arxiv.org/abs/2310.11526), Definition 3.2 and Section 4, introduce the puzzle syntax, use shadows with pure one-way state generators, and establish commitments from puzzles. The converse sought by the proposal remains open here.
* [Chung, Goldin and Gray](https://arxiv.org/abs/2402.17715), Section 9.2, Lemma 8, give the classical-output indistinguishability route. Whenever an efficient measurement already retains inverse-polynomial TV separation, a classical-output pair follows by data processing and a hybrid, with repetition if needed. The hypotheses above concern private labels and spectral tails. They do not request a TV gap of the measurement transcripts.
* [Qian, Raizes and Zhandry](https://arxiv.org/abs/2409.16516) distinguish classical-to-quantum from fully quantum extrapolation. [Khurana and Tomer](https://arxiv.org/abs/2409.15248), Theorem 1.6 and the phase-recovery discussion, connect state puzzles and classical puzzles and use interference to recover relative phases. [Cavalar, Goldin, Gray and Hall](https://arxiv.org/abs/2410.04984) relate probability estimation to puzzles. The use of conditional probabilities and interference has these precedents. Here the extra steps are to route an unknown input coherently through an ensemble of mixed conditional operators and combine them across weight scales by (2).
* [Merkulov and Avidan](https://arxiv.org/abs/2612.17642), Theorem 4 and Section 6.2, already give distributional-to-ordinary puzzle amplification including quantum advice. Section 7 supplies a self-contained argument specialized to the present nonuniform setting. It publishes a syndrome and tests the decoded preimage at one computably selected length. Its prediction updates use the entropy gradient and the solver itself.
* [Batra](https://arxiv.org/abs/2610.18799), Theorem 1.1, gives a uniform expanding single-copy pseudorandom state characterization. Theorem 3 identifies an additional list success condition for that formulation. It uses a single challenge throughout.
* [Mantri](https://arxiv.org/abs/2609.11901), Model 1.1, Theorem 7.2 and Section 8, gives an oracle separation with restrictions on coherent access and advice in the EFI direction. The discussion of classical outputs in Corollary 4.12 includes accessible common diagonalizations. The arguments here use repeated coherent circuit executions and inverses in the plain model. They neither resolve Conjecture 8.2 nor assume that it settles the plain-model question.

**Verification scope.** The accompanying standard-library program uses exact rational arithmetic, including formal prime exponents for logarithm identities. It checks selected finite instances of the compression, phase reconstruction, sign averaging, routing, entropy and hash arguments. Deliberately incorrect variants of the sandwich, the Pauli sign and the recovery bound must fail. A fourth negative control checks the danger of counting a zero-weight label in an unweighted sum. The walk filter and the coefficient inequalities of Theorem 3 are also tested. These tests do not certify asymptotic security or the existence of an eligible decomposition.

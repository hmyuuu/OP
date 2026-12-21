# PC-90479 · Finite-energy grid codes with two-way distillation

## Result and scope

Write $r=1-\eta,\ x=r(b+1)$, and write $K$ for the common capacity in the question. All rates below are per use of the original channel. The two grid columns give **strict lower bounds**. Each works separately on both channels. The 16-bin protocol uses at most 269 mean photons at the physical input.

| $\eta$ | $b$ | $x$ | 40-bin rate $`>`$ | 16-bin rate $`>`$ | Gaussian comparison $`<`$ | PLOB $`<`$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.75 | 1 | 0.50 | 0.06157560 | 0.06030988 | 0.05591 | 0.415038 |
| 0.99 | 31 | 0.32 | 0.31504543 | 0.31081839 | 0.24310 | 0.673429 |
| 0.99 | 39 | 0.40 | 0.16542212 | 0.16272386 | 0.01000 | 0.462903 |

The grid columns are also valid **everywhere with $x$ at most the displayed value**, with a finite input budget that can depend on $\eta$. The 269-photon figure applies at the three displayed points. The receiver adds any missing classical displacement noise locally. The Gaussian column bounds the optimized infinite-modulation single-mode Gaussian measurement expressions of [Ortolano, Pirandola & Banchi, Sec. II](https://arxiv.org/abs/2512.15502), allowing both directions. Section 4 proves the comparison over the full continuum. It is an upper bound on that benchmark alone. At the first point the benchmark exceeds 0.055908, so comparison only with the proposal's trusted homodyne scan (about 0.05144054) would understate the previous achievable rate. The grid rate exceeds both and the two truncated estimates in the proposal. Strict separation persists on open neighborhoods by continuity, as detailed below.

There are two further results.

* At the second point even **arbitrary entanglement distillation of the Bell-diagonal states** in the two-level construction of [Barber & Pirandola, Sec. II and App. A](https://arxiv.org/abs/2609.27792v2) yields less than 0.30 for every lower input level $0\le n\le64$, every gap, cutoff and superposition weight, on either channel. The limsup as $n\to\infty$, uniform in the other choices, is also below 0.30. This covers the entire vacuum-plus-one-level family of [Mele, Lami & Giovannetti (MLG), Theorems S19 and S22](https://arxiv.org/abs/2303.12867). The cutoff 64 leaves intermediate finite levels beyond the certified range. No comparison with the unrestricted optimum of the four-parameter family, with untwirled variants or with every multirail protocol is asserted.
* For an absolute $`c>0`$ throughout the question's open region,

```math
     K\ \ge\ c\,\eta\left(\frac{1-x}{\eta}\right)^\alpha,
     \qquad 3.82637782<\alpha<3.82637783 .
```

  This quantifies positivity near the entanglement-breaking threshold by analyzing a particular recurrence. The bound has the correct order in $\eta$ at fixed $`b/(\eta/r)<1`$ as $\eta\downarrow0$.

The general adaptive converse used for context is

```math
 K\le -\log_2 r-b\log_2\eta-g(b),\qquad
 g(t)=(t+1)\log_2(t+1)-t\log_2 t
```

from [Pirandola, Laurenza, Ottaviani & Banchi (PLOB), Eqs. 23–28](https://doi.org/10.1038/ncomms15043). The exact common capacity remains open here. The [reduction to state distillation](https://arxiv.org/abs/2612.27191), the [PPT-assisted quantum result](https://arxiv.org/abs/2610.26783) and the [strict improvement on reverse coherent information](https://doi.org/10.5281/zenodo.25343768) address different aspects of this gap. Neither reciprocity nor a new converse for unrestricted LOCC is required for the constructions.

## 1. An exact finite-energy qubit channel with public flags

Use $[Q,P]=i$, vacuum variance $1/2$. Before the attenuator apply a quantum-limited amplifier of gain $1/\eta$. After the reciprocal amplifier instead apply a quantum-limited attenuator of transmissivity $\eta$. In either case the effective output is $a$ plus $\sqrt r$ times a thermal annihilator and a vacuum creator, or a thermal creator and a vacuum annihilator. The noise quadratures commute and are centered independent Gaussians, each of variance $x$. Equivalently this follows by taking the characteristic function of the two environment modes. Thus the channel on arbitrary inputs is a mixture of shifts $e^{ipQ}e^{-iqP}$ with $p,q$ independent $N(0,x)$. We use this mixture to calculate the honest marginal only. All security arguments allow Eve to purify it.

Here is a finite-energy implementation of the square [Gottesman–Kitaev–Preskill (GKP) grid](https://doi.org/10.1103/PhysRevA.64.012310). For the preamplification method see also [Noh, Albert & Jiang](https://arxiv.org/abs/1801.07271). Set $`L=\sqrt\pi,\ J=[-L/2,L/2)`$. Use the unitary change of coordinates

```math
 (\mathcal Z\psi)_j(u,v)=L^{-1/2}\sum_{k\in\mathbb Z}
 e^{-i(2k+j)Lv}\psi(u+(2k+j)L),\quad j=0,1,\quad u,v\in J.
```

For each $u,j$ this is a Fourier series in an orthonormal basis of $L^2(J)$, which proves unitarity and gives the inverse. Encode amplitudes $c_j$ by setting these two functions to $c_j f(u)f(v)$, where for $`D>2`$

```math
 f(u)=\sqrt{D/L}\cos(\pi Du/(2L))\,{\bf1}_{|u|\le L/D}.
```

Each factor has squared norm one. In these coordinates $`Q=u+i\partial_v,\ P=-i\partial_u`$ on these wavefunctions, by Fourier expansion and the vanishing boundary values (weak derivatives suffice). The real $f$ kills the cross term and $`\|f'\|^2=\pi D^2/4`$. The encoded mean photon number is at most

```math
 N_D=\pi D^2/4+\pi/8-1/2.
```

The physical budget is at most $(N_D+1)/\eta-1$ for the attenuator and $N_D$ for the amplifier. We use $D=512$ or $16$.

Bob measures $u,v$ and retains the qubit. To see the effect, choose integers $m,n$ so that $u'=u-q+mL$ and $v'=v-p+nL$ belong to $J$. In the sum above replace $2k+j$ by $2k+j-m$ in the input argument. The resulting amplitudes, up to a common phase, are

```math
 (-1)^{n(j-m)}c_{(j-m)\bmod 2} f(u')f(v').
```

Hence the bit and phase errors are the two wrap counts modulo two. Each coordinate is equivalent to adding independent noise with density $|f|^2$ to the Gaussian shift, then reducing modulo $L$. This gives independent Pauli errors with flags, exactly at finite energy. Alice sends half of a locally prepared Bell pair through this encoder. After Bob announces just the bins of $|u|/L,|v|/L$, they have Bell-diagonal states.

For $N$ equal bins $`I_i=[i/(2N),(i+1)/(2N))`$, define $w_{i,e}$ as the joint probability of bin $i$ and parity $e$. Let $W$ be the density in lattice units wrapped with period two. Then

```math
\begin{split}
 W(t)&=\tfrac12+\sum_{j\ge1} e^{-\pi xj^2/2}
 \frac{\sin(\pi j/D)}{(\pi j/D)(1-j^2/D^2)}\cos(\pi jt),\\
 w_{i,e}&=2\int_{I_i} W(t+e)\,dt .
\end{split}
```

Use the continuous value at $j=D$. The coefficients follow by integrating $D\cos^2(\pi Dt/2)$ over its support against $\cos(\pi jt)$ and multiplying by the Gaussian characteristic function. The modulus of the non-Gaussian factor is at most one.

Put $`w_i=w_{i,0}+w_{i,1}`$. For any of the distillation yields $Y$ below, the promised general lower bound is

```math
 K\ \ge\ \sum_{i,j} w_iw_j\,Y\left(
       (w_{i,e}w_{j,f}/(w_iw_j))_{e,f=0,1}\right).                 \tag{1}
```

Both coordinates are used. In particular one can retain a high-quality class even when averaging over the flags would prevent hashing.

## 2. Pair processing and accounting for public information

All entropies are in bits. Write $H$ for Shannon entropy, $h(t)=H(t,1-t)$. A Bell label $(X,Z)$ denotes $`(I\otimes X_{\rm Pauli}^X Z_{\rm Pauli}^Z)|\Phi^+\rangle`$. Local Clifford permutations and Paulis give all permutations of the four labels (the invertible linear maps on two bits and translations). We use the following elementary rules, in the spirit of [Bennett et al.](https://arxiv.org/abs/quant-ph/9604024), [Vollbrecht & Verstraete](https://arxiv.org/abs/quant-ph/0404111) and [Barber & Pirandola](https://arxiv.org/abs/2608.13644).

1. A bilateral CNOT from pair 1 to pair 2 maps labels to $`(X_1,Z_1+Z_2),(X_1+X_2,Z_2)`$, with binary sums. Measuring the second pair locally in the computational basis reveals its bit label and consumes it. With several controls onto the last pair this reads their total bit parity including the target. It leaves the other bits unchanged and adds the target phase to all surviving phases.
2. A perfect target pair instead reads a parity on data pairs without changing their labels. Local changes of basis allow any binary linear form in all the labels. To learn an i.i.d. list of parity results $B$ one can therefore consume $H(B)$ perfect pairs per item asymptotically, by reading random linear checks on the list. Indeed the typical set has size at most $2^{m(H(B)+\epsilon)}$ for $m$ items with probability tending to one. With $m(H(B)+2\epsilon)$ independent uniform binary checks the probability of another typical string matching the true one is at most $2^{-m\epsilon}$ by a union bound. The same argument applied to complete labels of blocks of $j$ pairs gives net yield $j-H(\text{labels})$ per block by correcting all labels. We call this breeding. We can discard a branch instead of earning a negative yield.
3. A positive unassisted starting rate suffices for this accounting. For completeness, for a Bell distribution with $`H<1`$ one can use unassisted hashing. Pick a uniform symplectic transformation of the $2m$ labels, implemented by bilateral Clifford operations (symplectic elimination uses Hadamard, phase and CNOT gates, with the complex conjugate on Alice's side). Measure $k=\lceil m(H+2\epsilon)\rceil$ output bit labels, sacrificing those pairs. A fixed nonzero difference goes uniformly to all nonzero vectors, since a vector extends to a symplectic basis. The chance of all $k$ bits agreeing is $(2^{2m-k}-1)/(2^{2m}-1)\le 2^{-k}$. The same typical-set bound gives reliable correction of the remainder. In the grid examples the verifier finds a positive-probability class with largest Bell weight above 0.9 after at most 11 ordinary recurrences. Its entropy is bounded by $`h(0.9)+0.1\log_2 3<1`$. Section 3 also supplies a starting rate anywhere in the open region.

To remove the initial loan of ebits, use a fixed large number $J_0$ of equal batches. Make enough starting ebits for one batch from extra channel uses at the positive unassisted rate. A batch needs at most a constant number of ancillas per use, since the decision trees are finite. Allow slack for all typical counts and choose a strictly positive net rate, so that each batch replenishes the stock and yields surplus. First let the batch size tend to infinity at fixed $J_0$, then take $J_0$ arbitrarily large to make the seed overhead negligible. This is a family of achievable rates with fixed finite energy. There is no preshared entanglement or secret key.

For each flag and branch, use deterministic slightly reduced quotas of survivors and abort on shortage. The law of large numbers makes this event negligible. Analysis can first use perfect parity decoding on classical labels, since on every correctly decoded realization the Bell-label rules agree with the physical operations. The sum of failure probabilities for finitely many stages vanishes. Imperfect returned stocks add vanishing trace errors by contractivity. The honest output with this analysis approaches a fixed pure tensor of Bell pairs, including after averaging over public records. Any extension is then close to a product of that tensor with the external marginal, by projecting on the pure tensor and the gentle measurement bound. This includes the unused port, the thermal purifier and all public records. Measuring the final pairs yields uniform equal keys in the required trace-distance sense.

### 2.1 The explicit yields in (1)

For a relabeled distribution $p=(a,b',c,d')$ in order $00,01,10,11$, let

```math
 u=a+b',\quad v=c+d',\quad s=u^2+v^2,\quad f=2uv,\qquad
 h_0=h(a/u),\quad h_1=h(c/v).
```

Take zero-weight terms by continuity. Pair the inputs. Reading their bit parity destructively and accepting even leaves, with probability $s$, one pair distributed as

```math
 q=(a^2+b'^2,2ab',c^2+d'^2,2cd')/s.
```

This ordinary recurrence multiplies the subsequent rate by $s/2$.

Suppose instead that we learn this bit parity by compressed checks with perfect targets. Conditional on even, breeding both pairs gives

```math
 T=2-h(u^2/s)-2(u^2h_0+v^2h_1)/s .
```

Conditional on odd, read the first bit destructively. The other bit is now known and the surviving phase has average entropy $`(h_0+h_1)/2`$, giving $`G=1-(h_0+h_1)/2`$. Thus a two-pair terminal option, maximized over relabelings, is

```math
 V(p)=\max \frac{sT+fG-h(f)}2
     =1-H(p)+\max \frac{uv}{2}(h_0+h_1).
```

Only the three partitions into two classes matter. Write $`v_*=\max(0,V(q))`$.

Now take four inputs and call the bit parities in pairs of positions $12,34$ the two flags. There are two useful orders of checking. Put $e=s^2+f^2$.

* **Destructive total parity.** Read the XOR of the flags by using position 4 as target. For different flags, measure the parity of positions 1 and 2 onto position 2, leaving positions 1 and 3. The two surviving phase labels are $`Z_1+Z_2,Z_3+Z_4`$. This recovers the ordinary recurrence on each group and identifies the even one, worth $`v_*`$. For equal flags, read the first flag by compressed checks at conditional cost $h(s^2/e)$. Drop the both-odd case. Conditional on both even, the remaining three labels are the first three bits and the first three phases relative to the fourth. Let $`H_*`$ be their joint entropy conditional on both even. Explicitly, assign probability $`\prod_{i=1}^4 p_{X_i Z_i}/s^2`$ to each string with $`X_1=X_2,X_3=X_4`$, and merge phase strings differing by $1111$ at fixed bits. The rate is

```math
     Y_1=(2sfv_*+s^2(3-H_*)-e\,h(s^2/e))/4 .
```

* **Compressed total parity.** Learn the XOR by compressed checks. For equal flags, also learn their common value by compressed checks and use $T$ on each even group or $G$ on each odd one. These two check costs together are $H(s^2,f^2,2sf)$. For different flags, destructively check just group 12. If even, earn $`v_*`$ there and $G$ in group 34. If odd, drop group 12 and earn $T$ in group 34. This yields

```math
    Y_2=(sf(v_*+G+T)+2s^2T+2f^2G-H(s^2,f^2,2sf))/4 .
```

The verifier tries depths 0 through 5 of the ordinary recurrence, putting the largest and smallest weights together in the first bit class and the middle two together in the second. At each depth it may terminate with zero, $V,Y_1$ or $Y_2$, multiplied by the accumulated retention factors. It skips some options to save work. Any skipped rate can only weaken the certificate. Choosing a permutation or a terminal strategy separately in each bin is allowed because the channel parameters and bin labels are known. This is a finite menu of achievable protocols.

## 3. A power law up to the entanglement-breaking boundary

This argument is independent of the grid calculation. It uses the one-photon two-rail projection, a special case of [MLG's multirail construction](https://doi.org/10.1038/s41566-024-01595-9). On the attenuator, write $G_0=1+rb=x+\eta$. The channel is pure loss of transmissivity $\eta/G_0$ followed by quantum-limited amplification of gain $G_0$, by composition of the linear gains and Gaussian noises. Transmit a qubit encoded by $|10\rangle,|01\rangle$ entangled with a reference. Project the two outputs on total photon number one. The no-loss, no-added-photon contribution is $\eta/G_0^4$ times the input. Loss followed by creation of one photon gives $x(x-r)/G_0^4$ times the identity on the rails for a normalized input. Indeed a quantum-limited amplifier adds no photon on $j$ photons with probability $G_0^{-j-1}$, and adds one on vacuum with probability $`(G_0-1)/G_0^2`$.

Let $d_0=x(x-r)$. The success probability and the Bell fidelity are

```math
 P=(\eta+2d_0)/G_0^4\ge\eta/16,\qquad
 F=(\eta+d_0/2)/(\eta+2d_0).
```

There are two uses per trial. The same distillation rates transfer to the amplifier by just simulating the two uses in each trial. In detail, send half of a two-mode squeezed vacuum of local variance $\mu$ (vacuum one here) through the physical amplifier. Its blocks are $`\mu I,(\mu/\eta+(1/\eta-1)(2b+1))I,\sqrt{(\mu^2-1)/\eta}\,\mathrm{diag}(1,-1)`$. Use it for reverse teleportation with amplitude gain $\sqrt\eta$. The commuting measured quadratures are the difference of the input and sender positions and the sum of their momenta. After feedforward the resource contributes receiver position minus $\sqrt\eta$ times sender position and receiver momentum plus $\sqrt\eta$ times sender momentum. Their Gaussian noise variance is $r(2b+1)+2(\mu-\sqrt{\mu^2-1})$. This realizes precisely the desired attenuator with slightly higher $b$, as also follows from [Laurenza et al., Sec. 6](https://arxiv.org/abs/1712.06603). Choose finite $\mu$ arbitrarily large and repeat independently. Success probability and Bell fidelity converge, and any fixed finite recurrence followed by hashing is continuous at the target. This transfer only needs the honest marginal argument of Section 2.

Since $\eta-d_0=(1-x)(x+\eta)$ and $x+\eta\ge 1$, we have

```math
 \epsilon=2F-1=\frac{(1-x)(x+\eta)}{\eta+2d_0}\ \ge\ \frac{1-x}{3\eta}.
```

We show that any such Bell pair admits yield $\Omega(\epsilon^\alpha)$ with absolute constants. Randomly permute its three smaller weights to equalize them. On a Bell distribution written as

```math
 2p=(1+\epsilon,z,X,Y),\qquad Y=1-\epsilon-X-z ,
```

perform the ordinary recurrence of Section 2 and reorder so the weight from the product $XY$ is the next partner. Direct substitution gives

```math
 D_0=1+(\epsilon+z)^2,\quad
 \epsilon'=\frac{2(1-z)\epsilon}{D_0},\qquad
 (X',z')=\left(\frac{2(1+\epsilon)z}{D_0},\frac{2XY}{D_0}\right),\qquad
 \text{retained fraction}=D_0/4.                                  \tag{2}
```

At $\epsilon=0$, set

```math
 z_*=\frac{\sqrt{4\sqrt2-2}-\sqrt2}{2},\quad
 X_*=(1-z_*^2)/2,\quad Y_*=(1-z_*)^2/2,\quad D_*=1+z_*^2 .
```

This is a fixed point since $`D_*=\sqrt2(1-z_*)`$. The transverse multiplier is $\sqrt2$. In the $(X,z)$ plane the derivative matrix has rows

```math
 (0,\,2(1-z_*^2)/D_*^2),\qquad
 (2(Y_*-X_*)/D_*,-2(X_*+z_*^2)/D_*).
```

Its trace is $-1$ and determinant $2-\sqrt2$, so its eigenvalues are nonreal with modulus below one.

Here are details ensuring the exact exponent survives perturbations. One round on the equalized state at the boundary gives the other three doubled weights $(3/5,1/5,1/5)$. For all sufficiently small positive starting $\epsilon$, the two smaller values still coincide, and the normalized triple still has minimum below $`z_*`$ and maximum above $`X_*`$. Mix its three permutations to obtain precisely $`(X_*,Y_*,z_*)`$ times the new remaining mass in doubled units. Indeed the convex hull consists of triples of that sum with every coordinate at least the smaller value. The new excess $\epsilon_0$ is comparable to the original, and the retention is bounded below.

Use the Euclidean norm in real coordinates in which the derivative in the plane is a scaled rotation, obtained from the real and imaginary parts of an eigenvector. Write $\delta_i$ for distance in this norm from $`(X_*,z_*)`$. Smoothness gives $`\delta_{i+1}\le q \delta_i+C\epsilon_i`$, $`q<1`$, and $`\epsilon_{i+1}/\epsilon_i\ge\lambda>1`$ in a fixed neighborhood. Since $`\delta_0=O(\epsilon_0)`$, iteration gives $`\delta_i\le C'\epsilon_i`$ while in that neighborhood, by a geometric series. Choose a sufficiently small fixed positive stopping level so the bounds keep the trajectory inside until the first crossing at step $m$. Then $`\sum_{i<m}\epsilon_i=O(1)`$, and the sum of distances is bounded too. The logs of both the excess multiplier and the retained fraction differ from their boundary values by $`O(\delta_i+\epsilon_i)`$. Consequently

```math
 m\log\sqrt2=\log(1/\epsilon_0)+O(1),\qquad
 \prod_{i<m}(D_{0,i}/4)=\Theta(\epsilon_0^\alpha),\qquad
 \alpha=\frac{\log(4/D_*)}{\log\sqrt2}.
```

After crossing, equalize after every step. At $z=(1-\epsilon)/3$ the excess multiplier in (2) is strictly above one for $`0<\epsilon<1`$, by substitution. Uniformly many further rounds suffice from any fixed positive level to reach fidelity at least 0.9, when hashing gives a positive constant yield. This also handles large initial excess. Multiplying by $P/2$ proves the power law. For $b=\theta\eta/r$ at fixed $`0<\theta<1`$, the lower bound is a positive multiple of $\eta$. The PLOB expression expands to $(1-\theta+\theta\ln\theta)\eta/\ln2+o(\eta)$. At fixed $\eta$ near $x=1$, PLOB instead behaves as $(1-x)^2/(2\eta\ln2)$, leaving an exponent gap.

## 4. Global comparison with the one-mode Gaussian expressions

For this section only, use covariance units with vacuum one. Put $`k\in\{\eta,1/\eta\},\ d=|1-k|,\ w=2b+1,\ a=dw,\ \mathfrak h(y)=g((y-1)/2)`$. The benchmark is the nonnegative supremum of

```math
 R_k(V)=\log_2(k/d)-\mathfrak h(w)+
 \mathfrak h(p)+\mathfrak h(q)-\mathfrak h(B).
                                                        \tag{3}
```

Here $B$ is the symplectic eigenvalue of the output for a Gaussian input covariance $V$ and $p,q$ are those of the complementary output **including the purifier**. Formula (3) is the high-modulation coherent information minus the conditional coherent information. For the amplifier the high-modulation term is $+\log_2(k/(k-1))-\mathfrak h(w)$, fixing the sign by direct evaluation. The thermal specialization below gives the scalar optimizations in [Sec. II, Eqs. 13 and 16](https://arxiv.org/abs/2512.15502). We supply the reduction since general squeezing need not drop out at a fixed seed determinant.

To see the association, the difference of the two Holevo informations is the unconditional difference of entropies minus the conditional one. For a high-energy squeezed pair with local variance $\mu$, a Gaussian measurement with finite seed $V$ on the reference leaves an input with covariance
$\mu I-(\mu^2-1)Z(\mu I+V)^{-1}Z\to ZVZ$, $Z=\mathrm{diag}(1,-1)$. For the reverse direction of a physical channel of intensity $k_0$, conditioning on its output instead gives the reference covariance

```math
 \mu I-k_0(\mu^2-1)Z(k_0\mu I+|1-k_0|wI+V)^{-1}Z
 \longrightarrow Z(V+|1-k_0|wI)Z/k_0 .
```

The unused mode and purifier have limiting conditional diagonal blocks $`(|1-k_0|V+wI)/k_0,wI`$ up to reflections of the seed axes, and cross block $`\sqrt{(w^2-1)/k_0}\,Z`$ up to local rotations. Indeed one may diagonalize $V$ by rotation. In either quadrature the unused port after subtracting its input contribution using the observed output has environment coefficient of modulus $1/\sqrt{k_0}$, and measurement-noise coefficient of modulus $`\sqrt{|1-k_0|/k_0}`$. The Gaussian conditional covariance is the Schur complement, whose regression coefficient tends to precisely this input-canceling one with error $O(1/\mu)$. This gives the complementary spectrum for $k=1/k_0$. The unconditional difference follows from output variance $k_0\mu+O(1)$ (or $\mu$ in reverse), complementary eigenvalues $|1-k_0|\mu+O(1),w+o(1)$ and $\mathfrak h(t)=\log_2(et/2)+o(1)$. The comparison includes limits of the finite seeds, in particular noisy homodyne. No assertion about arbitrary simultaneous modulation and measurement limits is needed.

Write $P=\det V\ge1,\ T=\mathrm{tr} V\ge2\sqrt P$. The unused mode has diagonalized covariance $dV+kwI$ up to a reflection, and the purifier has covariance $wI$ with correlations $\sqrt{k(w^2-1)}Z$. Taking the determinant and the sum of the two diagonal-block determinants plus twice the cross-block determinant gives

```math
 B^2=k^2P+kaT+a^2,\qquad p^2q^2=a^2P+kaT+k^2,\qquad
 p^2+q^2=d^2P+kaT+a^2+2k .
```

These identities can also be read off from the characteristic polynomial of the covariance times the symplectic form. Using

```math
 \mathfrak h(y)=\tfrac12\int_0^1\log_2\frac{y^2-t^2}{1-t^2}\,dt
```

(by direct integration), the last three terms of (3) are one half the integral of the log of

```math
 \frac{(p^2-z)(q^2-z)}{(1-z)(B^2-z)}
 =1+\frac{a^2-k^2+(2k-1)z}{1-z}\frac{P-1}{B^2-z},
 \qquad z=t^2 .                                           \tag{4}
```

All comparison points have $`k>1/2`$. If the affine numerator is nonpositive throughout, a pure seed suffices. If it is nonnegative throughout, reducing $T$ at fixed $P$ suffices. Otherwise let $z_0$ be the crossing. Choose a thermal $V'=yI$ with $1\le y\le\sqrt P$ and the same value of $(P-1)/(B^2-z_0)$. Such a $y$ exists by continuity since at $\sqrt P$ the denominator can only be smaller. Then $B'^2\le B^2$. Away from the crossing, the ratio equals its crossing value times
$(B^2-z_0)/(B^2-z)$. Decreasing $B^2$ decreases this factor to the left of $z_0$ and increases it to the right. Both changes improve (4) pointwise. This proves thermal sufficiency for the comparison, without assuming independence of squeezing.

For a thermal seed $y\ge1$,

```math
 B=ky+a,\quad
 p,q=\frac{\sqrt{(dy+(k+1)w)^2-4k(w^2-1)}\ \pm(dy+(k-1)w)}2 .
```

Both complementary eigenvalues are nondecreasing (differentiate the square root), and $p\le dy+kw,\ q\le w$. On $[l,u]$ use the positive terms at $u$ and the subtracted entropy at $l$. For $y\ge M$, the integral formula or averaging $\log(y+t)$ on $[-1,1]$ gives

```math
 R_k(yI)\le\log_2\frac{k(dy+kw)}{d(ky+a-1)} .
```

Indeed $\mathfrak h(p)-\mathfrak h(B)\le\log_2(p/(B-1))$ by Jensen and a minimum bound. This last rational function is monotone with limit one, so testing $M$ against a positive target suffices for the tail. The verifier doubles $M$ and bisects the remaining compact interval until every piece is certified. Its sample lower values just witness the scale of the comparison. The finite list of strict inequalities, including the tail test and the selected grid menus, persists by continuity on a neighborhood of each point.

## 5. A separate comparison with two Fock levels at $(0.99,31)$

This section bounds **the Bell-twirled entanglement yield used to supply a key lower bound** in the cited Fock protocols. If a twirl is publicly recorded, the claim concerns distillers using the twirled marginal, as in those protocols. We do not bound protocols that use additional side information to undo a twirl, or secret key with a restricted eavesdropper. No part of the proof of (1) depends on this comparison.

Let $k$ be the physical intensity and $G$ the gain in a pure-loss-then-amplifier decomposition, $u=k/G$ its first transmissivity. Here

```math
 (k,G)=(99/100,131/100)\quad\text{or}\quad(100/99,131/99).
```

For input $|n\rangle$, the number $L_0$ lost is binomial $(n,1-u)$, and the number $J_0$ added conditional on $L_0=l$ is the sum of $n-l+1$ independent geometric counts of mean $G-1$ on $`\{0,1,\ldots\}`$. Write $P_n(l,j)$ for this joint law and $D_{nm}$ for the probability of output $m=n-l+j$. The isometry amplitudes are $\sqrt{P_n(l,j)}$ up to environment-only phases. Explicitly the factors squared are
$\binom nl(1-u)^l u^{n-l}$ and
$\binom{n-l+j}{j}(G-1)^j/G^{n-l+j+1}$.
These follow by binomial expansion for loss and the negative-binomial expansion of two-mode squeezing, or define the usual Kraus representation directly as in [MLG, supplementary material](https://arxiv.org/abs/2303.12867).

The two inputs are $n,n+g$, $g\ge1$, with prior weights $t,1-t$. Bob selects output doublets $m,m+g$ for a consecutive interval of at most $g$ nonnegative $m$'s. Define

```math
 A=D_{nm},\quad B=D_{n,m+g},\quad D'=D_{n+g,m},\quad E=D_{n+g,m+g},
 \quad C=\sum_{j-l=m-n}\sqrt{P_n(l,j)P_{n+g}(l,j)} .
```

The success weight is $W=t(A+B)+(1-t)(D'+E)$. In the twirled state only the positive-coherence Bell component can exceed one half. Its weight is

```math
 F=\frac{tA+(1-t)E+2\sqrt{t(1-t)}\,C}{2W}.
```

This follows by tracing the isometry and projecting onto the Bell basis. The off-diagonal term survives exactly for equal environment counts.

Define $J(z)=1-h((1+z)/2)$ on $0\le z\le1$. An upper bound per use from this doublet is $`WJ([2F-1]_+)`$. To see it, for $`F>1/2`$ compare with the Bell distribution having mass $1/2$ there and the remaining half proportional to the remaining weights. This is separable, since a distribution with all weights at most $1/2$ is a convex combination of equal two-Bell mixtures, each locally equivalent to a dephased Bell pair. Their relative entropy gives exactly $J(2F-1)$. For $F\le1/2$ the state itself is separable. Use the same classical flags for the comparison, and tensor the comparators across uses. Relative entropy decreases under LOCC. The test for $m_0$ ideal output ebits accepts separable states with probability at most $2^{-m_0}$, while a high-fidelity protocol passes with probability $1-o(1)$. Binary relative entropy then gives at least $(1-o(1))m_0-1$, proving the bound even for joint distillation. This is the relative entropy method of [Vedral & Plenio](https://arxiv.org/abs/quant-ph/9707035).

Set $`L_1=\sqrt{AE},\,L_2=\sqrt{BD'}`$. The following bound eliminates the continuous prior entirely:

```math
 W J([2F-1]_+)\ \le\
 (L_1+L_2)\,J\left(\frac{[C-L_2]_+}{L_1+L_2}\right)
 \ \le\ C.                                                \tag{5}
```

In fact $`W\ge 2\sqrt{t(1-t)}(L_1+L_2)`$ by AM–GM and $W(2F-1)\le 2\sqrt{t(1-t)}(C-L_2)$. For fixed numerator $a\ge0$, $yJ(a/y)$ decreases with $y$ by convexity and $J(0)=0$. Now use $2\sqrt{t(1-t)}\le1$ and $J(z)\le z$. All zero denominators are disposable zero-weight cases. For numerical bounds use

```math
 J(z)\le P_6(z)=z^2(723+121z^2+156z^4)/1000 .
```

Indeed the series coefficients of $z^{2j}$ are $1/((2j)(2j-1)\ln2)$, positive with sum one. Move the tail to degree six and round the first two coefficients upward, compensating at degree six.

### 5.1 Every gap for $0\le n\le64$

For $g\ge40$, summing $C$ over all $m$ is bounded by the classical affinity of the two full count laws. Put
$R(z)=1/(G-(G-1)z)$, $\phi(z)=(1-u)z+uR(z)$.
The generating function of $`L_0+J_0`$ is $R(z)\phi(z)^n$. By Cauchy–Schwarz with opposite exponential weights, the square of the affinity is at most

```math
 R(z)R(1/z)[\phi(z)\phi(1/z)]^{64}\phi(1/z)^{40}<0.09
 \quad (z=5/4).
```

For $m\ge160$, summing $C$ gives at most the square root of the probability of output at least 160 on input $n$. Its square is bounded by $`R(y)(1-u+uyR(y))^{64}/y^{160}<10^{-10}`$ at $y=3/2$. Both tests use exact fractions.

The remaining enumeration uses integer coefficients. Write $s_0=100$ or $99$ respectively, $`a_0=131-9900/s_0,\ b_0=131-s_0`$. Let

```math
 B_g(n,m)=[X^nY^m]\big((1-a_0X)(1-b_0Y)-9900XY\big)^{-g-1}.
```

Expanding first in $9900XY$ gives

```math
 B_g(n,m)=\binom{n+g}g\sum_i
 \binom ni\binom{m+g}{i+g}a_0^{n-i}b_0^{m-i}9900^i ,
```

where $0\le i\le\min(n,m)$. Substitution of the count probabilities with $i=n-l$ yields

```math
 D_{nm}=\frac{s_0 B_0(n,m)}{131^{n+m+1}},\qquad
 C=\frac{s_0 B_g(n,m)}{131^{n+m+g+1}}
       \sqrt{\frac{9900^g}{\binom{n+g}g\binom{m+g}g}} .
```

For example the two binomial factors in the coherence are the square root of
$\binom ni\binom mi\binom{n+g}{i+g}\binom{m+g}{i+g}$. Differentiating the generating series in $X$ gives the row recurrence in the code. The three radicals $`L_1,L_2,C`$ share the same scale factor $s_0/131^{n+m+g+1}$. Integer square roots round the numerator of the argument in (5) up, its denominator down, and the prefactor up. The verifier sums over every sliding window of length $g$ (shorter windows cannot increase a sum of nonnegative weights). The maximum including the output tail is below 0.297 for both channels at $`1\le g<40`$.

### 5.2 Uniform large- $n$ comparison

Let $`a=2G-1-k>0,\ \sigma=\sqrt{ka}`$. Along any subsequence take a further one with $`g/(\sigma\sqrt n)\to t\in[0,\infty]`$. For $t=\infty$ the lost counts alone separate the laws because their means differ by $(1-u)g$ and their variances are $O(n+g)$. Splitting at the midpoint and using Chebyshev and Cauchy–Schwarz shows that the affinity tends to zero.

For finite $t$, the counts are a sum of $n$ i.i.d. vectors plus a single independent $(0,\mathrm{Geom})$. Each summand is $(1,0)$ with probability $1-u$, otherwise $(0,\mathrm{Geom})$, with geometric mean $G-1$. Write $\mu,\Sigma$ for its mean and covariance. In the coordinates $`(L_0,J_0+(G-1)L_0)`$ for a single summand the covariance is diagonal with entries $u(1-u),uG(G-1)$, and the means are $1-u,G-1$. Hence

```math
 \mu^\top\Sigma^{-1}\mu=a/k,\qquad
 \mathrm{Var}(J_0-L_0)\text{ per summand}=ka .
```

We give the limiting argument to make the uniformity over cutoffs precise. On the unit-square lattice cells rescaled by $1/\sqrt n$ and centered at $n\mu$, the constant densities with cell masses $`P_n,P_{n+g}`$ converge in $L^1$ to the normal densities of common covariance $\Sigma$ and means $0,t\sigma\mu$. Indeed the characteristic function of one summand has modulus strictly less than one on $[-\pi,\pi]^2$ away from zero since the support contains $(0,0),(1,0),(0,1)$. Near zero its centered expansion is $1-\xi^\top\Sigma\xi/2+O(|\xi|^3)$, giving a Gaussian integrable majorant after scaling by $1/\sqrt n$ and taking $n$ powers. The additional geometric factor tends to one. Fourier inversion and dominated convergence give uniform local convergence of the rescaled masses, and bounded second moments of the rescaled counts control tails. This also proves the one-dimensional version for the difference $`J_0-L_0`$. For affinities one can use lattice coordinates $(l,j-l)$ from the outset, an invertible integer change of determinant one. Products of square roots converge in $L^1$ by $(\sqrt a-\sqrt b)^2\le|a-b|$ and Cauchy–Schwarz. Marginalizing out $l$ then gives the asserted one-dimensional convergence for the coherence.

In the common output coordinate

```math
 y=\frac{m-kn+(1-k)g/2}{\sigma\sqrt n},
```

the two diagonal densities $A,E$ tend to unit normals centered oppositely at distances $|1-k|t/2$ from zero. For $B,D'$ the distances are $(1+k)t/2$. The geometric mean of the two joint normal densities above is their midpoint normal times $\exp(-t^2\sigma^2\mu^\top\Sigma^{-1}\mu/8)$, by completing the square. Thus, writing $\varphi$ for the standard normal density, the limits of $`L_1,L_2,C`$ as densities are respectively

```math
 \varphi(y)e^{-(1-k)^2t^2/8},\quad
 \varphi(y)e^{-(1+k)^2t^2/8},\quad
 \varphi(y)e^{-a^2t^2/8}.
```

The same $L^1$ convergence holds for the right side of (5) with $P_6$ in place of $J$. The homogeneous expression with argument clipped to $[0,1]$ is Lipschitz in the three nonnegative inputs, since $P_6$ and its derivative are bounded there. An interval of scaled length tending to $t$ has at most the centered normal mass in the limit, uniformly over its position. Dropping a factor $e^{-(1-k)^2t^2/8}\le1$ gives the upper envelope

```math
 \left(\int_0^t \frac{e^{-v^2/8}}{\sqrt{2\pi}}\,dv\right)
 (1+V)P_6\left(\frac{U-V}{1+V}\right),\qquad
 U=e^{-(a^2-(1-k)^2)t^2/8},\quad V=e^{-kt^2/2}.
```

Here $0\le V\le U\le1$. For $t\ge6$ use $P_6(z)\le z$ and $U(6)$. On each interval of length 0.01 up to 6, bound the integral at the right endpoint by the degree-40 Taylor polynomial in $v^2/8$ for the exponential, use $U$ at the left and $V$ at the right. Each term $(U-V)^{2j}/(1+V)^{2j-1}$ is monotone in the needed directions. The two certified envelopes are below 0.292. The subsequence argument proves the limsup claim, without specifying how soon that asymptotic bound holds.

## 6. Reproduction and limitations

Run `python3 verify_all.py` in the delivery directory. The companion transcript is standard output verbatim. The script uses only Python integers and standard-library rational arithmetic. The certificate checks the numerical inequalities and several algebraic identities. The LOCC construction, convergence and security arguments above are mathematical parts of the proof.

* The grid bins use harmonics 1 through 14. The omitted coefficient sum for $x\ge0.3$ is bounded by $`e^{-0.15\pi\,15^2}/(1-e^{-0.15\pi\,31})<10^{-44}`$. The folding and integration error is covered by the explicit $10^{-32}$ padding. The negative control requires a false claim about this particular certified rate to fail, independently of what the true capacity might be.
* Intervals have scale $10^{32}$. Products, quotients and square roots round outwards. Machin's identity for $\pi$ uses alternating arctangent series. Sine uses range reduction to $[0,\pi/2]$ and a Taylor remainder. For $\exp(-x)$ the code reduces by 256, uses order 32 and squares eight times. For logs, normalize to $[1,2]$, then use $2\mathrm{atanh}((z-1)/(z+1))$ through power 65. In units of the fixed scale the rounded-down argument loses less than one, the squared argument less than two, and each successive odd power less than four since the squared argument is at most $1/9$. Thus 400 units cover the sum of division and power errors including the factor two and the geometric tail. The code rejects optimized execution. The independent polynomial calculation in Section 5 uses a coarser scale with explicit upward rounding.
* The four-pair entropy is checked by a second enumeration on an asymmetric rational distribution. In the rate calculation the five grouped phase weights for each pair of bit classes are just the eight complementary pairs of four-bit phase strings, with multiplicities $1,2,1,2,2$. The retained qubits are regrouped across independent occurrences of the same class. No rare flag has been assigned a rate without its occurrence probability.

Thus the strict rates are achieved by two-way protocols within the stated adversary and energy model. The remaining issue is to match achievable rates to an upper bound for unrestricted adaptive private key. The large separation from the single-mode Gaussian benchmark at the third point does not close the gap to PLOB.

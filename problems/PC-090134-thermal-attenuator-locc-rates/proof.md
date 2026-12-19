# LOCC rates for thermal attenuation — partial results for PC-90134

## Results and scope

Write $\nu=(1-\eta)n$, $c=\nu/\eta$, and $\Delta=1-c$. Thus $n$ is the **bath** mean, $\nu$ is the output mean on vacuum, and $`0<c<1`$. Denote the proposed PLOB value in qubits per use by $U$ and put $B=U\ln 2$. Write $`Q=Q_2(\mathcal L_{\eta,n})`$. The results are as follows.

1. **Finite codes for distribution, asymptotic LOCC distillation.** At $\eta=n=1/2$,

```math
   0.006887 < Q \le 1-\tfrac32\log_2(3/2)=0.122556\ldots .
```

   For $n=1$ the construction improves every reported value in the last column of [Barber and Pirandola, Table I](https://arxiv.org/pdf/2609.27792v2#page=7). The largest transmitted Fock number is 22. See §§1–3 and Appendix A.
2. **A uniform bound at the entanglement-breaking boundary.** With $\gamma=3.82637782264\ldots$ specified in §4,

```math
   Q\ \ge\ \frac{\eta\Delta^\gamma}{270},
   \qquad \frac Q U\ \ge\ \frac{\ln 2}{135}\Delta^{\gamma-2}.
```

   The proof uses a recurrence with a fixed distribution of the three types of Bell error. The exponent is for the protocol. Optimality of that exponent is unknown.
3. **A sharp limitation of a published distribution procedure.** For the unfiltered two-Fock-level preparation, number-pair projection and Bell twirl of [Barber and Pirandola, §II](https://arxiv.org/pdf/2609.27792v2), even arbitrary subsequent joint LOCC distillation gives only $O((\eta\Delta)^2)$ for $\eta\le 1/2$, uniformly in the input photon numbers, amplitudes, and chosen number pairs. For each fixed $`0<c<1`$ the order $\Theta_c(\eta^2)$ is attainable within that procedure, whereas $Q=\Theta_c(\eta)$ as $\eta\downarrow0$. One diagonal filter before twirling restores linear order even with a vacuum and one-photon input. This converse applies only to the restricted procedure. See §5.
4. **Uniform approach to PLOB.** For $`0<c\le 1/2`$,

```math
   0\le (U-Q)\ln 2\le \eta c\,[2\ln(1/c)+11].
```

   Consequently $Q/U\to1$ whenever $c\to0$, without any restriction on how fast $\eta$ tends to zero. This includes paths where the usual reverse coherent information benchmark is identically zero eventually. Section 6 extracts the estimate from the conditional multi-rail hashing strategy of [Mele, Lami and Giovannetti, Supplement, S17 and S20](https://arxiv.org/pdf/2303.12867v4).

These results leave the [universal equality in PC-90134](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90134) open. The numbers in the comparison are **reported achievable rates**, with no claim about the supremum over all encodings or all searches in the cited papers. The comparison at $n=1$ uses the actual tabulated points. At the calibration point the proposal gives $`>0.00303`$ and the green point in [Figure 2, upper right](https://arxiv.org/pdf/2609.27792v2#page=3) reads approximately $0.00554$ (plot ordinate $(326.409426-323.996026)/(367.566922-323.996026)$ times $0.1$). Only our own bounds are certified here. No interpolation of a plot is used in a proof.

| $\eta$ | $n$ | Table I, column $R$ | Our strict lower bound, qubits/use |
|---:|---:|---:|---:|
| .50 | .5 | — | .006887 |
| .55 | 1 | .00007 | .000103 |
| .57 | 1 | .00025 | .000426 |
| .59 | 1 | .00074 | .001095 |
| .61 | 1 | .00169 | .002375 |
| .63 | 1 | .00318 | .004566 |
| .65 | 1 | .00627 | .009720 |
| .67 | 1 | .01134 | .015950 |
| .69 | 1 | .01868 | .025390 |
| .71 | 1 | .03001 | .035751 |
| .73 | 1 | .04469 | .050483 |
| .75 | 1 | .06582 | .076321 |
| .77 | 1 | .09355 | .102545 |

### Context and conventions

[Pirandola, Laurenza, Ottaviani and Banchi, Eqs. (23)–(25)](https://arxiv.org/pdf/1510.08863v9) give the converse and the reverse coherent information benchmark. [Barber and Pirandola, Theorem 1 and §IV](https://arxiv.org/pdf/2610.26783v2) report attainability with completely PPT-preserving operations. [Pirandola, §§V and VII](https://arxiv.org/pdf/2612.25094v1) distinguishes unassisted and two-way rates. The more recent reduction in [Pirandola, Barber, Banchi and Spedalieri, Corollary 5](https://arxiv.org/pdf/2612.27191) still requires evaluating two-way distillable entanglement. None of those achievability claims is used to supply an LOCC step here.

$H,h$ denote Shannon and binary entropy in bits. Natural logarithms and entropies in nats are used where indicated. All rates refer to unconditional outputs. We first explain why the optical calculations can be made exactly.

## 1. Channel identities and the converse

Put $G=1+\nu$, $t=\eta/G$. One realization uses vacuum loss of transmissivity $t$ followed by vacuum amplification of gain $G$. Another uses vacuum amplification of gain $\eta/(\eta-\nu)$ followed by vacuum loss of transmissivity $\tau=\eta-\nu$. Indeed, on the characteristic function $\mathrm{Tr}(\rho \exp(z a^\dagger-\bar z a))$ the stated channel scales the argument by $\sqrt\eta$ and multiplies by $`\exp[-(1-\eta+2\nu)|z|^2/2]`$. This follows by commuting the independent modes and evaluating the thermal characteristic function, for example by integrating coherent states with complex Gaussian variance $n$ (the number probabilities follow by radial integration). Vacuum loss or gain $u$ respectively scales by $\sqrt u$ and contributes $`\exp(-|1-u|\,|z|^2/2)`$ by the beam splitter or two-mode squeezer. Composition gives both identities. Weyl characteristic functions determine the state by Fourier inversion of the position-space kernel.

In the number basis the loss and gain isometries on $|i\rangle$ have terms

```math
\sqrt{\binom{i}{l}(1-t)^l t^{i-l}}\,|i-l,l\rangle,\qquad
\sqrt{\binom{i+h}{h}(G-1)^h/G^{i+h+1}}\,|i+h,h\rangle ,
```

summed over $0\le l\le i$ and $h\ge0$, respectively. Environment phases can be absorbed into its basis. The first expansion is the binomial expansion of the transformed creation operator. For the second, the squeezed vacuum has amplitudes $G^{-1/2}(1-1/G)^{h/2}$ on $|h,h\rangle$ by the transformed annihilation equations. Applying $`(\sqrt G\,a^\dagger-\sqrt{G-1}\,e)/\sqrt{i+1}`$ gives the displayed coefficients at $i+1$ by induction.

For completeness, replacing the bath by the thermal law of mean $`n_*=\eta/(1-\eta)`$ gives an entanglement-breaking channel. It measures the coherent-state POVM $`|\alpha\rangle\langle\alpha|\,d^2\alpha/\pi`$ and prepares $`|\sqrt\eta\,\alpha\rangle`$. Its characteristic multiplier is $`\exp[-(1+\eta)|z|^2/2]`$ by Gaussian integration (check on coherent inputs, whose projectors span by power-series expansion). Fix any adaptive protocol. Given the list of bath photon numbers, the final target overlap is a number in $[0,1]$ independent of which bath law generated the list. Under replacement its mean is at most $1/K$ by separability and Cauchy–Schwarz on product vectors. For the true mean $f$, classical relative entropy contraction under this binary randomized test gives

```math
m\,D_{\rm nat}(\mathrm{geom}(n)\Vert\mathrm{geom}(n_*))\ \ge\ f\ln K-\ln 2 .
```

Here and below this contraction follows by the log-sum inequality. Substitution gives exactly $B$ per mode, and $f\to1$ proves the converse without an input cutoff. Differentiating in $c$ and using $B(1)=0$ at fixed $\eta$ gives

```math
 B=\eta\int_c^1\frac{\ln(1+(1-\eta)(1-x)/x)}{1-\eta}\,dx,\qquad
 \eta\Delta^2/2\le B\le\eta\Delta^2/(2c).                       \tag{1}
```

For the bounds, the integrand lies between $-\ln x\ge1-x$ and $(1-x)/x$ by concavity of the logarithm and $\ln(1+y)\le y$.

## 2. The finite distribution code

Each entry in Appendix A specifies a real eight-vector $a$, followed by two or three triples $`(b_j,k_j,f_j)`$ in order starting at $j=0$. The vector indices are $4r+s$, $r=0,1$, $`0\le s<4`$. Prepare locally

```math
 \|a\|^{-1}\sum_{r,s}a_{4r+s}|r\rangle_A|1+3r+6s\rangle
```

and send the second register once. Bob's retained Kraus operators are

```math
 M_j=10^{-5}\sum_{y,h}(b_j)_{4y+h}|y\rangle\langle j+3y+6h|
 \quad(y=0,1,\ 0\le h<4).
```

All rows have disjoint supports, even across outcomes, and their squared integer norms are at most $10^{10}$. Add the square root of the remaining effect as a failure branch and discard it. Coherent superpositions on both sides of the channel allow the two Bell errors of bit-flip type to have different probabilities. This extends the two-number preparation and measurement of [Barber and Pirandola, Eqs. (6)–(10) and Appendix A](https://arxiv.org/pdf/2609.27792v2).

Use labels $i=(x,z)\in\mathbb F_2^2$, in order $00,01,10,11$, for $(I\otimes X^x Z^z)|\Phi^+\rangle$. Random matching Pauli operations dephase in this basis. For each $j,x,z$, form a sparse array

```math
 W_{1+3r+6s,\ j+3(r\oplus x)+6h}
   =(-1)^{rz}a_{4r+s}(b_j)_{4(r\oplus x)+h}
```

and set the unnormalized mass to

```math
 \frac{\sum_{i,m,i',m'} W_{i,m}W_{i',m'}\,
 \langle m|\mathcal L(|i\rangle\langle i'|)|m'\rangle}
 {2\|a\|^2\,10^{10}}.                                        \tag{2}
```

This is just the squared Bell projection with the channel applied. The kernel vanishes unless $i-i'=m-m'$. Otherwise sum products of the two loss amplitudes and the two gain amplitudes in §1 with the **same** $l$ and the **same** addition $m-i+l$ on the two sides. The sum is finite for every entry. There is no approximation of the bath tail. Call the sum of the four masses $w_j$ and their normalized law $p_j$.

### Recurrence

Any permutation of four Bell labels is local up to shared randomness. Pauli translations and conjugate bilateral Cliffords implement the affine group of order 24. Arrange weights as $(A,b,d,e)$ with $A$ largest, $b$ smallest. Apply bilateral controlled-NOT from one copy to a second, read the target locally in the computational basis, and keep the first if the readings agree. On labels this maps $`x_2\mapsto x_1+x_2`$, $`z_1\mapsto z_1+z_2`$, with other bits unchanged. Hence

```math
 s=(A+b)^2+(d+e)^2,\qquad q=(A^2+b^2,2Ab,d^2+e^2,2de)/s.       \tag{3}
```

The multiplicative yield is $s/2$. This uses the familiar greedy recurrence, as in [Abdelhadi et al., §3.3.2](https://arxiv.org/pdf/2410.22295). The code orders the two remaining weights increasingly. In (3), the two terms $d,e$ can be interchanged without changing the output law. Apply (3) $k_j$ times, each time re-pooling successes. Use the four-copy finish below for $f_j=1$ and the direct one-pair finish for $f_j=0$.

## 3. A finite distillation calculation

We detail all costs because a hashing gain computed with free shared pairs would change this comparison. The ingredients are related to [Bennett et al., §§3.2.1–3.2.4](https://arxiv.org/pdf/quant-ph/9604024v2), [Vollbrecht and Verstraete](https://arxiv.org/abs/quant-ph/0404111) and [Barber and Pirandola's parity-check search](https://arxiv.org/abs/2608.13644). We specify a fixed tree and do not require a lookahead optimum.

### Logical Bell labels

For $l$ pairs write $`[u,v]=\sum_i(x_i z'_i+z_i x'_i)`$ over $\mathbb F_2$. This is Pauli commutation. A local bilateral Pauli check in direction $d\ne0$ reveals $[u,d]$, consumes one pair, and leaves a label in the corresponding affine hyperplane modulo $\langle d\rangle$. To see this, use a Clifford on Bob and its complex conjugate on Alice. This keeps the ideal pair tensor fixed and conjugates Bob's Pauli. Single-qubit rotations and CNOTs reduce any nonidentity Pauli string to a single $Z$. Measuring that pair reads its $x$ bit by comparison and deletes its $z$ bit. Commuting independent checks can be reduced successively, clearing the measured $Z$ factor from other checks by adding the first check. The surviving symplectic form on a zero syndrome is the induced form on the quotient. Coordinate choices can always be tracked in classical software.

A fresh ebit permits the alternative of reading the same parity with no change of label. In the reduced basis, use bilateral CNOT onto the clean pair and measure it. Reversing the basis change restores the data. This works for any binary linear form since the symplectic form is nondegenerate. Consequently any finite-valued function consisting of linear bits of the label can be learned across independent blocks at a cost of its Shannon entropy in ebits per block, also conditionally on known classical data. Indeed, on $N$ blocks randomly hash those bits to $\lceil N(H+\epsilon)\rceil$ linear bits. With high probability the string belongs to the conditional typical set of size at most $2^{N(H+\epsilon/2)}$ by the law of large numbers. Each competing string collides with probability $2^{-\lceil N(H+\epsilon)\rceil}$. A union bound suffices. This argument also learns the final residual labels, which can then be corrected. Costs below are net of consumed clean pairs.

### The direct finish $J_l(p)$, $l=1,2$

Fix one direction $d$ and set

```math
 u_s=\Pr([i,d]=s),\qquad
 E_s=\sum_{\{i,i+d\}:\ [i,d]=s}(p_i+p_{i+d})
             h\!\left(\frac{p_i}{p_i+p_{i+d}}\right).
```

Count unordered orbits once. The entropy of the deleted coordinate conditional on the syndrome and orbit is $`E_s/u_s`$. We use strictly positive laws. Start with $`(u,v)=(u_0,u_1)`$ and set

```math
 L=\sum_{\text{four levels}}\frac{uv}{u+v},\qquad
 (u,v)\longleftarrow\frac{(u^2,v^2)}{2(u+v)}
 \quad\text{after each summand}.
```

An achievable yield per block, with a discard option, is

```math
 J_l(p)=\left[l-H(p)+
 \max_{d\ne0}\frac{L}{2}\left(\frac{E_0}{u_0}+\frac{E_1}{u_1}\right)\right]_+ .  \tag{4}
```

In fact, start with singleton groups carrying a common syndrome within each group. Pair independent groups and learn the XOR of the two syndromes by clean-pair hashing. Equal groups merge for the next level. Their masses per initial block are precisely the updated $u,v$. Unequal groups occur at frequency $uv/(u+v)$ per initial block. In those groups the first syndrome is conditionally fair by symmetry. Read that syndrome destructively on one designated block of the first group, learning both groups' syndromes. Remove these groups from the tree, keeping all residual pairs for final correction. The conditional entropy of this fair bit is one, exactly the cost of the lost pair. Moreover the discarded conjugate coordinate never needs to be learned. Conditional on the syndromes the individual labels are independent with the respective conditional laws, since the grouping decisions depend only on syndromes. The deleted entropy therefore averages $`(E_0/u_0+E_1/u_1)/2`$ per unequal event even after the orbits are revealed. At the end hash all residual labels given the transcript. By the entropy chain rule the sum of clean-pair costs and lost pairs equals the original entropy less just the deleted entropy. This proves (4). One can sort surviving groups by their known histories or use disjoint pools of independent copies at each level. For a merged group its internal comparisons all reported equality.

### Four-copy finish $`J_4^*(p)`$

Use the ordering of (3). On four pairs measure the parity of all four $x$ bits locally by one destructive check $Z^{\otimes4}$.

* If odd, measure $`Z_1 Z_2`$ as a second check. Exactly one of the two disjoint pairs of positions has even bit parity. Keep only its logical pair, of law $q$ in (3). Indeed the two checks span $`Z_1 Z_2,Z_3 Z_4`$, so the quotient gives precisely the two ordinary recurrence outputs. Their original inputs were independent.
* If even, measure $X^{\otimes4}$, which commutes with the first check. Discard the odd result of this second test. On double success the four labels XOR to zero and are identified modulo simultaneous translation of all four. A complete representative is $(0,i,j,i+j)$. The 16 masses are

```math
  R_{ij}=\sum_k p_k p_{k+i}p_{k+j}p_{k+i+j},\qquad V=\sum_{i,j} R_{ij}.
```

  The induced form is $[i,j']+[j,i']$, by substitution of the representatives. Use this cross pairing in (4) on the two surviving pairs.

The resulting yield **per input pair** is

```math
 J_4^*(p)=\frac{VJ_2(R/V)+2s(1-s)J_1(q)}4 .                   \tag{5}
```

The total rate is the sum over $j$ of $w_j$ times the product of the $k_j$ factors $s/2$ times the selected finish. At the half/half point, for example, the two branch probabilities are approximately $0.2370641$ and $0.0910226$. After respectively one and two recurrence steps, their contributions including (5) are about $0.00578149$ and $0.00110570$.

### Removing the seed and fixing the output

Ordinary Bell hashing at $`1-H(p)>0`$ can be done without a seed. On an $N$-pair string use successive random nonzero check directions on the remaining pairs. For any two differing current strings the chance of equal syndromes is at most $1/2$ by nondegeneracy. Strings that coalesce in the quotient no longer matter. The same typical-set union bound as above therefore proves the rate with destructive checks. Section 4 gives a seed-free positive rate for every channel here by recurrence followed by this hashing.

For any strictly positive net rate from (4) or (5), first use that seed-free procedure to make a supply for one batch. A batch of $N$ uses needs at most $C N$ clean pairs for a fixed finite $C$ if all parity hashes are capped by the uncompressed lengths. Run a fixed number $T$ of such batches, restoring the reserve from each batch's output. Choose small fixed slacks so each batch gives positive net output. The initial cost is $O(N)$ uses, hence an arbitrarily small fraction by choice of $T$. For fixed $T$ the error goes to zero by contractivity and the triangle inequality, replacing each imperfect reserve by an ideal one in turn. This proves the stated supremum rates with no initial shared entanglement.

Throughout, use fixed quotas just below the expected fractions at each positive-probability split and discard excess. For fixed parameters there are finitely many splits, so shortage probability tends to zero by concentration, also conditional on earlier successful stages. Hash decoding errors can be charged by comparison with a transcript of true values. On failure or shortage supply dummy registers of exactly the prescribed size. Joint fidelity tends to one unconditionally. Integer rounding, padding unused channel calls, and then making the rate slacks arbitrarily small give the required liminf for all block lengths.

## 4. A uniform near-threshold lower bound

We first prove that a qubit Bell mixture with largest weight $`F=(1+r)/2>1/2`$ can yield at least

```math
                         \tfrac15 r^\gamma                         \tag{6}
```

ebits per copy. Define

```math
 a=\frac{\sqrt{4\sqrt 2-2}-\sqrt 2}{2},\quad D=1+a^2,\quad
 d=2a/D,\quad b=1-a-d,\qquad
 \gamma=2\log_2(4/D).
```

The three error proportions $(a,b,d)$ are approximately $(.24904,.28197,.46899)$. They sum to one and $D=\sqrt2(1-a)$, $b=D^2/4$. For clarity, these variables are independent of the code vectors in §2.

Random permutations of the three errors first make them uniform. A recurrence (3) with error proportions $(x,y,z)$, using $x$ alongside $F$, has

```math
 s_x(r)=\frac{1+(x+(1-x)r)^2}{2},\qquad
 R_x(r)=r\,\frac{1-x+xr}{s_x(r)}
```

as success probability and output excess $2F'-1$. The new error proportions before normalization, up to order, are

```math
 (2yz,\ y^2+z^2,\ 2x(1+r)/(1-r)).
```

For $(x,y,z)=(a,b,d)$ at $r=0$ these normalize to $(a,b,d)$ since $2bd=aD$, $2a=dD$ and the sum is $D$. At positive $r$ only the largest entry increases before normalization. Thus the largest normalized error is at least $d$ and the smallest at most $a$. The same holds after the initial uniform round because its proportions at $r=0$ are $(1/5,1/5,3/5)$. One may always restore the exact shape $(a,b,d)$ by random permutations. Indeed the simplex cut by the old minimum and maximum in each coordinate has only permutations of the old vector as vertices (two bounds must be active). This proves the mixing assertion directly. The pure case $r=1$ needs no action.

For this fixed shape, $`R_a(r)>r`$ for $`0<r<1`$ because $1-a+ar-s_a(r)$ is concave, positive at zero and zero at one. The gain at zero is $\sqrt2$ and the pair factor is $D/4$, giving the exponent in (6). Here are details certifying the prefactor. Put

```math
 G_x(r)=\tfrac12 s_x(r)\big((1-x+xr)/s_x(r)\big)^\gamma .
```

For $x=a$ or $1/3$ its minimum on any interval is at an endpoint. In the variable $t=x+(1-x)r$, the derivative of $\ln G_x$ has the sign of

```math
 \gamma x+(2-\gamma)x t^2-2(\gamma-1)(1-2x)t,
```

a decreasing function. Now $G_a(0)=1$ and $`G_a(.15)>1`$. Also $G_{1/3}(1)=1/2$ and $`G_{1/3}(0)=(5/18)(6/5)^\gamma>1/2`$ (already true at exponent $7/2$). Thus the first round costs at most a factor two in units of $r^\gamma$, and the fixed-shape rounds up to $.15$ do not decrease the normalized yield.

For $.15\le r\le1$ the remaining finite inequality is

```math
 \max_{0\le k\le8}
 \left(\prod_{i<k}\frac{s_a(r_i)}2\right)
 [1-h((1+r_k)/2)-(1-r_k)H(a,b,d)/2]_+
 \ \ge\ .4 r^\gamma,\qquad r_0=r,\quad r_{i+1}=R_a(r_i).      \tag{7}
```

The bracket is just hashing. All terms on the left increase with $r$. For $R_a$ this follows on differentiating, since with $t=a+(1-a)r$ the numerator of its derivative up to a positive constant is
$(1-a+2ar)(1+t^2)-2r(1-a+ar)(1-a)t$.
It is positive using $1+t^2\ge 2t$, $r\le1$ and $1-a+ar\le1$. The verifier evaluates a lower bound for the left side at $j/2000$ and an upper bound for the right side at $(j+1)/2000$ for $`300\le j<2000`$. The smallest certified base-two log ratio exceeds $.006$. It may skip some $k$ since one witness suffices. This proves (7), and hence (6). In comparison, resetting to the uniform error law every round gives small- $r$ gain $6/5$ with pair factor $5/18$, or exponent $`\ln(18/5)/\ln(6/5)>7`$ for reaching a fixed hashing threshold. This follows by summing the $O(r_i)$ errors in the logarithms up to a small fixed cutoff, where growth is geometric. The fixed-shape estimate quantifies a recurrence strategy and makes no claim of beating every adaptive permutation strategy.

To apply (6), prepare one photon maximally entangled between two rails and a local reference qubit. Keep total received number one. By §1, one survivor and no addition gives an ideal Bell pair with mass $t/G^3$. Total loss followed by one addition gives the maximally mixed two-qubit state with mass $2(1-t)\nu/G^3$. These alternatives have orthogonal environment flags, hence

```math
 p=\frac{\eta(1+2c(G-\eta))}{G^4},\qquad
 r=\frac{1-c(G-\eta)}{1+2c(G-\eta)}
   =\frac{\Delta G}{1+2c(G-\eta)}.
```

Consequently

```math
 Q\ge\frac{p r^\gamma}{10}
  =\frac{\eta\Delta^\gamma}{10 G^{4-\gamma}(1+2c(G-\eta))^{\gamma-1}}
  \ge\frac{\eta\Delta^\gamma}{270}.                            \tag{8}
```

The factor $1/2$ for two channel uses is included. The last inequality uses $G\le2$, $G-\eta\le1$ and $`1<\gamma<4`$. At the proposal point $p=224/625$ and the Bell weights are $(19,3,3,3)/28$. Three applications of (3) and ordinary hashing reproduce the proposal.

For the ratio, the denominator in (8) is at most $10(1+2c)^3$. If $c\ge1/6$, (1) suffices since $c/(1+2c)^3\ge1/27$ there (minimum at an endpoint). If $`c<1/6`$ and $B\le1$, we have $B\le2\eta$ by $B\le-\ln(1-\eta)$ if $\eta\le1/2$ and trivially otherwise. Now $\Delta^2\ge25/36$ and $1+2c\le4/3$. Finally if $`c<1/6`$ and $`B>1`$, the reverse hashing gap in §6 is at most $n\ln(1/\eta)\le c$ nats. Together these give $Q/U\ge(\ln 2)\Delta^{\gamma-2}/135$.

## 5. Why unfiltered number pairs can lose a full power of transmissivity

Consider the following restricted first stage per use. Alice sends the optical half of $\sqrt w|0,i\rangle+\sqrt{1-w}|1,i+d\rangle$, $i\ge0,d\ge1$. Bob projects onto any disjoint collection of pairs $(m,m+d)$ with the outcome known. Upon success they map the pair to a qubit and dephase the resulting two qubits in the standard Bell basis. No amplitude filtering precedes this twirl. This includes the distributions in [Mele et al., S19](https://arxiv.org/pdf/2303.12867v4) and [Barber and Pirandola, §II.B–C](https://arxiv.org/pdf/2609.27792v2), with the same Bell conventions. We bound any LOCC processing **after** this stage, even across different flagged classes. The proof allows the parameters to depend on the channel, with no cap on $i,d$.

### A classical relative entropy budget

A Bell law of largest mass $F$ can be replaced by a separable Bell law at cost at most $(2F-1)_+^2$ bits in classical relative entropy. For $F\le1/2$ use the original law, which lies in the convex hull of vectors with two entries $1/2$ (the vertices of the capped simplex). Such equal mixtures are separable by Bell permutation and dephasing. Otherwise replace the largest mass by $1/2$ and scale the other three proportionally to sum to $1/2$, filling arbitrarily if $F=1$. The cost is $1-h(F)\le(2F-1)^2$. Indeed the series in $r=2F-1$ has nonnegative coefficients $`1/(\ln 2\,(2k)(2k-1))`$ multiplying $r^{2k}$ for $k\ge1$, summing to one at $r=1$.

One may refine the sampled mixture by any extra classical flags, even hidden ones, replacing its conditional Bell laws while keeping flag probabilities. The sum of expected costs bounds the final yield by the binary test argument of §1, since under replacement all input pairs to the distiller are separable. This covers joint distillation of independent preparations and time sharing. Even choices based on earlier classical outcomes can be treated by the classical chain rule when each fresh preparation has this form. Given past hidden labels and records, further LOCC outcomes have identical conditional distributions under the two models.

For thermal loss first amplify and then attenuate by $\tau=\eta\Delta$ as in §1. Conditional on the amplifier's addition number, the input to pure loss is of the very same two-number form, with a shifted $i$ and a changed $w$. So it suffices to prove an absolute $C\tau^2$ bound for the expected cost under pure loss for every such input.

### Uniform pure-loss estimate

Write $I=i+d$, $\mu=I\tau$, and $P_j(k)=\Pr(\mathrm{Bin}(j,\tau)=k)$, zero outside support. For $0\le m\le i$ put

```math
 A=wP_i(m),\quad D'=(1-w)P_I(m+d),\quad
 E=wP_i(m+d),\quad C'=(1-w)P_I(m),\quad p=A+D'+E+C'.
```

The only coherence is $\sqrt{AD'}$ between $00$ and $11$. Thus the positive excess times the branch mass is

```math
 p r=(2\sqrt{AD'}-E-C')_+ .
```

Other $m$ have zero excess. Ignore zero masses and the trivial $w=0,1$ cases. With $L=i-m$ define

```math
 R=\frac{EC'}{AD'}=
 \begin{cases}
 (L!)^2/((L-d)!(L+d)!),&L\ge d,\\
 0,&L<d.
 \end{cases}
```

Cancellation gives this identity and
$1-\sqrt R\le 1-R\le d^2/(L+1)$, by writing the ratio as $\prod_{j=1}^d(1-d/(L+j))$ when $L\ge d$. Arithmetic-geometric mean gives

```math
 p r^2\le 4\min(A,D')\,(1-\sqrt R)^2 .                         \tag{9}
```

For positive excess, $`C'<2\sqrt{AD'}`$ also gives $`D'<4A(D'/C')^2`$.

On $`L<I/2`$ and $I\ge2$ the sum of (9) is $O(\tau^2)$, since under $P_I$ the received count $`X=m+d=I-L>I/2`$ satisfies $X(X-1)\ge I^2/8$ and $`\mathbb E[X(X-1)]\le I^2\tau^2`$. On the remaining range we have $1-\sqrt R\le2d^2/I$. This also holds for $I=1$ on its whole range. It remains to show

```math
 d^4\sum_{m:\ r>0}\min(A,D')=O(\mu^2).                        \tag{10}
```

If $`\mu<1`$ and $d\ge2$, the sum is at most $\Pr(X\ge d)\le\mu^d/d!$, and $d^4/d!$ is bounded. If $`\mu<1`$ and $d=1$, then $D'/C'\le I\tau/(1-\tau)\le2\mu$, giving (10) by the positive-excess inequality and $\sum A\le1$.

If $\mu\ge1$, the laws of $L$ from the two terms in the minimum are dominated by the binomial loss laws with trial counts $i,I$ and parameter $1-\tau$. Their means differ by $d(1-\tau)\ge d/2$. At every $L$ at least one distance from the respective mean is at least $d/4$. The sum is bounded by the sum of these two tail probabilities. Each fourth central moment is at most $\mu+3\mu^2$ by expanding the fourth power of the sum of independent centered indicators (only single-index and paired terms remain). Markov's inequality proves (10). This completes the uniform upper bound. In view of (1) its ratio to $U$ is $O(\eta)$ even as $c$ varies.

### Attainment of the order within the restriction

Fix $`0<c<1`$ and let $\eta\to0$. Choose $i=m=0$, $d=1$, $w=1-\eta$. The four computational populations in order $00,01,10,11$ are

```math
 w/G,\quad w\nu/G^2,\quad \eta(1-t)/G,\quad
 \eta[t+(1-t)\nu]/G^2
```

and the $00,11$ coherence is $\sqrt{w\eta}\sqrt\eta/G^2$ by §1. The branch has probability $1-O(\eta)$. Its twirled excess is $r_0=\Delta\eta+O(\eta^2)$ and its two bit-flip weights have sum $l_0=(1+c)\eta+O(\eta^2)$.

Track a target weight $(1+r)/2$ and two marked small weights of sum $l$. Place one marked weight $b'$ alongside the target and the other alongside the fourth weight. Keep the target square-sum output and mark the two cross-product outputs in (3). Then

```math
 r'=\frac{2r(1-2b')}{1+(r+2b')^2},\qquad
 l'\le2(1+r)l .
```

The second inequality uses $s\ge1/2$ and that all weights are at most the target. Put $z=r+l$ and take $k$ maximal with $2^k z_0\le1/16$. Since $z'\le2z(1+z)$, induction gives $`z_j\le2\cdot2^j z_0`$ for $j\le k$ by bounding the preceding product by $`\exp(\sum_{i<j}z_i)\le\exp(1/8)<2`$. Hence $`\sum_{i<k} z_i\le1/8`$ and $`r_k\ge 2^k r_0\exp(-6\sum_{i<k}z_i)`$, using $\ln(1-2b')\ge-4b'$ and $\ln(1+4z^2)\le4z^2$. Thus $r_k$ stays bounded away from zero for this fixed $c$. The surviving fraction is at least $4^{-k}=\Theta_c(\eta^2)$ and (6) finishes. This proves sharpness of the restricted order. For general protocols (8) and (1) give order $\eta$ on the same path.

### A single filter suffices to recover linear order

One can see the importance of the restriction without changing the alphabet. Keep $i=m=0,d=1$ but now take $w=1/2$. Before twirling let Bob apply the successful Kraus operator $\mathrm{diag}(\sqrt\eta,1)$ in the two-number space, discarding failures. The four populations and coherence, multiplied by $2G^2$, become

```math
 \eta G,\quad \nu,\quad \eta(G-\eta),\quad t+(1-t)\nu,\qquad
 \text{coherence } \eta .
```

Let $Z$ be the sum of those four scaled populations. The success probability is $Z/(2G^2)$ and the excess is $\eta(1+\eta)\Delta/Z$ by Bell projection. Since $Z/\eta\to3+2c$, (6) now gives

```math
 \liminf_{\eta\downarrow0,\ n=c\eta/(1-\eta)}\frac Q\eta
 \ \ge\ \frac{\Delta^\gamma}{10(3+2c)^{\gamma-1}} .
```

This comparison isolates a change to the measurement that matters even when the distiller after the original twirl was unrestricted.

## 6. Uniform approach to PLOB at small relative noise

Here $S$ and $H_{\rm nat}$ are in nats. We give the coding detail for the finite-dimensional reverse hashing inequality used below, a special case of [Devetak and Winter, Theorem 10](https://arxiv.org/abs/quant-ph/0306078).

### Reverse hashing lemma

For a finite state on $AB$ with purification $ABE$ every positive rate below $S(A)-S(E)$ nats is attainable with communication from Bob to Alice. Here is a proof to fix the asymptotic assumptions. Take $M$ copies and, for the analysis only, project $A^M,E^M$ onto their spectral typical spaces with log eigenvalues within $M\epsilon$ of their means. The normalized projected pure state has vanishing trace distance from the original by the law of large numbers. Its $E$ support dimension $d_E$ is at most $\exp(M(S(E)+\epsilon))$. Its $A$ marginal has operator norm at most $\exp(-M(S(A)-\epsilon))/(1-o(1))$ since projection of $E$ can only decrease the unnormalized $A$ marginal. Consequently for its $BE$ marginal $\rho$, $\mathrm{Tr}\rho^2$ is at most that same bound.

Pad Bob's dimension to a multiple $D_B$ of the desired rank $K$ and apply a Haar random basis change, measuring which $K$-dimensional group occurs and retaining that group. For one group let $\omega$ be its unnormalized state on the surviving $K$-space and $E$. The second moment obeys

```math
 \mathbb E\,\mathrm{Tr}(\omega-I_K/K\otimes\omega_E)^2
 \le \frac{K^2-1}{D_B^2-1}\,\mathrm{Tr}\rho^2 .
```

Indeed, in the two-copy swap formula the operator on Bob's two spaces before averaging is the swap restricted to the group minus $1/K$ times the identity restricted to that group. Its trace is zero and its trace against the full swap is $K^2-1$. The unitary average is therefore $(K^2-1)/(D_B^2-1)$ times (full swap minus identity divided by $D_B$). To see that only identity and swap occur, diagonal phases force equal unordered index pairs, permutations identify all distinct-index diagonal and exchanged entries, and a $45^\circ$ rotation of two basis vectors forces each identical-index entry to equal their sum. Contracting with the $E$ swap gives the inequality.

Cauchy–Schwarz and summing over $D_B/K$ outcomes bound the expected sum of trace norms by $\sqrt{K d_E\mathrm{Tr}\rho^2}$. Choose a basis attaining that bound. It tends to zero for $`\ln K/M<S(A)-S(E)-3\epsilon`$. Conditional on the group, Alice can isometrically align the purification to a maximally entangled pair times a purification of the conditional $E$ state, with average error tending to zero. In detail the maximal overlap of purifications of two density matrices is $`\|\sqrt{\rho_1}\sqrt{\rho_2}\|_1`$ by polar decomposition of their amplitude matrices, allowing local padding. It is at least $`1-\|\rho_1-\rho_2\|_1/2`$ by the trace distance–fidelity inequality. Bob sends the group label. Applying the same protocol to the true state changes the output by vanishing trace distance. The case $K=1$ is immediate.

### The reverse coherent information benchmark

For clarity we include a direct energy-limit argument. Take a two-mode squeezed input of mean $N$ per mode with amplitudes $\sqrt{N^j/(N+1)^{j+1}}$ on $|j,j\rangle$. Alice's retained annihilator is $a_R$. The received mode $b$ has mean population $\eta N+\nu$ and $\langle a_R b\rangle=\sqrt{\eta N(N+1)}$. To upper bound the joint entropy only, change modes to

```math
 b'=(b-\sqrt\eta\,a_R^\dagger)/\sqrt{1-\eta},\qquad
 a'_R=(a_R-\sqrt\eta\,b^\dagger)/\sqrt{1-\eta}.
```

This is a two-mode squeezing unitary used in the calculation. The mean of $b'^\dagger b'$ is
$n+\eta(\sqrt{N+1}-\sqrt N)^2/(1-\eta)=n+o(1)$ and the other mean is $(1-\eta)N+O(1)$ by preservation of number difference. Entropy at mean $x$ is at most $g(x)\ln 2$ by comparison with the geometric Gibbs state. Hence by subadditivity and $g(x)\ln 2=\ln x+1+o(1)$ at infinity, reverse hashing gives

```math
 Q\ln 2\ge-\ln(1-\eta)-g(n)\ln 2=B-n\ln(1/\eta).              \tag{11}
```

For each fixed $N$ one can apply the finite lemma after projecting locally onto photon numbers $\le L$ and keeping joint success. As $L\to\infty$ success tends to one. Entropies converge because the normalized states converge in trace norm with uniformly bounded summed mean photon number. Explicitly pinching at a second fixed total-number cutoff changes entropy by at most the binary entropy of its tail probability $p$ (record the bit coherently and use subadditivity). The weighted tail entropy is bounded by $`p\,s\,g(E/(sp))\ln 2`$ for $s$ modes of total mean at most $E$, by the Gibbs bound and concavity. Both errors vanish uniformly as this cutoff grows by Markov's inequality. On the fixed finite head entropy is continuous. This also applies to the marginal. Thus (11) takes the coding limit first for each choice of finite parameters.

### A conditional multi-rail estimate

This part uses the reverse hashing option of [Mele et al., Eq. (S226)](https://arxiv.org/pdf/2303.12867v4). It is important to keep more than the single received-photon sector for the explicit uniform error estimate.

For $d\ge2$ modes put $D_j=\binom{j+d-1}{d-1}$. Send half of a maximally entangled state in the $N$-photon sector of dimension $D_N$ in $d$ channel uses. Bob reports the total photon number $F$. In the vacuum loss then gain representation, let $P$ be the number surviving loss and $T$ the number added, so $F=P+T$. The unobserved $P,T$ can be treated as mixture indices because the environment totals are orthogonal. On every number basis vector of total $N$, the survival law is $\mathrm{Bin}(N,t)$ by multiplication of binomial generating functions. Given $P$, the generating function of $T$ is $`[G-(G-1)z]^{-(P+d)}`$ by §1 and the negative binomial series. The effects for these totals are diagonal since for fixed environment counts different input number vectors give orthogonal output vectors. They are constant on the input sector. Thus Alice's marginal given $F$ is still uniform. The conditional joint state at $P,T$ has rank at most $`D_{N-P}D_T`$, the dimension of the two environment sectors.

Reverse hashing at each $F$, dropping negative rates, bounds the total as

```math
 d Q\ln2\ \ge\
 \mathbb E\ln(D_N/D_{N-P})-\mathbb E\ln D_T-H_{\rm nat}(T\mid F). \tag{12}
```

Here we used the entropy of a mixture bound (the entropy of its mixing law plus the average entropy, obtained by adjoining a classical flag). One may first keep a finite range of $F$, then increase it. Each conditional positive rate is bounded by $\ln D_N$ and the entropy costs below are finite.

Put $\mu=\mathbb ET/d=\nu(1+t N/d)$ and $f=\mathbb EF/d=\mu+tN/d$. We have $D_T\le d^T$. Given $F$, one could encode $T$ by a binary string of length $F$ with that many leading ones. Hence by subadditivity and concavity, including Jensen with weights proportional to $F$,

```math
 H_{\rm nat}(T\mid F)\le df\,h(\mu/f)\ln 2\le d\mu[1+\ln(f/\mu)] .
```

Each step down from $D_j$ to $D_{j-1}$ for $j\le N$ gains at least $\ln(1+(d-1)/N)\ge(d-1)/(N+d-1)$. Thus we have the elementary estimate

```math
 Q\ln2\ \ge\ \frac{tN(d-1)}{d(N+d-1)}
             -\mu[1+\ln(df/\mu)].                             \tag{13}
```

Now let $`0<c\le1/2`$. If $\eta\ge c^2$, (11) gives gap at most $`\eta c[2\ln(1/c)+1]`$ since $\eta\ln(1/\eta)\le1-\eta$. Otherwise take $d=\lceil1/c\rceil$, $N=d^2$. The positive term in (13) is at least $\eta(1-3c)$ using $1/G\ge1-\eta c$, $1/d\le c$ and $(d-1)/(d^2+d-1)\le1/d$. Also

```math
 \mu\le c\eta(1+2c),\qquad f/\mu\le 1+2/c^2,\qquad df/\mu\le6/c^3 .
```

The penalty is at most $`\eta c[3\ln(1/c)+8]`$ since $`2(1+\ln 6)+6/e<8`$. Finally $B$ equals $-\ln(1-\eta)$ minus the integral in (1) from $0$ to $c$ including the factor $\eta$. Thus

```math
 B\le -\ln(1-\eta)-\eta c[1+\ln(1/c)]\le\eta[1-c\ln(1/c)]
```

using $\eta/(1-\eta)\le c$ in this case. Subtracting (13) gives the asserted gap. Equation (1) proves uniform relative convergence. For example if $c=1/\sqrt{\ln(1/\eta)}$ and $\eta\downarrow0$, then $g(n)\ln2\ge n\ln(1/n)\gg\eta$, so the positive part of (11) vanishes even while $Q/U\to1$.

## Appendix A. Exact certificate data and verification

Each line below starts with $100\eta$. The bath mean is $1/2$ on the first line and one otherwise. The first bracket gives $a$, then each bracket and its following two digits give $`b_j,k_j,f_j`$ (with $j$ increasing from zero). These integers completely specify the finite optical and recurrence choices. In (4) any direction meeting the bound suffices. The checker takes the direction with the best lower endpoint. Search for the vectors used floating-point optimization, which is not part of the verification.

```text
50 [68008,14938,-19139,8483,66050,-18239,-3196,2832] [67497,71396,-18564,1415,97745,20996,-2203,57] 11 [33190,92158,-20100,1099,91973,39152,-2799,68] 21
55 [68905,18472,-13769,1714,67334,-13548,-953,101] [81047,58163,-6937,197,99983,1764,-267,2] 51 [41483,89618,-15728,426,99664,8166,-518,6] 51
57 [68340,19214,-12609,1310,68214,-12007,-1555,12] [83012,55416,-6143,208,99988,1445,-366,0] 41 [42698,88645,-17840,743,99570,9219,-780,4] 41
59 [65815,19764,-13720,1480,70036,-13410,-1588,8] [83163,55044,-7334,280,99979,1973,-328,0] 31 [44935,87731,-16834,709,99726,7351,-702,3] 41
61 [67683,18917,-12154,1125,68967,-12389,-1515,-48] [88076,47062,-5249,179,99989,-1413,-118,-1] 31 [47877,85879,-18210,948,99827,5827,-625,2] 31
63 [62894,15690,-27948,12127,65364,-22318,-9794,-1894] [87703,44217,-18740,1276,99358,11276,806,-284] 21 [48113,75430,-44621,2039,96924,24600,351,-456] 21 [25873,83445,-48653,481,88878,45447,5914,-350] 31
65 [58637,20595,-31844,12832,65966,-18690,-15491,-4239] [83148,52287,-18650,2121,97180,23487,1874,-763] 11 [43326,77410,-45565,7358,92403,38108,2822,-1122] 11 [24103,88060,-40796,96,80835,58247,8472,-1013] 21
67 [65095,24272,9962,751,70782,-7924,-329,810] [87429,47221,11231,43,95524,-29574,658,75] 11 [47708,77709,41048,370,94185,-33585,991,145] 11
69 [66812,22196,-1144,-842,70390,-9295,601,10] [90423,42674,1538,-137,98362,-18018,389,-19] 11 [56484,81677,11743,-645,99784,-6538,437,-9] 11 [31550,94769,4797,-442,95664,-28374,2580,-27] 21
71 [66796,22081,-1884,-549,70298,-10244,369,10] [91609,40088,788,-81,98543,-17002,245,-10] 11 [61958,78183,6954,-325,99867,-5139,205,-5] 11 [34709,93761,1971,-262,97387,-22609,2095,-16] 21
73 [61340,27198,17539,108,70791,-13097,-2393,1200] [87237,43387,22518,58,91261,-40875,712,116] 01 [64041,69435,32815,729,95845,-28521,371,108] 11
75 [62870,-26259,20507,-376,69020,12594,-2579,-2856] [88608,-40495,22552,-190,92625,37686,-238,-308] 01 [59982,-65349,46122,-2083,93480,35470,1719,-445] 10 [27683,-74224,60976,-2467,74481,66267,7632,-1669] 11
77 [63380,25835,19504,-886,68870,-13638,-1215,1950] [89905,38518,20815,-273,93498,-35451,-1051,137] 01 [66744,63650,38644,606,95714,-28924,1444,188] 10 [32060,76322,56094,535,79177,-60851,5215,876] 11
```

Run `python3 verify_all.py` without optimization flags. The standalone checker uses closed intervals with integer endpoints scaled by $10^{60}$ and rounds every arithmetic operation outwards. Square roots use integer square root. For logarithms it rescales the argument by powers of two to $1\le y\le2$, then uses $z=(y-1)/(y+1)$ and

```math
 0\le\ln y-2\sum_{i=0}^{47}\frac{z^{2i+1}}{2i+1}\le 3/3^{97}.
```

The upper estimate follows by a geometric series. The same calculation supplies $\ln2$. All optimization decisions made from lower endpoints select feasible branches. The checker computes (2)–(5) by enumerating the errors, verifies the 1,700 monotonicity intervals in (7) and the nontrivial small- $r$ endpoint, and separately checks the proposal's dual-rail calibration. It rejects an oversized filter and a deliberately overstated rate for the specified half/half code. The program checks finite arithmetic. The LOCC correctness, continuous estimates and limiting arguments are the mathematical proofs above.

The numerical comparisons and asymptotic bounds do not determine whether the remaining gap can be closed at every fixed channel. A smaller universal converse or an unrestricted LOCC construction reaching PLOB remains to be found.

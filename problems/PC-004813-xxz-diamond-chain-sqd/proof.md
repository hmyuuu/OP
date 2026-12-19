# A four-configuration level crossing in a spin diamond chain

## Result

Yes. A spin- $1/2$ XXZ diamond chain gives the following answer to [PC-4813](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4813). The smallest example here has ten spins and 252 configurations at zero magnetization. The same estimates work for $N=6k+4$ spins, $k\ge1$, with $\binom{N}{N/2}$ configurations in that sector. All energies below are shifted by the reference diagonal energy. The transverse nearest-neighbor exchange and $\hbar$ are set to one.

* From a minimum-diagonal product state, threshold heat-bath CI (HCI) finds a four-configuration space with lowest energy $-1/2$. It cannot grow further, even with unlimited space. Turning on the couplings to a fifth configuration gives an exact crossing of the two lowest Ritz levels.
* From the **same** product state, measure after evolution for $237/10$ time units. With probability greater than $0.999$, the four most frequent configurations from 40,000 independent ideal shots give a Ritz energy in $(-0.55135,-0.55134)$. Thus the absolute energy error decreases by more than $0.05134$ at equal realized dimension. The five most frequent give the crossed branch itself. More than $96.9\%$ of the unique full ground state's weight lies on six strings.
* The model has an optional weak exchange $\lambda$, with $0\le\lambda\le10^{-4}$. The HCI statement applies to **every** $`\lambda/\sqrt2\le\epsilon<1/2`$. At $\lambda=0$ the trap is exact down to zero threshold under strict selection. At **every** positive $\lambda$ in this interval the trapped Ritz vector has nonzero overlap with the full ground state. No conserved observable can place them in disjoint sectors.

For example, take ten spins, $\lambda=10^{-4}$ and $\epsilon=10^{-4}$. For a single instance covering thresholds from $10^{-20}$ through $10^{-4}$, take $\lambda=10^{-20}$. This last choice deliberately makes an exchange very small. The distinction between a threshold floor and an exact zero is important here.

## Physical model and basis

Use the geometry of the antiferromagnetic Heisenberg diamond chain, as in [Strečka et al., Eq. (1)](https://arxiv.org/abs/2110.07958), with open boundaries, modest bond-dependent XXZ anisotropy and a Zeeman gradient. For background on spin chains in a gradient see [Eisler and Bauernfeind](https://doi.org/10.1103/PhysRevB.96.174301). These references motivate the ingredients. The parameters and comparison below are ours. This is a theoretical condensed-matter instance, with no claim to have fitted a specific material.

At the integers from $-(2k+1)$ to $2k+1$ place a monomer at each odd $x$ and two sites $`u_x,v_x`$ at each even $x$. In each diamond centered at even $x$ write $l,u,v,r$ for the monomer at $x-1$, the two sites at $x$ and the monomer at $x+1$. Neighboring diamonds share one monomer. Repeat the **same** five bonds in each diamond.

| bond $ij$ | $lu$ | $lv$ | $ur$ | $vr$ | $uv$ |
|---|---:|---:|---:|---:|---:|
| $d_{ij}$ | 3 | 1 | $-3$ | $-1$ | 0 |

With $S^\alpha=\sigma^\alpha/2$ and $`b_i=41x_i/20`$ plus $-1/40$ on upper sites $u$ and $+1/40$ on lower sites $v$, use

```math
\begin{aligned}
\mathcal H_\lambda
 &=\sum_{ij}\left[S_i^x S_j^x+S_i^y S_j^y+
 (1+d_{ij}/40)S_i^zS_j^z\right]+\sum_i b_i S_i^z +\lambda V,\\
 V&=S_{u_{-2}}^+S_{u_0}^-+S_{u_{-2}}^-S_{u_0}^+ .
\end{aligned}
```

The sum counts each listed bond once. Here $S^\pm=S^x\pm iS^y$. The operator $V$ exchanges opposite upper spins across one monomer and has norm one. The linear part of the field may optionally be clipped to $41\max(-6,\min(x_i,6))/20$ for a uniformly bounded family. The proof below covers both choices.

Use individual $S^z$ bits, one for up. In site order from left to right, $u$ before $v$, the first bit is least significant. All sites at negative $x$ are up and those at positive $x$ down in the reference $A$, with $u_0$ up and $v_0$ down. Define $`H_\lambda=\mathcal H_\lambda-\langle A|\mathcal H_\lambda|A\rangle I`$ and $H=H_0$. Each of the following strings agrees with $A$ outside the central diamond. A list of letters denotes the span of the corresponding configurations.

| name | central $l,u,v,r$ | integer at $N=10$ |
|---|---|---:|
| $A$ | 1100 | 31 |
| $B$ | 1010 | 47 |
| $C$ | 0110 | 55 |
| $D$ | 1001 | 79 |
| $E$ | 0101 | 87 |
| $F$ | 0011 | 103 |

All have magnetization $`M=\sum_i S_i^z=0`$. This sector's configuration graph is connected since the exchange edges on a connected lattice generate all permutations of the bits.

For the linear field let $`W(s)=\sum_{i:s_i\ne A_i}|x_i|`$. The integer matrix $G=80H$ has off-diagonal entries 40 for an exchange of opposite bits on a listed edge, zero otherwise. Its diagonal is

```math
G_{ss}=164W(s)+120-\sum_{ij:s_i\ne s_j}(40+d_{ij})
       +2\sum_{x\ \mathrm{even}}(s_{v_x}-s_{u_x}).
```

Indeed, opposite bits lower the longitudinal energy by half the bond's longitudinal coupling relative to parallel bits. The constant makes $G_{AA}=0$. For clipping use $\min(|x_i|,6)$ in $W$ in this diagonal formula.

## What HCI misses

The compression of $80H_\lambda$ to $ABCDEF$, in that order, is

```math
\begin{pmatrix}
0&40&40&40&0&0\\
40&0&40&40&0&0\\
40&40&48&0&40&40\\
40&40&0&40&40&40\\
0&0&40&40&164&40\\
0&0&40&40&40&172
\end{pmatrix}.
```

In fact $VA=0$, $VB=X$ where $X$ is $B$ with the two upper bits at $-2,0$ exchanged (integer 61 at ten spins), and $V$ compresses to zero here. The field offset compensates the differing longitudinal fields on $u,v$ **when the adjacent monomers have the reference orientation**. With the monomers reversed the diagonals of $E,F$ differ. This conditional degeneracy is the reason a central singlet can be trapped even though the dimer spin is not conserved.

Use the variational HCI rule of [Kirby et al., Eq. (B5)](https://arxiv.org/abs/2603.03496v2). At each iteration diagonalize on the retained set $S$, keep it and add **all** external $y$ satisfying

```math
\max_{x\in S}|(H_\lambda)_{yx}c_x|>\epsilon ,
```

where $c$ is the normalized lowest Ritz vector. No second-order energy correction is used on either side. From $A$ the only neighbors are $B,C,D$, all with score $1/2$. Thus the first step gives exactly $ABCD$ for $`\epsilon<1/2`$. Larger thresholds, including equality, do nothing.

Write $s=(A-B)/\sqrt2$ and $a=(A+B)/\sqrt2$. On $ABCD$ the state $s$ has energy $-1/2$. To check its ordering, include $E$ and multiply its off-diagonal entries by $z\in[0,1]$. The $s$ level stays fixed. On the orthogonal complement add $I/2$ and eliminate $a,E$ with positive pivots $1,51/20$. The Schur complement on $C,D$ is

```math
\mathrm{diag}(11/10,1)
 -\left(\frac12+\frac{z^2}{4(51/20)}\right)
   \begin{pmatrix}1&1\\1&1\end{pmatrix}.
```

The critical coefficient of the all-ones matrix is $(10/11+1)^{-1}=11/21$, by diagonal rescaling. At $z=0$ the complement is positive definite, so $s$ is the unique lowest state on $ABCD$. At $z^2=17/70$ a second level meets it. Above that point exactly one level is lower. This is an exact crossing under subspace enlargement at fixed physical parameters. In fact the competing state on $ABCDE$ is orthogonal to $s$. On $ACDE$ the pivot for $A$ is $1/2$ and its couplings to $C,D$ are $1/2$, so the same Schur complement at $z=1$ proves a strict win in four dimensions.

In the full space,

```math
H_\lambda s=-s/2-\lambda X/\sqrt2.
```

The ordinary neighbors of both $A,B$ already lie in $ABCD$. Neither $C$ nor $D$ has any coefficient left to propose $E,F$. **Even the maximum of individual terms** for external strings is only $\lambda/\sqrt2$, attained at $X$. This proves saturation for the stated thresholds, independent of iteration limit and of any space cap at least four. The selected space never needs to hit a cap to stop. At positive $\lambda$ and $`\epsilon<\lambda/\sqrt2`$, $X$ enters and this fixed-point argument ends.

For a second comparator take the first-order amplitude rule in [Kirby et al., Eq. (1)](https://arxiv.org/abs/2603.03496v2), with the explicit convention that a coupled zero denominator is included. Use the strict threshold on $`|\langle y|H_\lambda|c\rangle|/((H_\lambda)_{yy}-E_S)`$ with $E_S$ the current Ritz energy. The first expansion includes $B$, possibly with some of $C,D$. The lowest vector is $s$ on any of those spaces by restriction. The **summed** numerator vanishes for missing $C,D$, and the sole remaining score is $(\lambda/\sqrt2)/(254/80+1/2)$ at $X$. Thus this rule also stalls for the same range of thresholds. We make no claim for algorithms that retain zero scores, take partial batches of ties, target additional roots or rotate the basis.

The strict intervals used here are verified by positive leading principal minors of $H_S-LI$ at the lower endpoint $L$ and a negative determinant of $H_S-UI$ at the upper endpoint $U$.

| configurations | dimension | lowest Ritz energy |
|---|---:|---:|
| $A$ | 1 | $0$ |
| $ABCD$ | 4 | $-0.5$ |
| $ACDE$ | 4 | $(-0.55135,-0.55134)$ |
| $ABCDE$ | 5 | $(-0.57394,-0.57393)$ |
| $ABCDEF$ | 6 | $(-0.63896,-0.63895)$ |

## Full spectrum near the bottom and concentration

Here and below all decimal bounds are exact rationals. We give the finite checks in detail so they can be reproduced independently. Use the central ten spins, including the monomers at $\pm3$. Let $n_i$ project onto a bit different from $A_i$, and set

```math
K=H_{10}-2.1(n_{-3}+n_3)
```

where $H_{10}$ denotes the ten-spin restriction of the model at $\lambda=0$ with its own reference shift. Let $P_j$ project onto the first $j$ of $A,\ldots,F$ in the relevant size and $`Q_j=I-P_j`$.

For the whole chain we have the operator inequality

```math
H\ \ge\ K\otimes I+3.9\sum_{|x_i|\ge4}n_i . \tag{1}
```

Every added edge is parallel in $A$. After subtracting its reference energy it vanishes on the parallel subspace. On opposite spins its least eigenvalue is $-1-d_{ij}/80\ge-1.05$, so it is bounded below by $`-1.05(n_i+n_j)`$. There are two new edges per end monomer, and at most four per outside spin. The outside field costs at least $4(41/20)-1/40=8.175$ per changed bit even with clipping. This proves (1), including the trivial ten-spin case.

The following table gives strictly positive matrices checked over **all** magnetizations. The second row deletes the rows and columns indexed by $A,B$.

| matrix | number of positive pivots |
|---|---:|
| $K+0.7261 I$ | 1024 |
| $(K+0.5 I)$ restricted off $A,B$ | 1022 |
| $K-0.1Q_2+0.791 I$ | 1024 |
| $K-0.2Q_4+0.744 I$ | 1024 |
| $K-0.3Q_6+0.73401 I$ | 1024 |
| $`K+2\lvert X\rangle\langle X\rvert+0.721 I`$ | 1024 |
| $H_{10}+0.725022 I$ | 1024 |

For a reproducible integer test, in each bit-count block order strings by increasing integer value and multiply by $10^{18}$. With current matrix $`\left(\begin{smallmatrix}d&v^T\\v&B_0\end{smallmatrix}\right)`$, require $`d>0`$. On the $m$ indices where $v$ is nonzero, subtract from $B_0$ the entrywise floor of $vv^T/d$ plus $mI$ on those indices. Continue with the resulting matrix. It is a **lower bound** for the exact Schur complement since the discarded fraction matrix is symmetric with absolute row sums at most $m$. Thus positive pivots certify strict positivity by induction. The diagonal of $K$ is zero at $A,B$ and positive elsewhere by direct enumeration. Equation (1) proves the minimum-diagonal assertion.

For the upper bound evaluate the rational Rayleigh quotient on

```math
v=(1600I-80H_{10})^{100}(A+B).
```

It lies in $(-0.725022,-0.725021)$. Tensor with unchanged outer bits. All added edges have nonpositive shifted expectation, so the upper bound persists. Together with the first two rows of the table and (1) this gives

```math
-0.7261<E_0(H)<-0.725021,\qquad E_1(H)=-1/2 .
```

Indeed off the two **full strings** $A,B$ the form is strictly above $-1/2$. For the outside reference block this follows from the second row, and any other outside block in the lower bound pays at least $3.9$. By the min-max principle at most two eigenvalues can be at or below $-1/2$. We already have one below and the eigenvector $s$ at equality. The ground state is unique, and belongs to $M=0$ by the trial vector and conservation of $M$.

The penalized inequalities transfer to full strings as well. In every nonreference outside block the cost $3.9$ more than covers any penalty, and the positive $X$ term is only needed in the reference block. In particular $`H-cQ_j>-\alpha I`$ for the three corresponding rows. Hence the ground-state weight on $P_j$ exceeds $1-(\alpha-0.725021)/c$. This gives $`>0.33,>0.90,>0.97`$ for $j=2,4,6$. Orthogonality to $s$ implies weight $`>0.165`$ on $A$ alone. The trap occurs even though the selected space contains over $90\%$ of the ground-state probability.

For $`0<\lambda\le10^{-4}`$ every eigenvalue moves by at most $\lambda$ by the variational principle. The ground state $g_\lambda$ remains unique in $M=0$, and each mass estimate holds after adding $2\lambda$ to its numerator. In particular $P_6$ has weight $`>0.969`$. Throughout the parameter interval the HCI error on $ABCD$ is below $0.2262$ and above $0.224921$. The improvement of more than $0.05134$ thus removes over $22.6\%$ of that error.

## Why this is a same-sector failure

The strongest direct test uses positive $\lambda$. The sixth row of the table gives

```math
-0.721-\lambda < E_0(H_\lambda)+2|\langle X|g_\lambda\rangle|^2,
\qquad |\langle X|g_\lambda\rangle|^2>
\frac{0.725021-0.721-2\lambda}{2}>0.0019.
```

Taking a ground-state matrix element of the residual identity gives

```math
(E_0(H_\lambda)+1/2)\langle s|g_\lambda\rangle
=-\lambda\langle X|g_\lambda\rangle/\sqrt2\ne0 .
```

Thus the trapped state and the true ground state cannot belong to orthogonal invariant sectors, **even for an unknown conserved charge**. The winning Ritz vectors in the table also overlap the same ground state because their energies are below $`E_1(H_\lambda)\ge-0.5001`$. In particular the exact crossing in the compressions survives when the old vector has ceased to be an eigenvector of the full system.

For clarity about the zero-threshold limit, a fixed point of strict zero-threshold HCI must have zero full residual. Its eigenprojector then necessarily commutes with the Hamiltonian. Here at $\lambda=0$ it is $|s\rangle\langle s|$, conditioned on the entire surrounding string. There are several ways to check how different this is from a conserved dimer spin or orbital occupation.

1. **No conserved operator supported on a proper subset.** If a commuting operator acts trivially at a site $i$, independence of the Pauli matrices there implies it commutes with the three neighbor sums of $S^x,S^y,(1+d_{ij}/40)S^z$, respectively. Repeated commutation of the weighted $z$ sum with the sum of raising operators gives sums of raising operators weighted by every power of $1+d_{ij}/40$. The same holds for lowering operators. All incident longitudinal weights at any site are distinct. Vandermonde inversion gives every individual neighbor spin operator, forcing trivial action there too. Connectivity propagates this to the entire chain. This argument is for the full spin space at $\lambda=0$.
2. **Even sums of terms on at most five spins.** In the ten-spin $M=0$ sector at $\lambda=0$, every commuting matrix obtained by compressing such a sum lies in $`\mathrm{span}\{I,G,G^2\}`$. Here is an exact small rank certificate. Order the 252 strings by increasing integer. The columns $G^j A$, $0\le j\le251$, have rank 252 modulo the prime 1009. Hence $A$ is cyclic over the reals, and any commuting matrix equals a polynomial in $G$ of degree at most 251 by matching its action on $A$ and then on every column. In particular the spectrum in this sector is simple.

   Form rows $`((G^j)_{yx})_{j=0}^{251}`$ for $`x\in\{31,229,398\}`$ and all $y$ at Hamming distance at least six from $x$. Modular row reduction gives rank 248. Thus the commutant with entries vanishing for all such distant pairs has dimension at most four. Four independent members are $I,G,G^2,|s\rangle\langle s|$. The first three are independent by cyclicity. To see independence of the last one, consider matrix elements flipping just the central two bits as in $A\to B$. Pair the four other up sites of $A$ with its four other down sites. Independently exchange each pair or leave it unchanged, in both bra and ket. For any sum of terms on at most five sites this matrix element has zero alternating sum over the four binary choices. Each contributing term acts on the central two sites and can involve at most three of the pairs. For the projector it is $-1/2$ at the original choice and zero otherwise. This proves both independence and exclusion of the projector for such sums. In particular no independent few-spin charge of this form labels the branches.
3. As additional checks, replacing the distance condition by “bit 4 differs” (zero based, site $u_0$) gives rank 251, so only scalars commute with both $H$ and a change of that single site's field in this sector. Color configurations by their diagonal and refine three times by appending the multiset of neighbor colors. There are 251 colors with sole tied pair $A,B$. Thus the only nonidentity configuration permutation symmetry in the sector is their isolated swap, exactly $I-2|s\rangle\langle s|$. Swapping the two sites of the dimer on **every** string fails. Restoring isotropic exchange and removing the upper/lower field offset restores that local symmetry, a control in the verifier.

## Sampling certificate

The sampling algorithm uses the exact evolution of $A$ under the **full** $H_\lambda$ at $t=23.7$ and measurement in the spin basis. Retain the most frequent distinct strings, breaking ties by increasing integer, and diagonalize the original Hamiltonian on those strings. Count a shortfall of distinct outcomes as failure. The time and parameters were chosen by exploratory calculations. The following verification is for these fixed choices. It uses no ground-state amplitudes to filter outcomes.

### Certified propagation

We first bound the amplitudes for $\lambda=0$. This part uses a small auxiliary space for **verification only**. Form the connected component of $A$ under the ordinary exchanges keeping $W\le10$, where the weight for the cutoff always uses $|x|$. For $k\ge3$ also require all spins at $|x|\ge7$ to retain their reference values. Call this window $T$. Write $G_T$ for the compression and $R=G_{T^c,T}$. For $k\ge3$ both $G_T$ and all nonzero rows of $R$ are identical after padding, since every edge beyond the monomers at $\pm7$ has parallel spins throughout $T$. All shifted exterior diagonals there cancel. This also explains why clipping is allowed. The evolution **outside** the window is unrestricted.

Here are the full details of the norm certificate. Use 237 steps of duration $1/10$ and a local time $\tau\in[0,1]$ on each step. In units $`D_*=10^{18}`$, approximate the state by the polynomial

```math
q(\tau)=D_*^{-1}\sum_{j=0}^{18}w_j\tau^j,\qquad
w_{j+1}=\left\lfloor\frac{-iG_Tw_j}{800(j+1)}\right\rfloor
```

with componentwise floors on both real and imaginary parts. Start with $`w_0=D_* A`$ and pass $`\sum_jw_j`$ as the next initial vector. Extend by zero elsewhere. Unitarity bounds the final norm error by the sum of integrals of $`\|q'+iGq/800\|`$ over the steps, by differentiating in the interaction picture. On one step the integral is bounded above by

```math
\frac1{D_*}\left(
18\sqrt{2|T|}
+\frac{\|G_Tw_{18}\|}{800\cdot19}
+\sum_{j=0}^{18}\frac{\|Rw_j\|}{800(j+1)}
\right).
```

Indeed the first 18 interior coefficients have only floor errors, each multiplied by $j+1$ and integrated against $\tau^j$. The second term is the uncancelled highest coefficient. The third accounts for all leakage, combining contributions at each exterior string before taking the norm. Integer square roots rounded up and integer ceiling divisions suffice.

The table gives strict error bounds $\rho$ and the floors of $10^4$ times the final **approximate** amplitude magnitudes. “Other” is the largest of the remaining magnitudes in $T$ under the same flooring.

| $k$ | $\dim T$ | exterior rows | $\rho$ | $A$ | $B$ | $C$ | $D$ | $E$ | $F$ | other |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 196 | 20 | 0.000623 | 8424 | 1706 | 2771 | 2490 | 2776 | 1272 | 644 |
| 2 | 628 | 244 | 0.006667 | 8316 | 1796 | 2569 | 2327 | 3029 | 1251 | 837 |
| $\ge3$ | 756 | 412 | 0.007524 | 8316 | 1796 | 2569 | 2327 | 3029 | 1252 | 837 |

Let each outcome be scored by the square root of its Born probability. Include the **entire exterior** as one competing outcome for this bound. Its score is at most $\rho$, and the error in each individual score in $T$ is at most $\rho$. Subtracting $2\rho+10^{-4}$ from the tabulated gaps in unscaled units gives gaps greater than $1/40$ between successive groups

```math
\{A,C,D,E\}\quad>\quad\{B\}\quad>\quad\{F\}\quad>\quad
\{\text{each other inside outcome and the pooled exterior}\}.
```

For example the tightest tabulated comparison in the last row gives $(1252-837-1)/10000-2(0.007524)=0.026352$. Duhamel's formula bounds the change of the full evolved vector under the extra bond by $23.7\lambda$. Each individual or grouped score therefore changes by at most $0.00237$, leaving **every required gap above $1/50$**.

### From probabilities to finite shots

For $L$ independent shots and two outcomes with probabilities $`p>q`$, Markov's inequality on the exponential of the count difference gives

```math
\Pr[n_p\le n_q]\le(1-p-q+2\sqrt{pq})^L
 = (1-(\sqrt p-\sqrt q)^2)^L.
```

Use the factor $\sqrt{q/p}$ per $p$ occurrence and its reciprocal per $q$ occurrence, with the zero case by continuity. Compare each member of one group to each member of the next. There are at most $4+1+(756-6)+1\le760$ comparisons. Beating the pooled exterior beats each of its strings. The joint failure bound for $L=40000$ is

```math
760(2499/2500)^{40000}<1/1000 .
```

The resulting top four, five and six spaces are simultaneously $ACDE$, $ABCDE$ and $ABCDEF$. The five-state space consists of the HCI space plus exactly the configuration used in the level-crossing test. The four-state comparison already wins without enlarging the diagonalization. Both use the same reference, same Hamiltonian, same configuration basis and same variational energy definition.

As an illustration the verifier also propagates the full ten-spin $M=0$ sector, without a window, and simulates 40,000 draws with Python `Random(4813)`, using 64-bit draws divided by $2^{64}$ in the inverse cumulative distribution in increasing integer order. At $\lambda=10^{-4}$ the additional exchange has entry $1/125$ in $80H_\lambda$. For final vector error $e$ each cumulative probability has error at most $e(2+e)$ by taking squared norms of projected vectors. The verifier checks that no draw has an ambiguous assignment.

| $\lambda$ | $A$ | $B$ | $C$ | $D$ | $E$ | $F$ | largest other |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0 | 28314 | 1149 | 3086 | 2479 | 3142 | 653 | 195 |
| $10^{-4}$ | 28311 | 1150 | 3087 | 2480 | 3142 | 653 | 195 |

These are classical simulations of the specified quantum measurements. The probability theorem is independent of the illustrative seed.

## Scope and relation to earlier work

[Kirby et al., Fig. 6 and Appendix C](https://arxiv.org/abs/2603.03496v2) give a designed patch where an intermediate lowest vector stops carrying amplitude to the next configuration and a later enlargement changes the lowest branch. Here exchange interference in an XXZ magnet produces that mechanism. The configuration graph has paths $A\to C,D\to E$ with nonzero individual matrix elements. Repeated lowest-root projection kills the intermediate amplitudes. In unprojected evolution from $A$, these paths contribute coherently, with $\langle E|H_\lambda^2|A\rangle=1/2$. The sampled calculation uses a single nonzero time and frequency truncation. The source's hardware experiment used a grid of times and other processing.

A [previous Hubbard proposal for PC-4813](https://github.com/OpenRSI-Foundation/physics-commons/issues/2967) received a [review concerning conserved occupation and threshold or cap effects](https://github.com/OpenRSI-Foundation/physics-commons/issues/2967#issuecomment-7844272034). The construction here is independent of its numerical claims. In particular, for the positive-exchange example the full ground state provably overlaps the trapped projected root and the winning root. HCI has a fixed point at dimension four for an explicit continuum of thresholds regardless of additional budget. No positive-exchange result is extrapolated below its stated threshold floor.

The conclusion concerns accuracy at fixed diagonalization size for specified perturbative selection rules. The comparison does not equate total runtime, establish computational hardness, or assert a separation from every classical method. A classical search that explores the next graph shell despite zero coefficients can also find $E$. The family keeps the active region localized near the field reversal as the chain grows.

Run `python3 -I -B -S verify_all.py` with Python 3.8 or later. The accompanying `verification_output.txt` is the captured standard output. In addition to the symmetry control, replacing $E$ by $B$ in the sampled four-dimensional space must fail the strict energy-improvement test. The verifier rejects optimized mode and uses integer or rational arithmetic for all certificates.

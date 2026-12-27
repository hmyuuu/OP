# An inverse-linear obstruction to single-qubit magic-state distillation near every open octahedron face

## Result and scope

This is a partial result on [Physics Commons PC-292](https://openrsi.foundation/openrsi-physics/commons/p/PC-000292/). It gives a lower bound on how large a stabilizer protocol must be to improve weak magic. No lower bound on the probability of its successful outcome is assumed.

Write a qubit as $\rho=(I+b\cdot\sigma)/2$ with $\sigma=(X,Y,Z)$. Put $`F=\|b\|_1`$ and, for $`F>1`$ in an open octant, let

```math
 m=\min_j |b_j|/F,\qquad \lambda=1-1/F.
```

Write $\mathcal O$ for the stabilizer octahedron and $K(\rho)$ for the convex hull of $\mathcal O$ and the one-qubit Clifford orbit of $\rho$. We identify states with their Bloch vectors when discussing convexity.

**Theorem 1.** For $n\ge1$, if

```math
 \quad 0<\lambda\le \frac{9m^2}{8n}\quad
 \qquad\text{or equivalently}\qquad
 0<F-1\le \frac{9m^2}{8n-9m^2},
```

every one-qubit output heralded with positive probability from at most $n$ independent inputs in $K(\rho)$ belongs to $K(\rho)$. Free stabilizer ancillas, ideal Clifford gates, Pauli measurements, discards, classical randomness, adaptive control and arbitrary postselection are allowed. The internal quantum memory and number of intermediate outputs within the block are unrestricted.

Consequently this also holds for any finite number of successive blocks of fan-in at most $n$ connected by single-qubit wires, with input copies consumed once and no shared quantum side information across blocks. Classical records can be shared freely. In particular this includes iteration without twirling. For mixed $\rho$, the compact polytope contains no pure nonstabilizer, by extremality of pure states in the Bloch ball. Each fixed pure nonstabilizer target is therefore separated by a positive distance from all such outputs.

**Symmetric direction.** For the Bravyi–Kitaev $T$ direction $b=r(1,1,1)/\sqrt3$, Theorem 1 gives

```math
 0<\sqrt3\,r-1\le\frac{1}{8n-1}.
```

In this interval no such protocol increases even the overlap with the pure state on this ray. Its squared fidelity (the pure-state expectation) is at most $(1+r)/2$ throughout the hull. Thus for $`\delta=\sqrt3\,r-1>0`$ an improvement needs

```math
 n>\frac{1+\delta}{8\delta}.
```

Here $n$ counts independent noisy inputs to a general protocol, or bounds the largest fan-in in the stated single-wire model. This is a necessary condition and makes no assertion of optimal scaling.

**A wider exclusion near edges.** For general $b$, a possibly larger invariant hull already prevents distillation when

```math
 0<F-1\le\frac{3}{8n}\min_j |b_j|.
```

Indeed, set $`\lambda_* = 1/(8n)`$ and take the symmetric state with three coordinates $`1/[3(1-\lambda_*)]`$. Its orbit includes every choice of signs, since one can choose the parity of the coordinate permutation to obtain a proper rotation. Give the corner of matching signs weight $`p=(F-1)(1-\lambda_*)/\lambda_*`$. The remaining vector has nonnegative coordinates in this sign frame, since the corner contribution per coordinate is $`(F-1)/(3\lambda_*)`$. Its coordinate sum is $1-p$, which proves the required convex decomposition. Apply Theorem 1 to this symmetric hull. This version is linear in the smallest coordinate and does not claim preservation of $K(\rho)$ for the original asymmetric state.

These intervals shrink as $n$ increases. They neither establish a bound-magic qubit nor give protocols distilling every exterior qubit. They exclude block sizes growing more slowly than the reciprocal face excess along any fixed open-face ray. They impose no fixed positive threshold gap as $n\to\infty$.

## A joint statement for unequal inputs

For independent exterior states $\rho_i$, $1\le i\le N$, each with nonzero Bloch coordinates, use the above definitions with subscripts. Define

```math
 s_i=\lambda_i/m_i,\quad z=\sum_i s_i,\quad
 q=\sum_i \lambda_i/m_i^2,\quad
 E=\prod_i(1+s_i)-1 .
```

In particular $z\le q/3$. Write $O$ and $D_e$ for the sums of $`\prod_{i\in U}s_i`$ over odd and nonempty even subsets $U$, respectively, so $O+D_e=E$.

**Theorem 2.** The heralded output is in

```math
 K=\mathrm{conv}\bigl(\mathcal O\cup\bigcup_i \mathrm{Cliff}_1(\rho_i)\bigr)
```

if $q\le 9/8$. More generally, it suffices that

```math
 z<1,\qquad q+2O+(q-z)D_e\le 2. \tag{1}
```

Here $`\mathrm{Cliff}_1(\rho_i)`$ denotes the whole orbit. Thus the cost condition can be applied to nonidentical resources, with no alignment assumptions on their octants. Additional independent free inputs are always allowed.

To see the implication to Theorem 1, expand each independent input in its convex decomposition. The free terms can be absorbed into the protocol, and the remaining orbit terms have the same $m,\lambda$ as $\rho$. The conditional output is a mixture with weights updated by success probabilities. In a network one conditions on the complete classical history and applies the same argument successively. The product property of the available wires holds on each refined history, because each operation consumes an independent subset and returns at most one quantum output. Coarsening records preserves membership by convexity.

For the numerical implication in Theorem 2, $q\le9/8$ gives $z\le3/8$. The sum of square-free products of degree $k$ is at most $z^k/k!$ by the multinomial expansion. Consecutive terms two degrees apart have ratio at most $z^2/6$ for odd degrees and $z^2/12$ for positive even degrees. Hence

```math
 O\le\frac{z}{1-z^2/6},\qquad
 D_e\le\frac{z^2}{2(1-z^2/12)}.
```

At $z=3/8$ the right sides are $48/125$ and $18/253$. Thus $`q+2O+(q-z)D_e\le9/8+96/125+(9/8)(18/253)<2`$.

## 1. Reduction to a single tensor and a single facet

A pure stabilizer state on $d$ qubits is the common $+1$ eigenstate of $d$ independent commuting signed Hermitian Pauli strings. Its projector is $2^{-d}$ times the sum of the generated group, by multiplying the single-generator projectors. The group is maximal commuting modulo phases, since the binary labels of the generators form a dimension- $d$ isotropic space for the nondegenerate commutation form on $2d$ bits. Measuring a Pauli either has a fixed outcome or has two equiprobable outcomes and replaces an anticommuting generator by the signed measured Pauli, after multiplying other anticommuting generators by that generator. This proves closure under measurements and Clifford gates. A rank-one local Pauli projection factors off the measured eigenstate. In particular a one-qubit marginal is a pure Pauli eigenstate or $I/2$, by the projector sum.

Refine all classical outcomes, pure stabilizer preparations and computational-basis measurements on discarded systems. For one refined branch let $A$ be its linear map from the $N$ inputs to one output $o$. Applying the branch to halves of Bell pairs shows that

```math
 |A\rangle=\sum_x |x\rangle A|x\rangle
```

is zero or proportional to a pure stabilizer state on the input labels and $o$. Contracting an input with a ket in the map means projecting its label onto the conjugate ket, again a Pauli eigenstate for our discrete inputs. We need prove a linear inequality on unnormalized outputs for every nonzero $A$. This suffices after summing branches, including limits of sums of nonnegative contributions. Thus no theorem about the optimality of a particular code family is required.

Take a facet of $K$, normalized to $u\cdot b\le1$ since $0$ is interior. Write $W=I-u\cdot\sigma$. For each output axis call the sign of $u_j$ good, choosing either sign at zero, and the other bad. We have $|u_j|\le1$ by $\mathcal O$. Every facet contains an orbit point. Otherwise its dimension would force three octahedron vertices on it, hence $|u_j|=1$ for all $j$. Each exterior input has a Clifford rotation to that sign octant, violating this plane. At a saturating orbit point of input $i$ the weighted mean of the three quantities $`1-\mathrm{sign}(b'_j)u_j`$, with weights $`|b'_j|/F_i`$ for the rotated vector $b'$, is $\lambda_i$. They are nonnegative and each weight is at least $m_i$. Thus

```math
 0\le c(P):=\mathrm{Tr}(WP)\le z\ \text{on good vertices},\qquad
 2-z\le c(P)\le2\ \text{on bad vertices}. \tag{2}
```

In particular the signs are unambiguous under (1). We use $P$ for a pure one-qubit projector as well as its point.

At input $i$ let $P_{ip}$ be the three signed Pauli eigenstates in its octant and $`w_{ip}=|b_{ip}|/F_i`$ their weights, for axes $p=X,Y,Z$. Then

```math
 \tau_i=\sum_p w_{ip}P_{ip},\qquad
 \rho_i=(\tau_i-\lambda_i I/2)/(1-\lambda_i). \tag{3}
```

For **any** single-qubit Clifford $C$, since $C\rho_i C^\dagger$ is in $K$,

```math
 \sum_p w_{ip}\, c(CP_{ip}C^\dagger)\ge\lambda_i. \tag{4}
```

This inequality lets us pay for an unchanged transmitted input exactly when the facet is tight.

## 2. Local stabilizer facts

With some labels projected, call the resulting nonzero tensor **fixed** if $o$ is pure. Then it factors off a Pauli eigenstate. Otherwise $o$ is maximally mixed. A tensor can have a Bell pair on $o,i$ factored from the rest. Here Bell pair includes local Clifford changes. Indeed any two-qubit pure stabilizer with both marginals mixed has two generators acting by distinct nonidentity axes at each end, interchanged with the standard Bell generators by local Cliffords with signs adjusted. In map notation it transmits input $i$ by a Clifford up to a common scalar and a spectator functional, by transposing the input-side Clifford across the Bell pair. We call such a tensor **aligned** if the three choices at $i$ transmit to three good vertices. The paired input is unique. Call all remaining tensors with mixed $o$ **other**. All types refer to the current facet.

A full choice $v$ of one axis at each input is called a vertex of the choice grid. At nonzero success it has a definite Pauli output. A line through it varies just one input. An aligned line is the aligned case above with one free input. Its success norm squared is constant across its three vertices. A line with a Bell pair and exactly one bad output is called a one-bad line.

**Two-line calculation.** If two aligned lines $i,j$ pass through $v$, then at one of the two other points of line $i$ the parallel line varying $j$ is one-bad. In particular the corresponding $3$ by $3$ grid contains a bad output.

Here are details of the phases. Fix the other inputs. Use Pauli bases with the assigned inputs and the good output at $v$ all written $|0\rangle$. Choose the relative output phase so the other two good states have amplitude ratios $1,i$. A phase adjustment and ordering of those axes always permits this. The tensor sends $00$ to $|0\rangle$, $10$ and $01$ to multiples of $|1\rangle$, after removal of a common scalar. The computational support of a stabilizer state is affine binary with equal moduli, and translation by a stabilizer with flip mask $a$ changes the phase at $x$ by a constant times $(-1)^{b\cdot x}$ for some $b$. Indeed the diagonal subgroup gives affine parity constraints, and the flip masks have dimension equal to the number of remaining free bits by rank-nullity, so act transitively on that support.

Thus the support is exactly the four triples with output bit equal to input parity. An additional independent support vector would include both outputs at $00$. The coefficient at $11$ is the product of the coefficients at $10,01$ times a sign $\eta=\pm1$, by the translation rule. Absorb the two separate phases into the ratios for the alternate input choices. By alignment those effective ratios at either input range over $0,1,i$. The output vector, up to a nonzero scalar, is

```math
 (1+\eta a b,\ a+b),\qquad a,b\in\{0,1,i\}. \tag{5}
```

For $\eta=+1$ the only bad cell is $(i,i)$, and for $\eta=-1$ it is $(1,1)$. In both cases it is the opposite pole. The line through it in either direction has two distinct good outputs and hence is a Bell line. This proves the calculation.

**Bad completion lemma.** Every other tensor on $k$ free inputs has at least one full choice of those inputs with a nonzero bad output.

Proof by induction. For $k=1$ this follows from the Bell description. Suppose no completion is bad. For any free input $i$ some allowed projection leaves $o$ mixed. Indeed if $i$ factors off this holds for any nonzero projection. Otherwise both marginals are mixed, and unless they form a Bell pair there is at most one independent stabilizer supported on $o,i$. Measuring a different axis at $i$ leaves $o$ mixed by the two-qubit projector sum. A Bell pair with no bad completion would already be aligned, since the three choices at every spectator span its qubit.

Choose such a projection at $i$. By induction the result is aligned on some $j\ne i$. Starting again from the original tensor, choose a projection at $j$ leaving $o$ mixed. This also gives an aligned pair, necessarily with $i$. In fact applying both chosen projections gives a nonzero tensor with pure $o$ in the first order, whereas a pair with any label other than $i$ would remain mixed in the reverse order. Complete the spectator inputs to any choices giving nonzero contraction, which exist by spanning. At this vertex both lines are aligned, contradicting (5). This proves the lemma.

## 3. Counting intersections on the full grid

Give a nonzero full choice $v$ mass

```math
 \mu(v)=\left(\prod_i w_{i v_i}\right)\|A|v\rangle\|^2
```

where $|v\rangle$ is the product of the chosen eigenkets. Ignore zero vertices. Put $\beta=\sum_{v\ \mathrm{bad}}\mu(v)$ and $`B=\sum_{v\ \mathrm{bad}}\mu(v)c(P_v)`$, so $B\ge(2-z)\beta$ by (2). For any Bell line $L$ in direction $i$, $`\mu(v)=w_{iv_i}\mu(L)`$ on it, where $\mu(L)$ is the sum on the line.

For each aligned line put

```math
 r_L=\lambda_i\bigg/\sum_{v\in L}w_{iv_i}c(P_v).
```

By (4), $`0<r_L\le1`$. In particular $`r_L c(P_v)\le s_i`$. Let $d(v)$ be the sum of $r_L$ over aligned lines through $v$. Define

```math
 H=\sum_{v\ \mathrm{good}}\mu(v)c(P_v)(1-d(v))_+,\qquad
 X_*=\sum_{v\ \mathrm{good}}\mu(v)c(P_v)(d(v)-1)_+,
 \quad x_+=\max(x,0).
```

The quantity $`X_*`$ counts the excess subtraction when several lines draw on the same vertex.

**Intersection bound.**

```math
 X_*\le(q-z)\beta. \tag{6}
```

To prove it, let $a(v)$ be the sum of $s_i$ for aligned lines through $v$, and $D(v)$ the sum of $s_j$ for one-bad lines through $v$. For $`a(v)>0`$, using $r_L\le1$ gives

```math
 (d(v)-1)_+\le\sum_{L\ni v\ \mathrm{aligned}}r_L\left(1-\frac{s_i}{a(v)}\right),
```

since $`\sum_L r_L s_i/a(v)\le1`$ and the right side is nonnegative. Each line uses its own direction $i$.

Fix an aligned $L$ and take $v_0\in L$ maximizing $a$, with maximum $M$. The contribution of $L$ to this upper bound after multiplication by $\mu(v)c(P_v)$ and summation is at most $`\lambda_i\mu(L)(1-s_i/M)`$. By (5), each other aligned direction at $v_0$ contributes its weight to $D$ at some point of $L$. Hence $`\sum_{v\in L}D(v)\ge M-s_i`$. Also $\mu(v)\ge m_i\mu(L)$. It follows that

```math
 \lambda_i\mu(L)(1-s_i/M)
 \le \sum_{v\in L}\mu(v)\frac{s_i}{a(v)}D(v).
```

Summing gives $`X_*\le\sum_{v\ \mathrm{good}}\mu(v)D(v)`$. On a one-bad line in direction $j$, the two good masses together are at most $`(1-m_j)/m_j`$ times the bad mass. Each bad vertex has at most one such line per direction. Consequently

```math
 X_*\le\beta\sum_j s_j(1-m_j)/m_j=(q-z)\beta.
```

This line-by-line maximum is important. Counting all intersecting pairs independently would introduce a second factor of the block size.

## 4. Controlling every order of the expansion

For a subset $U$ of free inputs and a choice $v$ outside it, denote the resulting partial map by $A_U(v)$ and put

```math
 \mu_U(v)=\left(\prod_{i\notin U}w_{iv_i}\right)2^{-|U|}\|A_U(v)\|_{\mathrm F}^2,\qquad
 m_U=\prod_{i\in U}m_i,\quad \lambda_U=\prod_{i\in U}\lambda_i .
```

Here the Frobenius norm squared is the sum of squared entries. Empty products equal one. This mass corresponds to $I/2$ on every free input. For any nonzero partial map there is a nonzero full completion. Each nonzero completion $x$ has

```math
 \mu(x)\ge m_U\mu_U(v), \tag{7}
```

because every nonzero successive Pauli projection has conditional squared-norm ratio $1$ or $1/2$. In particular for fixed $U$ the total mass of other tensors is at most $\beta/m_U$, by the bad completion lemma and disjointness of the completion sets.

Drop the positive denominator $`\prod_i(1-\lambda_i)`$ in (3), meaning we multiply the desired unnormalized witness expectation by this product. By multilinearity, the resulting number $J$ is a sum over $U,v$ with coefficient $`(-1)^{|U|}\lambda_U\mu_U(v)`$. Its multiplier is $c(P)$ for a fixed tensor with output $P$, and $1$ whenever $o$ is mixed.

**Exact regrouping.** For every aligned tensor on $`U\cup\{i\}`$ paired with $i$, its three children obtained by assigning $i$ are fixed good tensors on $U$. Their masses equal the parent mass times the respective $w_{ip}$. Its transmitted Clifford defines the same ratio $r$ as in Section 3 using the three child output costs. Its entire term is accounted for by subtracting $r c(P)$ from each child's multiplier, since the weighted mean of $r c(P)$ is $\lambda_i$ and the signs are opposite. The parent has a unique paired label and can have no aligned parent itself, since each such child is fixed. This regrouping removes every aligned tensor once.

For a fixed good tensor on $U$, write $d_U$ for the sum of these ratios from its aligned parents. Its residual multiplier is $c(P)(1-d_U)$. Fixed bad and other tensors keep their original multipliers. At $U=\varnothing$ the total is exactly

```math
 B+H-X_*.
```

For any nonzero completion $x$ of a fixed good tensor, every aligned parent still supplies an aligned line at $x$ with the same ratio, since its spectator factor contracts independently. Thus $d_U\le d(x)$. No direction in $U$ can give an aligned line at $x$, since $o$ is factored off. It follows that the sum of the **negative parts** of all residual multipliers, weighted by $\mu_U$, is at most $`X_*/m_U`$, by (7).

For the positive parts, use

```math
 c(P)(1-d_U)_+\le c(P)(1-d(x))_+
       +c(P)\bigl(d(x)-d_U\bigr). \tag{8}
```

For each partial choice take any nonzero completion $x$. The first term sums with weights $\mu_U$ to at most $H/m_U$. Fixed bad and other tensors together cost at most $B/m_U$ by (7). Indeed fixed bad tensors retain their output and other tensors can be assigned distinct bad completions of cost at least one.

We now bound the second term of (8), including its multiplicity. If direction $i\notin U$ contributes at $x$ but has no aligned parent at $U$, the tensor on $`V=U\cup\{i\}`$ before fixing $i$ must be other. It can be specialized on $U$ to an aligned pair with $i$, which rules out fixed output, an unaligned Bell pair with $i$, or a Bell pair with a different label. Its input label $i$ must be mixed, since a pure factor there could never become paired with $o$. For each such parent on $V$, at most one of the three assignments of $i$ makes $o$ pure. In fact both $i,o$ are mixed and are not a Bell pair, so their reduced stabilizer projector sum contains at most one nonidentity two-site Pauli. Only measurement in its axis can purify $o$. That child's mass is exactly $`w_{ip}\mu_V`$ by the mixed marginal at $i$. On the completed aligned line, $`w_{ip} r_L c(P)\le\lambda_i`$. Thus the total for this parent is at most $`\lambda_i\mu_V`$. By (7) and the bad completion lemma the sum for direction $i$ is at most $`\lambda_i\beta/m_V=s_i\beta/m_U`$. Summing over $i$ bounds the missing contributions by $z\beta/m_U$.

We have obtained the following bounds for each $U$, before multiplying by $(-1)^{|U|}\lambda_U$.

| Part of the residual sum | Upper bound on its magnitude |
| --- | --- |
| Positive terms | $(B+H+z\beta)/m_U$ |
| Negative terms | $`X_*/m_U`$ |

Keeping the empty set exactly and the potentially adverse terms of each parity gives

```math
 J\ge (1-O)(B+H)-(1+D_e)X_*-zO\beta.
```

Under (1), $O\le1$ since $q\ge z$. Using (2) and (6),

```math
 J\ge (1-O)H+
 \bigl[2-q-2O-(q-z)D_e\bigr]\beta\ge0. \tag{9}
```

Applying (9) to every facet proves Theorem 2 and hence Theorem 1.

**Strictness for a branch that genuinely combines inputs.** Suppose $q\le9/8$ and the original nonzero branch tensor has neither a pure output factor nor a Bell pair between $o$ and one input. Then for its normalized output $b_{\rm out}$,

```math
 b_{\rm out}\in (1-\eta_0)K,\qquad
 \eta_0=\frac{6821}{253000}
          \prod_i\frac{\min_j |b_{ij}|}{1+\|b_i\|_2}.
```

Indeed that tensor is other for every facet. Apply (7) with all labels free and the bad completion lemma to get $`\beta\ge 2^{-N}\|A\|_{\mathrm F}^2\prod_i m_i`$. The bracket in (9) is at least $6821/253000$ by the series certificate. The branch probability is at most $`\|A\|_{\mathrm F}^2\prod_i (1+\|b_i\|_2)/2^N`$ by the largest eigenvalue of the input product. Dividing $J$ by this probability and by $`\prod_i(1-\lambda_i)`$ proves $`1-u\cdot b_{\rm out}\ge\eta_0`$ for every facet. For a coarse outcome on a facet, all positive-weight refined branches must therefore prepare a fixed Pauli eigenstate or transmit a Clifford image of one input, in either case on that same facet.

## 5. Comparison and limitations

The [live statement and proposal](https://openrsi.foundation/openrsi-physics/commons/p/PC-000292/) ask about unbounded copy number and suggest trying larger codes. The result here is a converse for all block sizes with an explicit dependence on size. It gives an obstruction to leaving an orbit hull. Requiring all outputs to be stabilizer states would fail even for the protocol that returns one input.

[Bravyi and Kitaev, Sections I and VII](https://doi.org/10.1103/PhysRevA.71.022316) pose the gap question. On the body diagonal their five-qubit protocol works above $r=\sqrt{3/7}$, whereas the octahedron ends at $1/\sqrt3$. [Reichardt's sharp edge-direction result](https://doi.org/10.1007/s11128-005-7654-8) and [his larger distillable region](https://arxiv.org/abs/quant-ph/0608085) are positive results. The intervals here vanish at a face boundary as $m\to0$. The present result does not raise a code's tolerable noise or establish optimality of the five-qubit threshold. See also [Kalra and Prakash on invariant enumerators](https://arxiv.org/abs/2501.10163) and [Zurel, Jana and de Silva on quadratic-residue codes](https://doi.org/10.1088/2058-9565/aea362).

[Campbell and Browne's finite-block obstruction](https://doi.org/10.1103/PhysRevLett.104.030503) and [protocol structure theorem](https://arxiv.org/abs/0908.0838) are the qualitative antecedents. [Sethi, Theorem 2, Eq. (20)](https://arxiv.org/abs/2610.37807) gives the explicit excess $8/(144^n-4)$ on the symmetric ray as a strict upper endpoint. [Huang's Physics Commons contribution 4101](https://github.com/OpenRSI-Foundation/physics-commons/issues/4101) sharpens the face-depth estimate and gives exponential-width bounds. [Petkov, Hexagon preprint 2612.05958v1](https://hexagonmath.org/2612.05958v1) gives an all-octant estimate with symmetric specialization $4/(5n2^n)$. These community results are cited for comparison. The proof above does not assume their calculations.

| $n$ | Petkov's symmetric sufficient width in $F-1$ | Theorem 1 |
| ---: | ---: | ---: |
| 3 | $1/30$ | $1/23$ |
| 12 | $1/61440$ | $1/95$ |
| 20 | $1/26214400$ | $1/159$ |
| 100 | $1/(125\cdot 2^{100})$ | $1/799$ |

The width ratio to that symmetric estimate is $`5n2^n/[4(8n-1)]`$, greater than one for $n\ge3$. A lower bound on block size from these previous exponential bands grows logarithmically in inverse excess. Theorem 1 gives linear growth in inverse excess. There are stronger results for small blocks, including the computer-assisted [Physics Commons contribution 274](https://github.com/OpenRSI-Foundation/physics-commons/issues/274) excluding improvements of the five-qubit threshold through eleven inputs. The table compares general formulas only.

For fixed open-face directions the mechanism is to charge perturbations to the actual mass of bad completions of the very same branch. The only terms that can escape that charge transmit a Clifford image of one input. Equation (6) controls their intersections, and (8) handles the disappearance of such lines on freeing additional labels. This avoids comparing an exponentially small absolute face depth to a global continuity estimate.

[Wills, Hsieh and Yamasaki's constant-overhead construction](https://doi.org/10.1038/s41567-025-03026-0) concerns high-quality resources and amortization over many outputs as target error decreases. [Balada Gaggioli and Mareček](https://arxiv.org/abs/2610.31115) study suppression order for noisy gate resources. Our varying parameter is the input's distance from the stabilizer face. No asymptotic yield or low-noise suppression advantage follows. Finally [Kitzinger, Eisert and Kunjwal](https://arxiv.org/abs/2611.34872) obtain asymptotic bound magic with at least three qubits per copy. Their result leaves the one-qubit case open. An unrestricted growing block can violate the hypothesis of Theorem 1 for any fixed exterior state.

## 6. Exact checks

Run the following command with Python 3.10 or newer in this directory.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -ISB verify_all.py
```

The companion verifier uses integers and rational arithmetic. It checks (5) in Gaussian integers, the series certificate and the symmetric examples. It enumerates every pure signed stabilizer Choi state for one through three input qubits plus one output. Reduced echelon binary isotropic bases remove duplicates, and all generator sign characters are used. The counts are $60,1080,36720$. On each partial projection it computes the success weight and output Pauli vector. Three distinct good child outputs certify a transmitted Bell pair, since optimal correlations in two different axes already supply the two Bell stabilizers. The program checks bad completions, two-line intersections, (6), the positive and negative residual bounds separately for every subset, and (9). It also contracts the original Pauli expansion independently to check the regrouping identity.

The three profiles at each size use positive axes and $q=9/8$. One is symmetric. The other two take successive axis weights proportional to $(1,2,3),(4,1,3),(2,5,3)$ with witness costs proportional to $(0,0,1)$ or $(0,1,2)$. The verifier checks these witnesses against every permutation. They need only be valid support inequalities for the tests. Two negative controls deliberately impose the octahedron plane on an exterior identity output and omit the overlap correction. Both must be rejected. These are finite checks of the proof's identities and estimates. The all-size conclusion rests on the argument above and has not been formalized in Lean.

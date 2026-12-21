## Roadmap Target

| Roadmap field | Details |
|---|---|
| **Collection** | [Yang–Mills (PC-141)](https://openrsi.foundation/openrsi-physics/#yang-mills) |
| **Track** | Track E · The mass gap |
| **Block ID** | [YM-E1 · Physical-scale SU(2) spatial-transfer bound on the selected Wilson family](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E1/) |
| **Theory and regime** | Four-dimensional pure defining $SU(2)$ Wilson theory, periodic spatial tori, positive isotropic coupling. The finite-regulator inequality includes the weak-coupling sequence of YM-D15. All auxiliary boxes for one test use exactly the same coupling. |
| **[Exact roadmap prompt](https://openrsi.foundation/openrsi-physics/data/yangmills.json)** | For the faithful defining $SU(2)$ action of the YM-D15 family (or one with proved transfer equivalence), let $`T_{N,p_k}`$ be the positive vacuum-normalized one-step transfer on the selected spatial torus, with ground vector $`\Omega_{N,p_k}`$. Prove there are $`\Delta>0`$ and $k_0$ with $`\Vert T_{N,p_k}\vert_{\Omega_{N,p_k}^\perp}\Vert \le e^{-\Delta a_N}`$ for each $k\ge k_0$ and all $N\ge N_0(k)$; equivalently, up to a smaller $\Delta$, $`\liminf_k\liminf_N m_{\rm lat}(N,p_k)/a_N>0`$ with $`m_{\rm lat}=-\log\Vert T_{N,p_k}\vert_{\Omega_{N,p_k}^\perp}\Vert`$. |
| **Roadmap contribution criterion** | Uniform transfer estimate with cutoff-stable norms and overlap, or a rigorously justified block inequality |
| **Partial scope** | A proved block inequality bounds the full vacuum-complement gap on every larger rectangular torus using one thermal purity on one spatial torus. At time $n\ge300$ on spatial side $2n$, purity at least $19/20$ gives lattice gap at least $1/(128n)$. |
| **What remains open** | Prove a sufficient purity bound at bounded physical time along the selected, volume-dependent YM-D15 couplings, uniformly in the required order. No unconditional physical gap is claimed. |

---

# [PC-141] Solution: A single-torus purity bound for the SU(2) transfer gap on rectangular lattices (Yang–Mills Track E, Block YM-E1)

**Contributor** · Huai-Ming Yu

### Problem

PC-141 · [Yang–Mills](https://openrsi.foundation/openrsi-physics/#yang-mills) · Track E · [YM-E1](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E1/)

## 1. Main inequality

At a fixed positive coupling let $Z(t,\mathbf L)$ be the periodic Wilson partition function for time length $t$ and spatial sides $`\mathbf L=(L_1,L_2,L_3)`$. All lengths are integers in lattice units. Write $L^3$ inside an argument for $(L,L,L)$. Define

```math
 P_n(L)=\frac{Z(2n,L^3)}{Z(n,L^3)^2},
 \qquad
 g_n(P)=
 \begin{cases}
 \displaystyle\frac1n\log\frac{1+\sqrt{2P-1}}{1-\sqrt{2P-1}}, & 1/2<P<1,\\
 0,&0<P\le1/2 .
 \end{cases} \tag{1}
```

Use the limiting value $+\infty$ for $P=1$. The positive transfer on the gauge-invariant Hilbert space has eigenvalues $`\lambda_0>\lambda_1\ge\cdots\ge0`$ counted with multiplicities. Write $`m(\mathbf L)=-\log(\lambda_1/\lambda_0)`$ with the usual infinite-gap convention.

**Theorem 1 (one spatial torus).** For $L\ge50$, $h=\lfloor 2L/3\rfloor$ and $2\le n\le h$,

```math
 \boxed{\displaystyle
 \inf_{\min_i L_i\ge L} m(\mathbf L)
 \ \ge\ \left[g_n(P_n(L))-\frac{\log 125}{h}\right]_+ .} \tag{2}
```

Here $`[x]_+=\max(x,0)`$. The right side uses two partition functions on the **same spatial torus**. The subtraction in lattice units is $O(1/L)$ with an absolute constant, independent of the coupling, the number of states and the aspect ratios. The coefficient of the measured rate is one. Section 7 tests its sharpness within the positive-transfer framework.

**Corollary 2 (explicit tests).** Each row below is sufficient. The bounds are on the whole physical vacuum complement.

| Spatial side used in (1) | Time and purity requirement | Lower bound for $`n\,m(\mathbf L)`$ when all $L_i\ge 2n$ |
|---|---|---|
| $2n$ | $n\ge300,\quad P_n(2n)\ge19/20$ | $1/128$ |
| $2n$ | $n\ge25,\quad 3\mid n,\quad P_n(2n)\ge19/20$ | $1/64$ |
| $2n$ | $n\ge25,\quad P_n(2n)\ge97/100$ | $9/20$ |

The same three rows hold for all $L_i\ge n$ if the corresponding purity lower bound is imposed instead on the older two-cube ratio

```math
 Q_n=\frac{Z(2n,(2n)^3)}{Z(n,n^3)^{16}}. \tag{3}
```

The additional small-side assertion uses a separate initialization in Section 5. It does not follow by replacing a target side by a larger one.

**Physical reading.** The block inequality (2) is unconditional. Its right side can be zero. For example, at fixed $N,p_k$ choose an auxiliary spatial side $2n$ no larger than the shortest selected spatial side. If $n\ge300$, $`n a_N\le\tau_*`$ and $P_n(2n)\ge19/20$ hold eventually in the order of YM-E1 at the actual coupling of that regulator, the conclusion of YM-E1 follows with $`\Delta=1/(128\tau_*)`$. We do not prove this input. Section 6 gives the precise quantifiers and a varying-aspect alternative.

### Context and comparison

The starting point is the directional transfer and purity method of [Grover, Section III](https://arxiv.org/abs/2611.07400), also related to [Lu](https://arxiv.org/abs/2611.11049v1). [rStation paper 4](https://rstation.ai/problems/yang_mills/papers/4) develops a total-purity recursion with arbitrary aspect ratios. The [pinned proof in Physics Commons #4310, §§3–4](https://github.com/DTitovAI/physics-commons-research/blob/9b6833b6157cc574dbaa336f55b83e4fbd0a0000/pc-141-ym-r11/proof.md) controls intermediate rectangular lengths and proves a $Q_n\ge0.97$ test at its stated coupling and grid, giving $n m\ge5/256$ for cubic targets. We use its idea of retaining the free-energy cost during enlargement. We track the excited trace on only the active directions, cancel the cost of the first transverse move, and use a dilation by $3/2$ with integer rounding. This gives (2), and for the older input gives the explicit comparisons above.

[Andrei Ursachi, *A Mass Gap Test on One Wilson Cube*, §§2–2.4](https://doi.org/10.5281/zenodo.25410008) already uses two periods on one spatial cube, two-state comparison and propagation by adding single steps to larger cubes. The shared one-cube idea is prior work. The statement to compare here is the explicit additive loss in (2) for every admissible starting period and all rectangular targets, with the joint excited-trace estimate (15), the mixed-side initialization (17) and the examples in Section 7. Our proof uses a bounded number of transverse changes per scale. We have not verified every numerical constant in that note and claim no uniform improvement over its cube estimates.

[Fedotkin's abstract](https://doi.org/10.5281/zenodo.25166286) discusses a pressure on one spatial torus and a conditional selected-phase criterion. The result here is a finite-regulator inequality with no assumption on reconstruction, spatial records or local overlaps. [Mihajlovic](https://arxiv.org/abs/2611.11534v1) develops transfer and cutoff estimates. We use no electric representation truncation in deriving the inequality. Section 8 describes an optional finite-integral certification of its input. We make no priority claim covering unpublished or inaccessible arguments.

## 2. Why the Wilson model has the required transfer properties

Take the defining action with plaquette factor
$`k_b(u)=\exp(b\,\mathrm{Re}\mathrm{tr}_{\mathbf 2}(u)/2)`$, $`b>0`$,
one factor per unoriented plaquette and normalized Haar measure on positive links. A multiplicative constant per plaquette cancels from (1) and (3). The convention $\exp(\beta\mathrm{Re}\mathrm{tr}_{\mathbf 2})$ corresponds to $b=2\beta$. The proof uses the same $b$ for every auxiliary rectangle within one application.

In each of the four directions take the other three sides as the spatial torus. On the product Haar $L^2$ of spatial links, let $\Pi$ average the site gauge action, $W$ multiply by the spatial plaquette weight of one slice, and $C$ convolve on each spatial link with $k_b$. These operators preserve the gauge-invariant subspace $\mathcal H=\mathrm{ran}\Pi$. In particular, centrality makes each convolution commute with the two endpoint actions. Integrating the links parallel to time averages the relative site gauge between adjacent slices. Each time plaquette supplies one link convolution. Splitting the spatial weights equally between their two adjacent steps gives the physical transfer and trace identity

```math
 K_{\mathbf L}=W^{1/2} C W^{1/2}\big|_{\mathcal H},
 \qquad Z(t,\mathbf L)=\mathrm{Tr}_{\mathcal H}K_{\mathbf L}^{\,t}.
 \tag{4}
```

Indeed on the unreduced space a step inserts $\Pi$, which commutes with $C,W$, so its trace is precisely the physical trace. See [Borgs and Seiler](https://doi.org/10.1007/BF01208780) for the periodic transfer construction and [Osterwalder and Seiler](https://doi.org/10.1016/0003-4916(78)90039-8) for positivity.

The character expansion of the exponential is a positive sum of tensor powers of the defining character. Every spin occurs in some power, since the symmetric powers contain the spin- $j$ representation at power $2j$. Thus single-link convolution has strictly positive Fourier eigenvalues. Its trace is finite since the character sum weighted by dimensions equals $k_b(1)$. The finite tensor product, bounded invertible multipliers and restriction give a positive, injective trace-class $K_{\mathbf L}$. The gauge-averaged kernel is continuous and strictly positive. A maximizing eigenfunction can be replaced by its modulus and the eigenfunction equation then gives strict positivity. Equality in the modulus inequality for this kernel forces constant phase on a top eigenfunction, excluding a second orthogonal one. The positive unit vector $\Omega$ at $\lambda_0$ therefore spans the vacuum.

Consequently $`T=K_{\mathbf L}/\lambda_0`$ is a contraction, $`\|T|_{\Omega^\perp}\|=\lambda_1/\lambda_0`$, and $-a^{-1}\log T$ is defined by spectral calculus on vectors whose squared spectral coefficients times the squared log eigenvalues are summable. The transfer construction works for any choice of time axis and depends only on its transverse sides. In particular, $Z$ is permutation symmetric, and

```math
 F(x)=\frac{\log Z(x)}{\prod_{i=1}^4 x_i}
 \quad\text{is nonincreasing separately in all four integer sides}. \tag{5}
```

For fixed transverse volume $B$, $`BF(t,\perp)=\log\|(\lambda_i)\|_{\ell^t}`$. Monotonicity follows by normalizing the smaller-exponent norm to one. No monotonicity of the gap or of directional purity in a transverse side is used.

## 3. Scalar estimates retaining all excited states

On fixed transverse sides let
$`R_u=\sum_{i\ge1}(\lambda_i/\lambda_0)^u`$.
For $v\ge u\ge1$,

```math
 R_v\le R_u^{v/u},\qquad R_v\le R_u . \tag{6}
```

The first bound is monotonicity of sequence norms, and the second is termwise. The purity in (1) is $`\sum_i p_i^2`$ for $`p_i=\lambda_i^n/Z(n,\perp)`$. If $`P>1/2`$, then $`p_0\ge P>1/2`$ and $`P\le p_0^2+(1-p_0)^2`$. Inverting on the right branch gives

```math
 R_n=(1-p_0)/p_0\le e^{-n g_n(P)}. \tag{7}
```

This is sharp for a two-level spectrum. If $P\le1/2$, (2) follows from positivity alone and (7) is not asserted.

For an old short length $h$ and current side $s$ with $q=s/h\ge3/2$, the dimensionless drop on transverse volume $B$ is

```math
 d=h B\,[F(h,\perp)-F(s,\perp)]
   =\log(1+R_h)-q^{-1}\log(1+R_s). \tag{8}
```

There are two different estimates needed for inverting this drop. First $d\ge\frac13\log(1+R_h)$ by (6), so $`d<1/5`$ implies $`R_h<1`$ since $`\log2>3/5`$. Second,

```math
 d\ge \phi(R_h),\qquad
 \phi(x)=\log(1+x)-\tfrac23\log(1+x^{3/2}). \tag{9}
```

Indeed $`q^{-1}\log(1+R_s)\le q^{-1}\log(1+R_h^q)`$, and the latter decreases in $q$ by the norm inequality for the pair $(1,R_h)$. On $[0,1]$ the function $\phi$ is strictly increasing, as its derivative has numerator $1-\sqrt x$ after clearing positive denominators. We will use

```math
 \phi(x)\ge x-\tfrac12 x^2-\tfrac23 x^{3/2}\qquad(x\ge0). \tag{10}
```

This follows from the elementary upper and lower logarithm bounds. For the numerical log comparisons in this proof one may use the rational series in Section 5.

## 4. The block inequality

Some axes have already reached their target lengths and will be held fixed. Call the others active. At the beginning of a step all active axes have the same length $s$. There is always at least one active axis, the eventual time axis. At this point permutation symmetry makes the transverse transfer spectrum the same for each active choice.

**Lemma 3 (one enlargement).** Suppose $s\ge50$, $2\le h\le 2s/3$, and in an active direction

```math
 R_h\le r\le 1/125 .
```

Choose an active direction to retain. Independently enlarge each of the other active sides to any integer between $s$ and $s'=\lceil3s/2\rceil$, leaving previously fixed sides unchanged. On this new transverse torus, in the retained direction,

```math
 R_h^{\rm new}\le 5 r,\qquad
 R_s^{\rm new}\le (5r)^{s/h}. \tag{11}
```

The second estimate includes every excited eigenvalue. The constants do not depend on the fixed sides.

*Proof.* Write $x^0$ for the starting four-tuple. Move the other active axes in some order, obtaining $x^j$ after $j$ moves, $0\le j\le k\le3$. Let $B_j$ be the transverse volume for any still unmoved active direction at that point. It equals $\mathrm{vol}(x^j)/s$. For each such axis the drop (8) and excited traces have common values $`d_j,R_{h,j},R_{s,j}`$ by symmetry of the unmoved axes. Write

```math
 b_j=B_j/B_{j-1}\le b_*:=151/100,\qquad
 v_j=B_j/B_0,\quad v_0=1 .
```

The bound holds because $s'/s\le3/2+1/(2s)$. For $`0\le i<k`$, let $z_i$ be the new length used in move $i+1$. Computing the density change in that moving direction gives

```math
 s B_i[F(x^i)-F(x^{i+1})]
  =\log(1+R_{s,i})-\frac{s}{z_i}\log(1+R_{z_i,i})
  \le\log(1+R_{s,i}). \tag{12}
```

In (12) the transverse sides of the moving direction agree up to permutation with those for the retained direction **before** that move. This is the use of isotropy.

Shorten the retained axis to $h$ in $x^j$ and denote the result by $\widehat x^j$. By (5), $F(\widehat x^j)\le F(\widehat x^0)$. Subtract $F(x^j)$ and telescope (12). For $j\ge1$,

```math
 \begin{aligned}
 d_j &\le v_j d_0+\frac{h}{s}
           \sum_{i=0}^{j-1}\frac{v_j}{v_i}\log(1+R_{s,i})\\
     &\le v_j\log(1+r)+\frac{h}{s}
           \sum_{i=1}^{j-1}\frac{v_j}{v_i}\log(1+R_{s,i}).
 \end{aligned} \tag{13}
```

The term $i=0$ cancels the negative log in $d_0$ **exactly**. This cancellation avoids paying twice for the initial excited spectrum.

Here are rational bounds for the remaining three moves. Set $`r_*=1/125`$. Define $`C_j,u_j`$ by the table, $`A_1=b_*`$, and for $j=1,2$ set
$`A_{j+1}=b_*(A_j+\frac23 C_j u_j)`$.

| $j$ | $C_j$ | $u_j$ | Strict lower bound on $`C_j-C_j^2/250-\frac23 C_j u_j-A_j`$ |
|---|---|---|---|
| 1 | $5/3$ | $29/250$ | $1/100$ |
| 2 | $14/5$ | $3/20$ | $1/100$ |
| 3 | $5$ | $1/5$ | $7/100$ |

Direct substitution gives the margins and $`u_j^2\ge C_j r_*`$. Inductively, (13) gives $`d_j\le A_j r`$. In fact $\log(1+r)\le r$, and for every prior $i\ge1$ the already proved $`R_{h,i}\le C_i r`$ gives
$`\log(1+R_{s,i})\le(C_i r)^{3/2}\le C_i u_i r`$
by (6). The factors $`v_j/v_i`$ are at most $`b_*^{j-i}`$. This is precisely the recurrence for $A_j$.

All $`A_jr_*`$ are less than $1/5$, so the first bound after (8) puts $R_{h,j}$ on the increasing branch of $\phi$. By (10) and the margins,

```math
 \phi(C_jr)\ \ge\
 r\left(C_j-C_j^2/250-\tfrac23 C_j u_j\right)> A_jr
 \qquad (0<r\le r_*). \tag{14}
```

Thus $`R_{h,j}\le C_jr`$. For $r=0$, (13) and the first bound after (8) inductively give zero. The case of no moves follows from the starting bound. Apply (6) to obtain (11). This proves the lemma.

### Iteration on arbitrary spatial rectangles

Let $s_0=L$, $h_0=h$, $`s_{j+1}=\lceil3s_j/2\rceil`$ and $`h_{j+1}=s_j`$. Then $`q_j=h_{j+1}/h_j\ge3/2`$. Set
$`\gamma=g_n(P_n(L))-\log(125)/h_0`$.
It suffices to treat $`\gamma>0`$. By (6)–(7),

```math
 R_{h_0}\le e^{-h_0 g_n(P_n(L))}=125^{-1}e^{-h_0\gamma}.
```

For any fixed spatial target with all sides at least $L$, at stage $j$ take time $s_j$ and spatial lengths $`\min(L_i,s_j)`$. Freeze each spatial axis as soon as its target is reached. The active axes are time and the remaining growing axes. The inductive assertion is
$`R_{h_j}\le r_j=125^{-1}e^{-h_j\gamma}`$.
In Lemma 3 retain time and move the other active axes to their next prescribed lengths. The new transfer is independent of the subsequent change of time length. Equation (11) gives

```math
 R_{h_{j+1}}^{\rm new}\le(5r_j)^{q_j}
    =25^{-q_j}e^{-h_{j+1}\gamma}
    \le125^{-1}e^{-h_{j+1}\gamma}. \tag{15}
```

After finitely many steps the transverse sides equal the target. Already at that step
$`(\lambda_1/\lambda_0)^{h_j}\le R_{h_j}\le e^{-h_j\gamma}`$.
This proves (2). The argument also allows an arbitrary subset of spatial axes to be fixed **at the start**, provided the initial purity bound is valid on that very starting rectangle and the other axes start at $L$. This observation will cover small target sides in the two-cube test.

The iteration supplies more than an operator norm. When $s_j$ is the first stage covering the largest target side, the entire excited trace at period $h_j$ is bounded by (15) or the initial estimate. At any integer $u\ge h_j$ it is at most $125^{-u/h_j} e^{-u\gamma}$ by (6). At earlier physical times the operator bound alone does not imply this trace bound.

## 5. Explicit thresholds and the two-cube extension

For $L=2n$ write $h=\lfloor4n/3\rfloor$. Always $h/n\ge 4/3-2/(3n)$. For $`P>1/2`$ put $G(P)=n g_n(P)$, which is independent of $n$ and increasing in $P$. The following rational lower bounds suffice to check Corollary 2.

| $P$ | Lower bound on $h/n$ | Strict lower bound on $G(P)-(n/h)\log125$ |
|---|---|---|
| $19/20$ | $599/450$ for $n\ge300$ | $1/128$ |
| $19/20$ | $4/3$ for $3\mid n$ | $1/64$ |
| $97/100$ | $98/75$ for $n\ge25$ | $9/20$ |

For a short certificate, bound $\sqrt{2P-1}$ down by respectively $94868329/10^8$ and $96953597/10^8$ by squaring. In $\log x$, $x\ge1$, put $z=(x-1)/(x+1)$ and use

```math
 0\le\log x-2\sum_{j=0}^{M-1}\frac{z^{2j+1}}{2j+1}
 \le\frac{2z^{2M+1}}{(2M+1)(1-z^2)}. \tag{16}
```

This is the integrated geometric series. For $G$, take $z$ equal to the indicated rational lower approximation and $M=256$. For $\log125=3\log5$, take $z=2/3$ and $M=64$ with the upper remainder. These rational comparisons are reproduced in the checker. The $9/16$ check in Section 6 uses $35355339/10^8$ as the lower radical bound.

Now suppose only the two-cube input (3) is given and each target side is at least $n$. Set $`S_i=\min(L_i,2n)`$ and $`B=\prod_i S_i`$. Using (5) twice gives

```math
 \begin{aligned}
 -\log P_n(\mathbf S)
 &=2nB[F(n,\mathbf S)-F(2n,\mathbf S)]\\
 &\le 2nB[F(n,n^3)-F(2n,(2n)^3)]
 =\frac{B}{(2n)^3}(-\log Q_n)
 \le-\log Q_n .
 \end{aligned} \tag{17}
```

Here $P_n(\mathbf S)$ means the same ratio as (1) on spatial sides $\mathbf S$, and $Q_n\le1$ by (5). Start at $s_0=2n$ with the smaller sides already frozen. Equations (7) and (15) now apply with $Q_n$ as a lower bound for the initial purity. This proves every row for the stated larger range of targets. In particular the $97/100$ row need not impose a divisibility condition.

The one-torus hypothesis can be much less restrictive than the total ratio. For example take the positive-transfer model $`Z(x)=1+e^{-c\prod_i x_i}`$ with $e^{-cn^4}=1/2$. At spatial side $2n$ the excited ratio at time $n$ is $2^{-8}$. Hence $`P_n(2n)=(1+2^{-16})/(1+2^{-8})^2>97/100`$, while $`Q_n=(1+2^{-16})/(3/2)^{16}<1/500`$. This example checks the logical separation of the two scalar inputs, without asserting such numerical values for Wilson theory.

## 6. Application at the physical cutoff

Let $\mathbf M_{N,k}$ be the selected spatial sides in sites and $a_N$ the mesh. At each regulator use the same coupling $`b_{N,p_k}`$ in the selected transfer and in every auxiliary partition function, even if the tuning rule would assign another coupling to a different physical torus. The only geometric restriction on the auxiliary spatial side $L$ is $`50\le L\le\min_i M_{N,k,i}`$. In particular no choice of a different continuum family is needed to apply the finite inequality.

For any such $L$ and $2\le n\le\lfloor2L/3\rfloor$, (2) gives

```math
 \frac{m_{\rm lat}(N,p_k)}{a_N}
 \ \ge\ \frac{1}{n a_N}
 \left[G(P_n(L))-\frac{n\log125}{\lfloor2L/3\rfloor}\right]_+ , \tag{18}
```

where $G(P)=0$ below or at $1/2$. One can maximize the right side over the allowed integer choices **at each regulator**. In particular, it suffices to find $`\tau_*,\eta>0`$ and $k_0$ such that for every $k\ge k_0$, for all $N\ge N_0(k)$, some pair has $`n a_N\le\tau_*`$ and bracket at least $\eta$. Then the requested one-step estimate holds with $`\Delta=\eta/\tau_*`$. There is no interchange of limits and no requirement of a common $N_0$ for all $k$.

Two additional consequences illustrate the scale dependence.

- If $L\ge16n$ and $P_n(L)\ge9/16$, then $h\ge10n$. The bracket is at least $1/4$ because $`G(9/16)>\frac14+\frac1{10}\log125`$, as checked by (16).
- For **any** fixed $\epsilon\in(0,1/2)$ a purity $\ge1/2+\epsilon$ suffices at bounded physical time if $h/n\ge2\log125/G(1/2+\epsilon)$. The bracket is then at least $G(1/2+\epsilon)/2$. Conversely, if the gaps in physical units tend to zero along a sequence with $n a_N$ bounded and $L/n\to\infty$, the measured purities must have upper limit at most $1/2$. This follows directly from (18).

The last statement is a necessary restriction on a hypothetical collapsing family. Thermal purity can itself be small on very large spatial tori due to multiplicity. Taking the aspect ratio large does not supply the required lower bound.

## 7. Sharpness tests for the abstract input

These examples isolate what follows from permutation symmetry and positive directional traces. They are not examples of $SU(2)$ Wilson measures.

**Measured rate.** For $Z(x)=1+e^{-c\prod x_i}$, $`c>0`$, every direction has a two-level spectrum $1,e^{-cB}$ at transverse volume $B$. Thus $`g_n(P_n(L))=cL^3=\inf_{L_i\ge L}m(\mathbf L)`$ for all $n$. In particular the coefficient of $g_n$ in (2) cannot be increased while retaining an absolute $O(1/L)$ loss.

**Why a threshold below one half cannot work in general.** Fix $`0<u<1`$, write $`V=\prod_i x_i`$, and consider

```math
 Z(x)=1+\prod_{i=1}^4(1+u^{x_i})^{V/x_i}. \tag{19}
```

For time $t$ at fixed transverse sides $`y=(y_1,y_2,y_3)`$ of volume $B$, set $`A(y)=\prod_{i=1}^3(1+u^{y_i})^{B/y_i}>1`$. Then
$Z(t,y)=1+A(y)^t(1+u^t)^B$.
This is a transfer trace with one level $1$ and the levels $A(y)u^j$ of binomial multiplicities $\binom Bj$, $0\le j\le B$. It has simple top $A(y)$ and
$m(y)=\min(\log A(y),-\log u)$.
On cubic transverse sides $M$ the former quantity is $3M^2\log(1+u^M)\to0$. Thus the infimum over arbitrarily large target tori is zero.

Strictly positive matrix entries can also be arranged for each directional transfer. In dimension $d$ sort these eigenvalues $`\lambda_0>\lambda_1\ge\cdots\ge\lambda_{d-1}>0`$. Let $E_j$ project onto block-constant vectors for nested partitions into $j$ nonempty parts, obtained by splitting one part at each step. The matrix
$`\lambda_{d-1} I+\sum_{j=1}^{d-1}(\lambda_{j-1}-\lambda_j)E_j`$
has the stated eigenvalues on the successive differences of the ranges. Each projection has nonnegative entries, and the term with $E_1$ makes all entries strictly positive.

Choose $L=n^2$. Then $B=n^6$, $B u^n\to0$ and $n\log A(L^3)\to0$. Both $Z(n,L^3)$ and $Z(2n,L^3)$ tend to two, so $P_n(L)\to1/2$ even with $L/n\to\infty$. A fixed threshold strictly below one half cannot guarantee a positive gap on all larger rectangles on these hypotheses. This example makes no claim about the exact endpoint $1/2$ or optimality of the constant 125.

## 8. A rational finite-integral test of the missing input

Here we specialize the shifted Taylor construction of [Physics Commons #4310, §§2 and 5](https://github.com/OpenRSI-Foundation/physics-commons/issues/4310) to a single spatial torus. This part only bounds the error of a finite integral prescription. It does not evaluate the physical partition functions.

Write $\xi(g)=\mathrm{Re}\mathrm{tr}_{\mathbf 2}(g)/2$, $`S_d(x)=\sum_{j=0}^d x^j/j!`$. Replace $k_b$ by $e^{-b}S_d(b(1+\xi))$. The ratio to $k_b$ is between $\alpha=e^{-2b}S_d(2b)$ and one since $e^{-x}S_d(x)$ decreases for $x\ge0$. Let $I_d(t,L;b)$ be the integral with the polynomial factors alone, and $M=12 n L^3$ the face count at time $2n$. With $`\widehat P=I_d(2n,L;b)/I_d(n,L;b)^2`$, the exponential prefactors cancel, giving

```math
 \alpha^M\widehat P\le P_n(L)\le\alpha^{-M}\widehat P . \tag{20}
```

For $`d+2>2b`$ the exponential tail gives

```math
 1-\alpha\le
 \frac{(2b)^{d+1}}{(d+1)!\,S_d(2b)}
 \frac{d+2}{d+2-2b}=:\rho_d .
```

Thus $(1-M\rho_d)\widehat P\ge19/20$ is a sufficient finite test. With rational $b$ all integrals are rational. In unit quaternion coordinates Haar is uniform on $S^3$. Odd component powers integrate to zero and even monomials with powers $2a_i$ integrate to
$`\prod_i(1/2)_{a_i}/(2)_{\sum_i a_i}`$,
where $(x)_j$ denotes the rising factorial. This follows by separating the radius and direction of four independent standard normals and taking even moments. Products and inverses of unit quaternions are polynomial in the real components.

If the actual coupling is enclosed by rationals $`b_-\le b\le b_+`$, monotonicity of the shifted polynomial at each face gives a lower bound with the numerator at $b_-$, denominator at $b_+$, and the common relative-error floor computed at $b_+$. Indeed the omitted prefactors cancel at the true $b$, and $\alpha$ decreases with $b$. This avoids transferring a certificate silently between different couplings.

For example at $b=20$, $n=300$, $L=600$, the first degree giving $M\rho_d\le10^{-4}$ by this bound is 102. The checker encloses $M\rho_{101}$ in $[0.0001444333,0.0001444334]$ and $M\rho_{102}$ in $[0.0000557502,0.0000557503]$. The actual integral ratio is not calculated. Even when $b=O(\log L)$ and $n\le L$, the degree needed to make the relative allowance small is only $O(\log L)$ since for $d+1\ge4 e b$ the unnormalized first tail term is at most $2^{-(d+1)}$ by the elementary factorial bound, and the remaining geometric factor is bounded by two. This degree estimate says nothing about the complexity of integrating the resulting polynomial over all links.

## 9. Scope

The block inequality addresses the alternative explicitly requested in the [YM-E1 contribution criterion](https://openrsi.foundation/openrsi-physics/data/yangmills.json). All large-volume conclusions have the quantifiers of (18) once the corresponding input holds. Neither a lower bound on the measured purity along the selected tuning nor a proof that the optimized bracket stays positive has been obtained. The examples in Section 7 concern abstract transfer systems. They do not decide the physical gap. The finite checker is independent arithmetic evidence for specific steps, and the analytic argument requires expert review.

STATUS: PARTIAL

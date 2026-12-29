# How long can filtering fail before a PPT state violates a Bell inequality?

**PC-3114 / PC-003114 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result

Write $K_f$ for the first copy count giving a violation with the preprocessing of the [problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-003114/), and $K_0$ for the first without preprocessing. Use infinity if there is none. All setting and outcome lists can be arbitrary finite lists. A local behavior is a mixture of products of local response laws, with mixing probabilities independent of the settings.

**Theorem.** In fixed dimensions $3\times3$, even among positive definite states with positive definite partial transpose for which $K_0$ is finite, $K_f$ is unbounded. More quantitatively, let indices run modulo 3, write $P_{ij}=|ij\rangle\langle ij|$, and set

$$
 D=\sum_{i\ne j}|ii\rangle\langle jj|,\qquad
 R(a,b,c,z)=\sum_i (aP_{ii}+bP_{i,i+1}+cP_{i+1,i})+zD .
$$

Take $0<t\le 1/100$ and define

$$
 R_t=R(49/450,28/450,73/450,37/450+t),\qquad
 C_t=(1-t)R_t+t I_9/9.
$$

For $R_t$ itself and **every** Hermitian trace-one $\rho$ in the closed trace-norm ball $\|\rho-C_t\|_1\le t/100$,

$$
 \boxed{\quad \frac{1}{108000t}<K_f(\rho)\le K_0(\rho)
 \le \min\{n\in\mathbb N:n\ge6,\ (1+5t)^n>225 n^2\}.\quad}                 \tag{1}
$$

Here the notation includes $R_t$ separately from the ball. All these operators are strictly PPT entangled states. At $t=1/10800000$, for example, no protocol works on the first **100** copies, yet **108,000,000** copies suffice without a filter. The large number is an upper bound. The upper test uses binary outcomes and at most $8\cdot 3^{12n}$ settings per side. The lower bound covers even arbitrarily rare success and collective local operations.

Both copy counts have logarithmic growth exponent one in inverse trace-norm distance to the separable set, uniformly over these balls. More precisely, for that distance $s$ they are $\Omega(1/s)$ and $O(\log(1/s)/s)$ as $s\downarrow0$. The possible logarithmic gap is open here.

**Family classification.** Within the *entire* real three-parameter family $R$ with $3(a+b+c)=1$ and PPT, put

$$
 S=a+b+c,\qquad h=\sqrt{a^2+b^2+c^2-ab-bc-ca},\qquad Z=(S-h)/3.
$$

There is a violation for some number of copies if and only if $z>Z$, precisely the entangled region. No filtering is needed there. For $\delta=z-Z>0$, put $w=9(2Z-a)$. Then $w>0$ and

$$
 \frac{w}{54000\delta}< K_f(R)\le K_0(R)
 \le \min\{n\ge6:(1+6\delta)^n>225n^2\}.                              \tag{2}
$$

The family conclusion extends to invertible local filtering orbits for $K_f$ by composing filters and their inverses, rescaled to contractions. A separable state stays separable under tensor powers and conditioning on product branches. This proves the negative direction on the separable region once the decomposition below is established.

**Many parties.** Section 7 extends (1) to every fixed party count, with entanglement across every cut and full separability of every proper marginal.

**Scope and antecedents.** This settles a subclass and rules out a uniform budget even within the activatable states. It leaves the universal, state-dependent question open. Section 8 lists the sources. The PPT/realignment geometry of this slice has been studied before [4]. We give a constructive separable decomposition. The upper argument builds on Kuprel's sign probes [5], with explicit copy and setting bounds. The lower argument adapts the selected-parent and antisymmetric transfer method of Zhang and Cui [6,7]. Their two-ququart result does not require eventual violation. The erasure construction of [5] gives delayed violation for unfiltered tests, but projecting away the flag recovers its source on a single copy. Here we correct only on a component spanning the perturbation, and allocate a separate share of the separable reference to each subset of perturbed sites. This last step changes an exponentially small sufficient perturbation in the copy budget into one of order its reciprocal.

## 2. The qutrit slice

With nonnegative $a,b,c$, positivity and PPT together amount to

$$
 -a/2\le z\le a,\qquad z^2\le bc.                                      \tag{3}
$$

Indeed the equal-index block has eigenvalues $a+2z,a-z,a-z$, and transposing Bob replaces the coherences by three blocks with diagonal $b,c$ and off-diagonal $z$. Write $\mathcal R(X)_{(i,i'),(j,j')}=X_{ij,i'j'}$. On products this realignment gives an outer product of vectorized matrices. Its trace norm is at most one on product density matrices by the Hilbert–Schmidt norm bound, hence also on their convex hull. For $R$ there are six scalar entries $z$ and a circulant block $L$ with first row $(a,b,c)$ and following rows shifted right. With $P$ the all-ones matrix divided by three,

$$
 L^*L=S^2P+h^2(I-P),\qquad \|\mathcal R(R)\|_1=S+2h+6|z|.
$$

For positive $z$ this exceeds one precisely for $z>Z$. An explicit real orthogonal test matrix $T$ is identity on the six coordinates and $P+(L-SP)/h$ on the diagonal block (identity if $h=0$). Its Frobenius pairing with $\mathcal R(R)$ is $1+6(z-Z)$. For complex perturbations use the same pairing $\langle T,X\rangle=\operatorname{tr}(T^*X)$.

Here is a separable decomposition for the rest. Use independent uniform unit phases $v_i$ and average projectors onto $x\otimes y$ with opposite phases on the two factors. Only the populations and equal-index coherences survive. The flat choice $x=v/\sqrt3,\ y=\bar v/\sqrt3$ gives the state

$$
 F=R(1/9,1/9,1/9,1/9).
$$

For any real $r$ and $B,C\ge0$ with $BC\ge r^2$ there is a separable unnormalized operator $R(2|r|,B,C,r)$. For $r=0$ this is diagonal. Otherwise on each oriented pair $i,j=i+1$ use a product with coefficient matrix, restricted to rows and columns $i,j$,

$$
 \begin{pmatrix}\sqrt{|r|}&\sqrt B\\ r/\sqrt B&\operatorname{sgn}(r)\sqrt{|r|}\end{pmatrix}.
$$

It has rank one. Apply the opposite phases to rows and columns, average, sum the three contributions, and add $(C-r^2/B)P_{ji}$ for each pair. This gives the assertion. Fifth roots suffice for these averages.

If $z\le a/2$, (3) lets us use this pair construction with $r=z$ and fill in the remaining diagonal. If $a/2<z\le Z$, subtract $9u F$ with $u=2z-a$. The remaining parameters are $2r,B,C,r$ with $r=a-z,\ B=b-u,\ C=c-u$. We have

$$
 BC-r^2=ab+bc+ca-2Sz+3z^2=((S-3z)^2-h^2)/3\ge0,
 \qquad B+C\ge 2z-2u\ge0 .
$$

So $B,C\ge0$ and the construction applies. Finally, if $z>Z$ in (3), necessarily $Z>a/2$. Indeed $z>a/2$ by separability below that value, and $bc\ge z^2>a^2/4$. At $z'=a/2$ the displayed quadratic is $bc-a^2/4>0$ and $S-3z'=b+c-a/2>0$. Thus $Z>a/2$. Also $Z<z\le a$ and $Z^2\le bc$. In particular

$$
 \sigma=R(a,b,c,Z)=wF+\text{a positive separable remainder},\qquad
 R=\sigma+\delta D,\qquad w=9(2Z-a)>0 .                               \tag{4}
$$

This particular decomposition supplies the positive weights for the filtering proof.

## 3. A weighted frame on just the required subspace

Let $A=vv^*/3$, $B=\bar A$ for three independent uniform fifth roots. We use the same letters for products of $j$ independent draws. Let $\mathcal V$ be the real Hilbert space of Hermitian $3\times3$ matrices with constant diagonal, with inner product $\operatorname{tr}(HK)$. Work on $\mathcal V^{\otimes j}$ over the reals. It contains $B$ and every off-diagonal Hermitian matrix on one site for $j=1$. For density matrices $e,f$ on the $j$ input sites, including entangled ones, write $q_e=\operatorname{tr}(eA)$ and

$$
 G_e H=\mathbb E[q_e\langle H,B\rangle B],\qquad
 G_{ef} H=\mathbb E[q_e q_f\langle H,B\rangle B].
$$

We need the three positive-operator bounds

$$
 G_e\succeq 81^{-j}I,\qquad G_{ef}\succeq 972^{-j} I,\qquad
 G_{ef}\succeq 72^{-j}G_e.                                            \tag{5}
$$

For one site take $e,f$ pure by linearity, so the weights are $|\ell(v)|^2/3$ for linear forms whose coefficient vectors have Euclidean norm one. Multiply $\langle H,B\rangle$ by $v_0v_1v_2$ to get a polynomial $p$. Its coefficients are $\operatorname{tr}H/3$ at $(1,1,1)$ and the six off-diagonal entries divided by three at the permutations of $(2,1,0)$. Ordinary squared coefficient norm equals mean squared modulus even after multiplication by up to two linear forms, since individual exponents range from 0 to 4.

In the factorial-weighted squared norm $\|p\|_*^2=\sum_\alpha \alpha! |p_\alpha|^2$, multiplication by a unit linear form cannot decrease the norm. Its adjoint is the corresponding conjugate-coefficient derivative, and the derivative commuted past multiplication contributes the identity, so $\|\ell p\|_*^2=\|p\|_*^2+\|\ell^*p\|_*^2$. Initially $\|p\|_*^2\ge 2\|H\|_2^2/9$ since the diagonal is constant. Here $\|\cdot\|_2$ denotes Hilbert–Schmidt norm. The largest factorial weights after one and two multiplications are 6 and 24 respectively. This gives $2/(9\cdot3\cdot6)$ and $2/(9\cdot9\cdot24)$. Comparing the two-form ordinary norm to the one-form ordinary norm directly gives a ratio at least $1/(3\cdot24)$ including the extra weight normalization.

For the first two bounds on products, condition on all but the first site. Compress each input matrix against the remaining $A$ projectors. The resulting positive matrices have traces equal to the remaining weights for the partial traces of the inputs. Apply the one-site inequality with these trace factors. Expand $H=\sum_\nu H_\nu\otimes H'_\nu$ in a real orthonormal basis on the first site. The squared norm on the right becomes $\sum_\nu\langle H'_\nu,B_{\rm rest}\rangle^2$, so induction proves the bounds. For the third inequality, remove one site at a time from the $f$ weight only, keeping $q_e$ intact. Conditional on the other sites the one-site comparison replaces $q_f$ by the weight of its partial trace and costs a factor 72. Zero compressions follow by homogeneity. This proves (5).

## 4. Locality after arbitrary filtering

For a Hermitian input operator $X$ on two labs define its conditional operator on Bob by $M_X(e)=\operatorname{tr}_A[(e\otimes I)X]$. It suffices to reproduce these conditional operators for every refinement of a selected effect on Alice, by summing positive multiples of the same Bob states with the same total weight at each hidden label for every setting. Indeed, if the selected effect is $t_0e$ with $\operatorname{tr}e=1$, pull a later POVM back through the selected map. Its effects are $t_0p_i e_i$ with $p_i>0,\ \sum p_i=1,\ e=\sum p_i e_i$, after dropping zero effects. The weight of each label at the selected effect, multiplied by $t_0$ and by the trace of Bob's selected map on its assigned state, gives the unnormalized prior. Alice samples children by their fractions of the parent weight. Bob measures the normalized image of his assigned state. This reproduces the successful joint weights by linearity, and their total is the success probability. Zero-weight labels can be discarded. In particular the prior is fixed before the settings.

We will use this property also for auxiliary Hermitian operators, where only the representation of conditional operators matters. It is closed under positive sums and under tensoring with a positive separable operator. For the latter, expand the extra factor into product states with weights. For each term compress all Alice effects against her added state, retaining additivity, and append Bob's added state to each Bob label. One can use the unnormalized effects throughout, normalizing each nonzero parent and child by its own trace as above. These observations do not assume closure under tensoring two arbitrary local models.

### One correction on a block

Consider $F^{\otimes j}+\lambda D^{\otimes j}$. On a density direction $e$ its conditional operator is $\mathbb E q_e B+R_e$, where $R_e=\lambda M_{D^{\otimes j}}(e)$. On one site the latter map without the scalar is transpose followed by removal of the diagonal. Consequently on $j$ sites its image lies in $\mathcal V^{\otimes j}$ and $\|R_e\|_2\le|\lambda|$ by Hilbert–Schmidt contraction. No positivity of the auxiliary operator is assumed.

Choose $K=G_e^{-1}R_e$ and $h_{\rm par}=\langle K,B\rangle$. At the parent use density $q_e(1+h_{\rm par})$ relative to the phase law. It gives the desired operator. For any split $e=\sum_i p_i e_i$, put $q_i=q_{e_i}$, $G_i=G_{e_i}$, $G_{il}=G_{e_i e_l}$ and set

$$
 C_i=R_{e_i}-G_i K,\qquad
 H_{il}=G_{il}^{-1}(C_i-C_l),\qquad
 h_i=h_{\rm par}+\sum_l p_l q_l\langle H_{il},B\rangle .
$$

We have $\sum_i p_i C_i=0$ and $H_{il}=-H_{li}$. The child densities $p_i q_i(1+h_i)$ therefore sum pointwise to the parent density. Their Bob moments divided by $p_i$ are correct because the additional terms give $\sum_l p_l(C_i-C_l)=C_i$.

To bound the corrections, $\|K\|_2\le81^j|\lambda|$. To keep the estimate independent of the child trace fraction, use $G_i\preceq3^{-j}I$ since $\|B\|_2=1$ and $\mathbb E q_i=3^{-j}$. Using (5) gives

$$
 \begin{aligned}
 \|G_{il}^{-1}G_iK\|_2
 &\le \|G_{il}^{-1/2}\|_{\rm op}
       \|G_{il}^{-1/2}G_i^{1/2}\|_{\rm op}
       \|G_i^{1/2}K\|_2\\
 &\le (81\sqrt{972\cdot72/3})^j|\lambda|
 \le 12400^j|\lambda|.
 \end{aligned}
$$

The same bound holds for $l$. Since $\sum_l p_l q_l=q_e\le1$,

$$
 |h_i|\le (81^j+2\cdot972^j+2\cdot12400^j)|\lambda|
 \le 27000^j|\lambda|.
$$

Thus $|\lambda|\le27000^{-j}$ suffices for all weights to be nonnegative, including the parent. This completes the representation.

### Allocation over subsets

By (4), $\sigma^{\otimes j}-w^j F^{\otimes j}$ is separable and positive. Hence the preceding property holds for

$$
 \sigma^{\otimes j}+(w/27000)^j D^{\otimes j}.
$$

For each nonempty subset $J$ of $k$ copies, take this operator on its $j=|J|$ sites, tensor $\sigma$ on the others and give it weight $(27000\delta/w)^j$. Give the unmodified $\sigma^{\otimes k}$ the remaining weight. The sum is **exactly** $(\sigma+\delta D)^{\otimes k}$. For $k\delta\le w/54000$ the total weight used for nonempty subsets is at most $\sum_{j=1}^k (27000k\delta/w)^j<1$. This pays for all mixed terms with one separable reference. It proves the desired conditional representation on the physical tensor power. Exchanging Alice and Bob gives the same argument by swapping $b,c$.

Each full transcript of pre-setting local operations and classical communication is a product branch. Mix the local behaviors with probabilities conditioned on success, retaining any classical flags for later local choices. The same reasoning applies to separable success maps by expanding product Kraus terms. Positive-success limits preserve the conclusion since the local polytope for each finite experiment is closed and conditioning is continuous at positive success. This also covers protocols approximated by truncating arbitrarily long transcripts. No bound depends on success probability. This proves the lower bound of (2).

## 5. A quantitative binary Bell test

We include a self-contained version of the sign argument [5]. For any two-qutrit state $\omega$ and any real orthogonal $T$ with real score $u=\langle T,\mathcal R(\omega)\rangle>1$, each $n\ge6$ with $u^n>225n^2$ suffices. Set $d=3^n$. Use $T_n=T^{\otimes n}$ with pairs of matrix indices regrouped by laboratory. The score of $\omega^{\otimes n}$ equals $u^n$.

For independent uniform sign vectors $s,t'\in\{\pm1\}^d$ and independent uniform $c'\in\{1,i\}$ let a setting $x$ specify

$$
 v_x=s+c't',\qquad P_x=v_xv_x^*,\qquad
 \chi_x(a,b)=c't'_a s_b.
$$

Measure the yes effect $P_x/(4d)$ and its complement. This is valid since $\|v_x\|^2\le4d$. The identities
$$
 \mathbb E P_x=2I,\qquad
 \mathbb E[\chi_x(a,b)(P_x)_{ji}]=[a=i][b=j]                            \tag{6}
$$
follow from the second moments of the two independent sign vectors, zero first moments and $\mathbb E[(c')^2]=0$. Below we use a smaller setting law preserving (6).

For independent settings $x,y$ on the two sides let $p(x,y)$ denote the yes–yes probability, $m=\mathbb E p$, and $Q=\mathbb E[p(x,y)\chi_x\chi_y^{\mathsf T}]$ with the arrays flattened into columns. By (6) the quantum values are
$$
 m=1/(4d^2),\qquad Q=\mathcal R(\omega^{\otimes n})/(16d^2).
$$

We require that for every complex array $A$ of Euclidean norm one the setting law satisfies
$$
 \mathbb E (|\textstyle\sum A_{ij}\chi_x(i,j)|-6n)_+\le\eta=3/(64d^2).   \tag{7}
$$
Then for a local response $0\le f\le1$, duality gives $\|\mathbb E f\chi_x\|_2\le6n\mathbb E f+\eta\le6n(\mathbb E f+\eta)$. Applying this on both sides of each product response and averaging proves the linear Bell inequality
$$
 \operatorname{Re}\langle T_n,Q\rangle-36n^2 m\le 108n^2\eta .            \tag{8}
$$
Indeed the cross terms cost at most $2\eta+\eta^2\le3\eta$. The quantum substitution would imply $u^n\le 36n^2(4+144/64)=225n^2$.

For the full sign law, writing $Y=\sum A_{ij}\chi_x(i,j)$, one has $\mathbb E|Y|^{2r}\le r^{2r}$ for positive integers $r$. In detail, for vectors $a_i$ in a real Hilbert space, expand $\|\sum_i s_i a_i\|^{2r}$ into $r$ inner products. Only even multiplicities survive. Bound each term by the product of norms, then count every surviving tuple at least once by pairing equal indices. Each pairing contributes $(\sum_i\|a_i\|^2)^r$ and there are $(2r-1)!!\le r^r$ pairings by arithmetic-geometric mean. Apply twice, first conditionally to the complex scalar sum, then to the vector of its coefficients, viewing complex spaces as real ones. Taking $r=2n$ bounds the mean tail in (7) by $6n/3^{4n}\le1/(64d^2)$ since $384n\le9^n$ for $n\ge6$. This already proves the copy bound with a completely explicit finite test.

### Reducing the number of settings

Here is a separate existence argument for the stated setting count. Let $h_0$ be the least power of two strictly larger than $d$. Use as masks the $h_0$ rows of the sign matrix $((-1)^{a\cdot b})$ over binary strings of length $\log_2 h_0$, restricted to $d$ distinct nonzero columns. Multiply each of two fixed sign vectors by an independently uniform mask, and include both phases. Such a block has at most $2h_0^2$ settings. The columns have mean zero and are orthogonal by cancellation of binary characters, which gives (6). In a term with three signs from one vector and one from the other, the lone sign has mean zero.

Draw $M$ independent blocks by choosing the two initial signs uniformly per block. Average the blocks equally. For a fixed $A$ the block mean in (7) lies in $[0,d]$ by Cauchy–Schwarz and has expectation at most $1/(64d^2)$. The probability of exceeding this bound by another $1/(64d^2)$ in the empirical average is at most $\exp[-M/(2048d^6)]$. To see this, the log moment generating function of a centered block has second derivative the variance under exponential reweighting, at most $d^2/4$ by comparison to the midpoint. Integrate twice, use independence and apply exponential Markov with parameter $4/(64d^4)$.

Take $M=d^{10}$. A $1/(64d^3)$-net of the unit sphere in real dimension $2d^2$ has size at most $(1+128d^3)^{2d^2}$ by packing disjoint balls of half the mesh around a maximal separated set. The union bound is strictly less than one. Indeed $d^2>4096\log(1+128d^3)$ for $d\ge729$.
For example $\log(1+128d^3)\le\log129+3n\log3<5+6n$, and $9^n>4096(5+6n)$ follows from $n=6$ by induction. By the $d$-Lipschitz bound in $A$, extending from the net costs at most $1/(64d^2)$ more. Thus (7) is possible with at most $2h_0^2 M\le8d^{12}$ settings. This is an existence bound for a smaller menu. The full sign law above needs no search.

## 6. Constants, robustness and rate

For the example, $h=39/450$, $Z=37/450$, $w=1/2$. Strict inequalities in (3) persist to $t=1/100$ since $37+450/100<49$ and $(37+450/100)^2<28\cdot73$. Thus (2) gives (1) for $R_t$.

Write a member of the ball as $(1-t)R_t+t\tau$ with $\tau=I_9/9+E$, $\operatorname{tr}E=0$, $\|E\|_1\le1/100$. In a product of two orthonormal Hermitian bases the sum of absolute expansion coefficients of $E$ is at most $9\|E\|_2\le9/100<1/9$. Each basis element has operator norm at most one. For any two such elements $U,V$, $I\otimes I\pm U\otimes V$ is separable positive by averaging $(I+U)\otimes(I\pm V)$ and $(I-U)\otimes(I\mp V)$. Allocate identity by the absolute coefficients, leaving a positive multiple of identity. Thus $\tau$ is separable. Strict PPT follows. The expansion of any power of this mixture has only powers of $R_t$ of no greater length with separable additions, covered by Section 4.

With the $T$ of Section 2, the white state scores $1/3$, the score on a Hermitian perturbation is real by conjugate pairing and $\|T\|_2=3$. Realignment preserves Hilbert–Schmidt norm. The ball therefore scores at least
$$
 (1-t)(1+6t)+t(1/3-3/100)\ge1+5t.
$$
This proves entanglement and completes (1) by Section 5. More generally the witness bound and comparison to $\sigma$ or $(1-t)\sigma+t\tau$ give $5t/3\le s\le4t$, since the nonzero eigenvalues of $D$ are $2,-1,-1$. In (2) the same argument gives $2\delta\le s\le4\delta$ for that slice. For (1), $\log(1+5t)\ge4t$ on this interval. Taking $n=\lceil t^{-1}\log(1/t)\rceil$ for all sufficiently small $t$ gives $(1+5t)^n\ge t^{-4}>225n^2$. Thus $\log K/\log(1/s)\to1$ for both counts. For fixed $a,b,c$ admitting a PPT entangled point the same exponent follows from (2) as $\delta\downarrow0$.

In the numerical illustration $m=2160000$ gives $5t=1/m$. The first four terms in the binomial expansion give $(1+1/m)^m>5/2$. Therefore at $n=50m$, $(1+5t)^n>(5/2)^{50}>225n^2$. The lower cutoff is exactly $1/(108000t)=100$.

## 7. Many parties with separable proper marginals

**Corollary.** For every fixed number $p\ge3$ of parties there are strictly PPT states entangled across *every* nontrivial cut, with *every proper marginal fully separable*, satisfying (1) with the same constants. For each fixed $p$ the local dimensions are independent of $t$. This addresses full separability as in the card. We make no claim about exclusion of convex mixtures over different biseparable cuts.

Here is an explicit extension for any tree on the parties. Place an independent copy of $R_t$ on each edge. For each edge $e$ orient it once, and for each vertex $v$ outside its two endpoints draw an independent uniform label $g_{ev}\in\mathbb Z_3^2$. Store it in a nine-dimensional classical register at $v$. On the head system of the edge apply $X^r Z_{\rm ph}^s$ where $(r,s)=\sum_v g_{ev}$ modulo three, $X|j\rangle=|j+1\rangle$ and $Z_{\rm ph}|j\rangle=\exp(2\pi i j/3)|j\rangle$. Average the joint state, retaining all labels. Thus the dimension at degree $d_v$ is $3^{d_v}9^{p-1-d_v}$.

In each classical block we have a product of unitarily rotated edges. Under partial transpose on a subset, an edge is unchanged, fully transposed or partially transposed, up to unitary conjugation. Each case is positive definite. All label tuples have positive weight, giving strict PPT. Local measurements of all flags and communication before the settings allow the rotations to be undone exactly. Every cut crosses an edge, and tracing down to that edge after undoing the rotations gives an entangled pair. This is impossible from a state separable across that cut.

If any vertices are lost, each surviving intact edge lacks at least one independent label. Even conditional on all retained labels the missing sum is uniform, independently for distinct edges. Averaging the nine rotations kills off-diagonal matrix units by the phase sum and takes each diagonal unit to $I_3/3$ by the shifts. Thus each such edge is a product. Edges with just one retained endpoint contribute only a one-site state (the edge marginals here are maximally mixed). After averaging the retained labels we have full separability.

For the lower bound condition mathematically on all labels of all copies, absorbing the fixed rotations and classical inputs into the local operations. Fix a product success transcript. Root the tree anywhere and proceed from the leaves to the root. At a leaf, use Section 4 on its $k$ edge copies for the selected effect and all subsequent measurements. This gives a setting-independent parent distribution with unnormalized masses and conditional quantum states on the parent vertex. When a vertex has already received these states from its children, compress its pulled-back effects against their product. The resulting positive effects on its own edge to its parent still sum to the same selected effect for every setting. Apply Section 4 again in that direction. At the root simply use the Born rule with the received states. More explicitly, multiply the unnormalized parent masses for all non-root vertices (each conditional on the incoming labels) and the root success weight. This defines a joint prior independent of all settings. Given the entire collection of labels, each vertex uses its own child-to-parent weight ratio for its outcome, or its conditional Born probability at the root. Summing from the leaves in the conditional-operator identities gives exactly the successful joint probabilities, since the identities hold against every operator on the remaining systems. The prior has total mass equal to the success probability. Normalizing and mixing transcripts and flag tuples proves the lower bound with no dependence on tree size.

For the unfiltered upper bound select one edge. Each other party has one binary test, reporting whether all its labels for this edge on the $n$ copies are zero. The endpoints perform Section 5 on that edge only. Conditional on all bystanders reporting yes, an event of probability $9^{-n(p-2)}$, the tested registers have exactly $R_t^{\otimes n}$. In a local model this conditioning only reweights the hidden variable independently of the two settings, so (8) must hold conditionally. Equivalently multiply its constant by the probability of the event and replace the pair probabilities by joint probabilities with the event. This is a linear Bell inequality on the **unconditional** table and is violated. No run need be discarded. This proves the corollary.

## 8. Sources and verification scope

1. L. Tendick, H. Kampermann and D. Bruß, [Activation of nonlocality in bound entanglement](https://arxiv.org/pdf/1904.07899), Fig. 1 and concluding discussion of the inverse question.
2. T. Vértesi and N. Brunner, [Disproving the Peres conjecture](https://arxiv.org/pdf/1405.4502), the bipartite PPT violation.
3. L. Masanes, [Asymptotic violation of Bell inequalities and distillability](https://arxiv.org/pdf/quant-ph/0512153), preprocessing and the CHSH restriction. Our binary tests use many settings.
4. R. A. Bertlmann and P. Krammer, [Entanglement witnesses and geometry of entanglement of two-qutrit states](https://arxiv.org/pdf/0901.4729), Eq. (82), Fig. 8 and discussion after Eq. (104) on numerical reconstruction. In the Bell basis the equal-index sector has weights $a+2z,a-z,a-z$, and the other two sectors have constant weights $b,c$.
5. B. Kuprel, [Many-copy Bell nonlocality from the realignment criterion](https://github.com/Kuprel/oqm-n12/blob/ee77490c0a9a9b4aed3fb3ea122fc3dbaec55ff0/N12.tex), public manuscript, Theorems A and B, [discussion](https://github.com/jpbruneton/open_quantum_problems/issues/189).
6. X. Zhang and Z. Cui, [No uniform copy bound for filtered Bell tests of PPT states](https://github.com/DelicateNorman/pc-8340-preselection/blob/7c1fde56ef88fc5716faf7404c39fac6e5887b44/submission/proof.md), public [PC-8340 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/3293), §§2–4.
7. X. Zhang and Z. Cui, [PPT entangled links that remain local on every network of bounded degeneracy](https://github.com/DelicateNorman/pc-8564-sparse/blob/9ac1ac60cab1689d740b9cf973f18ea9b7021a18/submission/proof.md), public manuscript, §§3–4.

The public Physics Commons repository search on 2026-12-29 covered issues and pull requests, including closed records, under PC-3114, PC-03114 and PC-003114, the title phrase “inverse Peres”, and the main tree by path. No competing solution filed for this card surfaced. The related submission [6] mentions this card. This dated search cannot guarantee priority.

The standalone verifier checks the finite algebra and inequalities, including sign decoding, the weighted-frame constants, concrete postselection and transfer identities, and the phase and shift averages used on trees. The arguments for arbitrary filters, all copy counts and existence by the probabilistic method are mathematical proofs above. The program does not enumerate the large Bell menus or assert a machine formalization of the analytic proof.

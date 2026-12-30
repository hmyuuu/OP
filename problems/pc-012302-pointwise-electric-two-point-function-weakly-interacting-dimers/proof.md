# A small-charge electric correlator for interacting square dimers

## 1. Statement and strategy

**Proposed Full Solution to [Physics Commons PC-12302](https://openrsi.foundation/openrsi-physics/commons/p/PC-012302/).**

Use the unit square grid, perfect matchings, weight $\exp(\lambda P)$ with one unit of $P$ per plaquette with two parallel dimers, and the zero-slope liquid state of the question. We use the prescription in which the volume limit precedes removal of the horizontal modulation. The question specifies the direct periodic prescription as another realization of this state. No assertion about arbitrary Gibbs measures or boundary conditions is needed. Work in lattice units, with the white-on-right convention in the question. Write $H_{xy}=h(x)-h(y)$ and $\kappa_j$ for an ordinary cumulant.

**Theorem.** There are $\lambda_0,a>0$ such that, for real $|\lambda|<\lambda_0$ and $|\alpha|<a$, as $r=|x-y|\to\infty$,
$$
 \langle e^{i\alpha H_{xy}}\rangle_\lambda
 =r^{-K(\lambda)\alpha^2/(2\pi^2)}(A_\lambda(\alpha)+o(1)).
$$
The amplitude is positive, even, real analytic in the charge and independent of direction and face parities. In fact there is a finite $B_\lambda$ and there are numbers $b_j$ such that
$$
 \begin{split}
 \kappa_2(H_{xy})&=K(\lambda)\pi^{-2}\log r+B_\lambda+o(1),\\
 |\kappa_j(H_{xy})|&\le j! C^j,\qquad
 \lim_{r\to\infty}\kappa_j(H_{xy})= (1+(-1)^j)b_j,\quad j\ge3,\\
 A_\lambda(\alpha)&=\exp\left(-B_\lambda\alpha^2/2+
       2\sum_{j\ge4,\ j\ {\rm even}} b_j(i\alpha)^j/j!\right).
 \end{split}                                                     \tag{1}
$$
We give a convergent definition of the $b_j$ using finite averages of the height.

The main issue is uniformity in $j$. Even bounds at every fixed order would allow a shrinking disk of analyticity. We replace a point by a telescoping sequence of compact flows. A support restriction on the **sum** of momenta entering a subtree permits averaging all its source arguments by one common translation. The spatial norms $3$ and $3/2$ give a gain $4/3$ per scale on a branch carrying several sources, enough to sum the tree labels. This gives an exponential bound in the order per smallest spatial scale. A separate estimate using comparison with the reference model can be much more expensive in the order. It is used only for the tail in that scale.

## 2. Inputs from the constructive theory

Here and throughout, **G** denotes [Height fluctuations in interacting dimers, arXiv:1406.7710v4](https://arxiv.org/pdf/1406.7710v4), [published version](https://doi.org/10.1214/15-AIHP710). Equation numbers prefixed by G refer to the arXiv version. We specify the external results used, including estimates within proofs, since the fixed-order height theorem alone does not suffice. Constants $C$ may increase between inequalities. The weak-coupling interval can be decreased a finite number of times, independently of the order. We use the standard Hölder and Young inequalities on counting measure, dominated convergence and the analytic identity theorem.

* G Theorems 1 and 2 give the bounded variance remainder and the two-bond formula used in §8. We use the massless symmetries, including diagonal reflection (G Appendix B, symmetry 5, and G §7.1). In the expansion the massless values are obtained on each fixed set of scales and the reflection is preserved at every integration. Translation invariance is part of the state specification. Consequently the mean occupation is $1/4$, by reflection, translation and close packing.
* G (2.53)–(2.57), (2.65)–(2.67), (6.51)–(6.52), (6.57)–(6.65), (7.1)–(7.5) give the connected expansion for finite sources. In it the source on a bond is $J=e^A-1$ when the exponent in the probability generating function is $\sum_e A_e n_e$. We take homogeneous coefficients, before multiplication by the differentiation factorial. Coincident $J$ slots are allowed, as in the discussion following G (3.6). Equivalently take the formal logarithm in $J$ of the multiaffine occupation generating function. The thermodynamic and massless limits here are coefficientwise. Convergence of the height series at nonzero charge will be proved in §9.
* We use the dimensional kernel estimate G Proposition 8, especially (6.68)–(6.69), the counting bounds around (6.60)–(6.61) and (6.71), the propagator split of Remark 17 and §7.1, and the running constants of Proposition 10. We describe the precise form below.
* Our one use of the continuum cancellation is the separated-source comparison G §7.2.1, based on G Propositions 11–12. The tree-level inputs are the bound G (7.6), the identification of the reference trees immediately before G Proposition 11 and in cases (a)–(c) after G (7.11), and the reference cancellation G (6.94), (7.9). Section 5 tracks the dependence on the order through that argument. We require no continuum identity on a coincidence set.

### Tree conventions and bounds

A term of degree $q$ in $J$ is a kernel $W$ in $q$ bond positions (initial lattice vertices of positively oriented bonds) and directions, with a rooted, ordered, scale-labelled tree. Use root scale $h$, first integration vertex at $h+1$, and unit steps toward the endpoints, retaining unary vertices. A shift of the convention for the root by one costs at most $C^q$. Integration scales in the dimer expansion are at most 0. A vertex $v$ has $p_v$ uncontracted fermion fields and $m_v$ source slots in the subtree above it, i.e. farther from the root. The first integration vertex has $p=0,m=q$. Each proper non-endpoint has even $p\ge2$, since a scalar cannot be connected further in a truncated expectation. Each ordinary endpoint below ultraviolet scale 1 has either four fermions and no source, or two fermions and one source of type 1 or 2, as in G (6.22)–(6.25). At scale 1 a monomial with $2s$ fermions carries at most $s$ slots, with weight of order $(C|\lambda|)^{s-1}$ for $s\ge2$, by G (2.52), (2.56)–(2.57). A two-fermion bare source costs a constant. Normal endpoints have at least four fields.

For fixed fermion labels and tree one can sum the interpolation and spanning-tree terms in absolute norm. Use the norm
$$
 \|W\|_{\rm rel}=\sup_{z_1}\sum_{z_2,\ldots,z_q}|W(z_1,\ldots,z_q)|.
$$
This costs at most a fixed factor over the per-volume absolute sum in G (6.68), since the absolute kernel is invariant under simultaneous even translations (period two in each direction suffices). The same bound applies before symmetrization or averaged over permutations. With $M$ the total number of endpoint fermion fields and $N$ the number of normal endpoints, the bound we use is
$$
 C^{M+q}(C|\lambda|)^N
 (C|\lambda|)^{\sum_{\rm bare}(s-1)-N_{\rm bare,normal}}
 2^{h(2-q)}
 \prod_{v\ {\rm internal}}2^{d_v}
 \prod_{e\ {\rm type\ 2}} 2^{-\epsilon k_e},
 \quad d_v=2-(1/2-c\lambda^2)p_v-m_v-z_v .                       \tag{2}
$$
Here $k_e\le0$ is the integration scale immediately below the endpoint, $z_v=1-c_m|\lambda|$ at $(p,m)=(4,0),(2,1)$, $2(1-c_m|\lambda|)$ at $(2,0)$, zero otherwise. We take $1/2-c\lambda^2\ge0.49,\ 1-c_m|\lambda|\ge0.99$. Type 1 ratios are bounded and $\epsilon>0$ for type 2 may be taken arbitrarily small by reducing $\lambda_0$, by G (6.79). Type labels here apply to the running source endpoints. Factors at the first integration vertex may be omitted or included at cost $C^q$. The field and spanning-tree constants in (2) use the cancellation of the branching factorial by $1/s_v!$ in G (6.58). In particular there is no differentiation factorial in (2).

We use the refined trees of G following (7.6). In trees with no bare endpoint, replace the massless propagators by their linear-dispersion parts G (6.72)–(6.73) to obtain the dominant trees. The remaining terms with a remainder propagator at scale $k$ have the additional factor $C2^k$ in (2) (G Remark 17, §7.2.3). This use is before transferring the gain to the root. One can mark the first remainder by telescoping the covariance factors, including the rows or field labels in the Gram bound. The choices cost at most $C^M$. All these covariances have momentum support $|p|\le C2^k$ in the slow fields, by G (6.43)–(6.45), (6.73). We use the same grouping for the coefficient kernels as in (6.58), with the localization remainders retained as operators. Thus a support statement about a whole kernel need not hold on each summand of an interpolation formula.

Here is the counting observation used below with modified dimensions. If after inserting extra factors the proper vertices have exponents $\le -c_1(1+p_v)$ for a fixed $c_1>0$, the sum at fixed root, after removing the displayed overall scale factors, costs at most $C^q$. Indeed contract all chains of unary vertices with no contractions. The remaining branching vertices number at most the number of endpoints, and unary contractions consume at least two fields each. The ordered skeletons of size $O(M+q)$ number at most $C^{M+q}$ by depth-first coding. Chain lengths are summed geometrically using part of $c_1$. Each endpoint fermion is identified by its starting label and the number of levels it survives before contraction. The sum of these lifetimes, up to $O(M)$, is $\sum p_v$. Another part of $c_1$ therefore pays for the choices of surviving sets by independent geometric sums, even if consistency constraints are dropped. Slot labels simply follow the tree. For a symmetrized kernel the bound is applied with the slots in tree order and the tests permuted, then averaged. Local field types, the bare contour choices relative to an anchor and the interpolation labels cost $C^{M+q}$ as in G §§2.3, 6.2.1. Polynomial factors in the $p$'s at $O(q)$ distinct marked cuts are allowed, since $(1+p)^b\le C_{b,\xi}2^{\xi p}$ for any $\xi>0$ and fixed $b$. On endpoint cuts use $C^M$. Finally the small factors in (2) sum the normal endpoints and excess bare valences geometrically, with at most $q$ special endpoints. This argument still leaves a fixed fraction of $c_1$ in reserve. It does not require decay proportional to $m_v$ at each level.

## 3. Compact flows and the expansion to be bounded

Identify faces with their lower-left corners. For $R=2^n,\ n\ge0$, put
$$
 u_R(j)= (R-|j|)_+/R^2,\qquad \mu_R=u_R\otimes u_R,\qquad
 Y_n(x)=\sum_z (\mu_R-\mu_{2R})(z)h(x+z).
$$
Then $X_N(x)=\sum_{n=0}^{N-1}Y_n(x)=h(x)-\sum_z\mu_{2^N}(z)h(x+z)$.
Write $c_R(j)=\sum_{i\le j}(u_R-u_{2R})(i)$. A flow on positive dual edges with outgoing minus incoming divergence $\mu_R-\mu_{2R}$ is
$$
 F_{R,1}(i,j)=c_R(i)u_R(j),\qquad F_{R,2}(i,j)=u_{2R}(i)c_R(j).
$$
This follows by taking backward differences. Pairing with the height drop on each edge gives $Y_n$ exactly by summation by parts. Close packing makes the signed height drops curl-free, since around a primal vertex the four occupations sum to one. For each dual direction the white-on-right sign is a fixed sign times $(-1)^{z_1+z_2}$ in the initial *primal* bond coordinate $z$. Hence a source slot from $Y_n(x)$ is a translate of a function $f_n$ times that checkerboard, with signs and fixed shifts absorbed in $f_n$. Uniformly for either direction and arbitrary center,
$$
 |\operatorname{supp} f_n|\le CR^2,\quad
 \|f_n\|_\infty\le C/R,\quad \|\nabla f_n\|_\infty\le C/R^2,\quad
 \|f_n\|_p\le C R^{2/p-1},\quad 1\le p\le\infty .                 \tag{3}
$$
Here $\nabla$ is any coordinate first difference. The bounds follow from $|c_R|\le1$, its difference bound $C/R$, and the tent formula.

For a list of $j$ such variables write
$$
 T_j(\mathbf n;\mathbf x)=\frac{1}{j!}
   \kappa(Y_{n_1}(x_1),\ldots,Y_{n_j}(x_j)).
$$
We will prove, for every $j\ge3$,
$$
 \sum_{n_1,\ldots,n_j\ge0} \sup_{\mathbf x}|T_j(\mathbf n;\mathbf x)|
 \le C^j.                                                         \tag{4}
$$
The supremum may be taken separately in each summand. For the symmetric multilinear coefficient use (2) with $1\le q\le j$ and substitute $J=e^A-1$ in each slot. This gives ordered compositions $r_1+\cdots+r_q=j,\ r_i\ge1$, weight $\prod_i1/r_i!$, and the average over the $j!$ assignments of inputs to this ordered list. This is the polarization of a homogeneous polynomial, or follows by extracting the coefficient of $t_1\cdots t_j$ and dividing by $j!$. The number of compositions is at most $2^{j-1}$. Direction choices cost at most $2^j$. Centering by $1/4$ only affects degree one. A slot with $r_i\ge2$ is called repeated below. When $q=1$, the linear coefficient in $J$ is the occupation mean. Hölder with three factors in $\ell^3$ and the rest bounded proves (4) for this contribution since $\sum_n\|f_n\|_3<\infty$.

## 4. Translation averages on a tree

### 4.1. Support on a cut

Suppose $q\ge2$. Keep the branching vertices joining the source slots, suppressing vertices with just one source-bearing child. A bare endpoint containing multiple slots is represented by a final branching at scale 0 with those slots as children, possibly tied in scale with its parent. Denote this reduced tree by $B$. Let $b$ be its first branching scale, $k_u$ a branching scale, and $a_i$ the scale of the branching immediately below leaf $i$ in $B$. Scales increase toward leaves.

For each child of a genuine branching at scale $k$, cut the corresponding original child subtree immediately above that branching. Let $p$ count its outgoing fermions. In the Fourier variable conjugate to **simultaneously translating the source coordinates of that child**, the kernel is supported within $Cp2^k$ of a corner in $\{0,\pi\}^2$, modulo $2\pi$. A union of the four balls suffices. For a single slot with a type 2 endpoint and no bare endpoint in its cut subtree, after moving the checkerboard sign of that slot onto the kernel, only a nonzero corner is needed.

To see this, translate all coordinates of the cut subtree, including its dummy summation variables, by the same integer vector. Within it all propagators are unchanged, and the endpoint phases are characters of period two. Localizations and their remainders inside the subtree commute with simultaneous translation, since they identify coordinates or use differences at relative positions, retaining the endpoint phases (G (6.8)–(6.12), (6.55)). All ancestors starting with the branching have at least two source slots, so no ancestor localizes any of these fields. The only other translation dependence is through the outgoing fields contracted at scales $\le k$. Expand the finite Pfaffians for this support argument only. Each crossing covariance supplies a frequency of size $\le C2^k$, and pairs contracted on the same side supply zero net frequency. This gives the stated support without any combinatorial loss in the norm bound. In the single-slot case the other endpoints in the subtree are local quartics with no phase. G (6.25) supplies $(-1)^{z_j}$ up to sign for a direction-$j$ bond. The checkerboard changes this to $(-1)^{z_{3-j}}$. This argument uses neither a derivative bound in the number of external points nor restrictions on their separations.

Insert a smooth Fourier multiplier equal to one on each such support, with a fixed smooth cutoff rescaled to width $w=C' p2^k$ around the indicated corners. If this width exceeds a small fixed constant use the identity. The transpose on the test function convolves in the indicated simultaneous translation. All the translations commute, even on nested sets. For its convolution kernel $D$,
$$
 \|D\|_s\le C(1+p)^2 2^{2k(1-1/s)},\quad 1\le s\le\infty,\qquad
 \|D\|_1\le C .                                                   \tag{5}
$$
Indeed rescaling and four integrations by parts bound the Fourier coefficients by $Cw^2(1+w|z|)^{-4}$ for small width. The identity case satisfies the same estimates. A cut at a fictitious branching uses the identity at $k=0$. The insertion is exact also against a test function restricted to a near-coincidence event. In that application we take absolute values **after** insertion and do not use cancellation against the restricted test.

For precision, fix a tree before symmetrizing its slots. If $I$ is the set of slots above a cut, the transposed multiplier acts as
$$
 P_I f(\mathbf z)=\sum_{y\in\mathbb Z^2}D_I(y)
              f((z_i+{\bf1}_{i\in I}y)_{i=1}^q).
$$
Use the kernel with any checkerboards to be removed from the test transferred to the corresponding arguments before choosing **all** cutoffs. This can only permute the four possible corners on each cut. Write $P$ for the product of these operators. For fixed relative coordinates the remaining common translation is summed with counting measure. In particular
$$
 |\langle W,f\rangle|=|\langle W,Pf\rangle|
 \le 4\|W\|_{\rm rel}\sup_{\mathbf z}
         \sum_{a\in\mathbb Z^2}|(Pf)(z_1+a,\ldots,z_q+a)|.
$$
Group the kernel by relative offsets and the four anchor parities to obtain the inequality. The manipulations for compact tests are absolutely convergent by (5) and boundedness of the fixed-tree kernel. For products one computes $Pf$ from the leaves toward the root, multiplying child functions of the common translation and then convolving. With a positional restriction of modulus at most one, discarding it after taking absolute values gives the same recursion with absolute kernels and absolute input functions. This last version forgoes any oscillatory gain.

### 4.2. Norms on the branches

Write
$$
 D_k^*(g)=\max(\|g\|_\infty,2^{2k/3}\|g\|_3),\qquad
 E_k^*(g)=\max(D_k^*(g),2^{4k/3}\|g\|_{3/2}).
$$
A nonrepeated leaf projected at $k=a_i$ costs in $D_k^*$, suppressing a fixed polynomial in $1+p$,
$$
 C\,2^k 2^{-|n_i+k|/3}.                                         \tag{6}
$$
For $R2^k\le1$ use $\|f_n\|_1\le CR$ and (5), giving $CR2^{2k}$. Otherwise use $\|D\|_1$ and (3), giving $C2^k(R2^k)^{-1/3}$. These bounds hold for the positive convolution with absolute values too.

At an isolated type 2 leaf as specified in §4.1 there is the improvement to
$$
 C\,2^k 2^{k/6}2^{-|n_i+k|/6}.                                  \tag{7}
$$
For small width divide the shifted multiplier by $1-e^{i\xi_s}$ in the coordinate $s$ where the cutoff is supported near $\xi_s=\pi$, moving a first difference onto the unmodulated $f_n$. The divided multiplier still satisfies (5), by the same integration by parts. This saves $2^{-n_i}$ in (6). Use $n_i+|n_i+k|\ge -k$. For large width the extra $2^{k/6}$ is paid by a polynomial in $1+p$. This improvement is used only on unrestricted products.

A repeated slot at $k$ costs in $E_k^*$ at most
$$
 C^{r_i}(1+p)^2\,2^{4k/3}\prod_{\ell\ {\rm in\ slot}}2^{-n_\ell/3}. \tag{8}
$$
Its product has $\ell^{3/2}$ norm bounded by the last product times $C^{r_i}$, using two $\ell^3$ norms and suprema. Apply Young's convolution inequality with (5).

At a branching of scale $l$, the product of at least two children has $E_l^*$ bounded by the product of their $D_l^*$'s, by Hölder. Passing from that branching to its parent at $k\le l$, (5) maps $E_l^*$ to $E_k^*$ with cost
$$
 C(1+p)^2\,2^{(4/3)(k-l)}.                                      \tag{9}
$$
Use the input $3/2$ norm and convolution exponents $3,3/2,1$ for outputs $\infty,3,3/2$, respectively. At the first branching sum the product in $\ell^1$ with cost $2^{-2b}$ times the normalized child bounds. Use three $3$-norms if possible. With two children at least one has the stronger norm, since $j\ge3$, and $3/2,3$ suffice. This recursion is valid with arbitrary internal offsets since the norms are translation invariant. For a restricted product we apply it only to the positive majorant.

### 4.3. Scale bookkeeping

After factoring out $2^{a_i}$ per slot, the overall power of two from (2), (6)–(9) and the first branching, apart from the internal dimensions and extra gains, has exponent
$$
 (2-q)h+\sum_i a_i-2b-\tfrac43
       \sum_{u\in B_{\rm br},\,u\ne{\rm first}}(k_u-k_{\rm parent(u)}).
                                                                    \tag{10}
$$
This equals a sum over internal vertices with $m_v\ge2$ of $m_v-4/3$, reduced by $2/3$ on each vertex of the stem from just above $h$ through $b$ inclusive. Indeed each $a_i-h$ counts exactly the unit levels where this leaf still shares a cluster with another. The intervals of the last sum cover each such cluster level beyond the stem once. Tied branchings add zero length. If the only branching is a bare endpoint, its scale 0 is used with this same convention.

Adding $d_v$ leaves at most $2/3-0.49p_v$ on multi-slot proper vertices. At $m_v=0,1$ use $d_v$ directly. All proper vertices therefore have exponent $\le -(1+p_v)/16$, and the first vertex costs at most a constant. This is the gain which allows the counting after (2).

Here are details concerning losses and summation. For a type 2 slot at a branching $k$, the ratio in (2) costs at most $2^{-\epsilon k}$, since the endpoint integration scale is at least $k$. It is paid by (7) or (8) unless the nonrepeated slot has a bare endpoint in its single-slot subtree. In that case the subtree has a path from $k$ to scale 0. Such paths are disjoint for different affected slots. Their length pays the loss from a small fraction of the proper-vertex reserve, for example with $\epsilon<1/512$. If $k=0$ there is no loss. Polynomial cut costs are absorbed as in §2. Each original child cut is used once.

Consequently, for some fixed $\gamma>0$, after paying the counting costs one may retain factors
$$
 2^{-\gamma(t-h)}
 \prod_{\rm single}2^{-\gamma|n_i+a_i|}
 \prod_{\rm repeated}\prod_{\ell\ {\rm in\ slot}}2^{-\gamma n_\ell},
                                                                    \tag{11}
$$
where $t$ is the highest integration scale of the tree (include 0 if there is a bare endpoint). The first factor comes from a path up to $t$, allowing a constant for the first vertex. More precisely these are factors in a positive majorant whose **remaining** weights at fixed $h$ sum to $\le C^j$ over tree labels. Fractions of the exponents in (11) can be used simultaneously, leaving a geometric sum over every $n_i$. If there is a bare endpoint, a remainder propagator, a type 2 slot or a repeated slot, one may also retain $2^{\gamma h}$ after decreasing $\gamma$. For a bare endpoint use $t=0$, for a remainder use $2^k$ at $k\le t$, and otherwise use the unused $2^{k/6}$ or $2^{k/3}$ at a marked slot combined with part of $2^{-\gamma(t-h)}$. In each case split the available exponents first. These terms sum over $h\le0$ and prove their part of (4).

**Coefficientwise limit at coincident arguments.** For completeness, the reduction to massless kernels in G §7.1 is written there for distinct bonds. The same estimates justify the reduction for a fixed list of $q\ge2$ compact tests, even point masses on the very same bond. After the volume limit at positive modulation, use the tree bounds down to the stopping scale of G Remark 14, including the last integration. The last covariance has the corresponding ball support and dimensional estimate. Period-two characters suffice on every cut, so use absolute convolutions with no type 2 improvement. For each fixed test in $\ell^1$, (5) bounds a leaf in $D_k^*$ by $C_f(1+p)^2 2^{2k}$. The same holds in $E_k^*$, so the binary first branching works also for $q=2$. Keep one $2^k$ per leaf for (10). The other $2^k$ more than pays for $2^{-\epsilon k}$, leaving at least $2^{k/2}$ per leaf. One such gain together with the path reserve $2^{-\gamma(t-h)}$ gives a summable bound $C_{\mathbf f,q}2^{\gamma' h}$ at the root, uniformly in the stopping scale. Thus passage to the fixed-scale massless limit in G §7.1 works for these tests by dominated convergence. In the initial reduction to one Pfaffian, equality of distinct-bond moments suffices since the generating function before the logarithm is multiaffine in $J$. This argument also explains why no distinctness convention in taking $A$-derivatives may suppress the repeated slots of §3.

**The remaining terms.** Only dominant type 1 kernels with $q=j\ge3$ and all slots single remain. For these, (11) holds even with an arbitrary restriction on source positions, since the positive convolutions used in (6) suffice. Fixing $\min n_i=l$, put
$$
 U=t-h+\sum_i|n_i+a_i|.
$$
Then $U\ge|l+h|$ by the minimizing leaf, and $U\ge\max_i n_i-l$ by the two extreme leaves, since all $a_i\in[h,t]$. Thus summing with this minimum and, optionally, $U\ge u$, costs
$$
 C^q2^{-\gamma' u}                                                 \tag{12}
$$
for some $\gamma'>0$. Use one third of (11) for the restriction, one third for summing $h$ via $|l+h|$, and the rest for independent geometric sums in the $n_i$. This is the uniform per-minimum bound.

## 5. The separated-point estimate needed for the tail

Let $W_q^{(1)}$ denote the **sum** of all dominant type 1 kernels, symmetrized in its $q$ arguments and in coefficient normalization. We use
$$
 |W_q^{(1)}(\mathbf z)|\le \exp(Cq^2)\,D^{-q-\delta}
 \quad(q\ge3,\ \min_{i\ne j}|z_i-z_j|\ge D\ge 3)                    \tag{13}
$$
for some fixed $0<\delta<1$. The bound concerns only this part of the dimer kernel and the separation is in lattice units. We detail the deduction so that the dependence on $q$ and on potentially very different pair distances is explicit.

The reference pure-current cumulant is zero at separated points by G (7.9). An important detail in using the subtraction G (7.10)–(7.12) is that **G (7.12) writes an unspecified $C_q$**. We must go back to the individual tree estimate G (7.6), which has $q!C^{N+n}$, and keep track of the costs of subtraction. With $s_u$ the number of **source-bearing** children of $u$ in $B$, we obtain the following majorant summed over integer $h$ and local trees with $n=q$ special endpoints,
$$
 q! C^{N+q}(C|\lambda|)^N
 2^{(2-q)h}\min\{2^{\theta h},e^{-c\sqrt{2^hD}}\}
 \prod_{u\in B_{\rm br}}
    2^{2(s_u-1)k_u} e^{-c\sqrt{2^{k_u}D}}
 \prod_{v\ {\rm internal}}2^{d_v+\theta+\nu p_v}.                   \tag{14}
$$
Here $0<\theta\le 1/16$ can be decreased and $0<\nu\le1/100$ is a small allowance for field normalization factors. We keep the differentiation factorial even though we need only a coefficient. The details giving (14) follow.

1. Use G (7.6) **before any sum over path positions**. Its tree distance at each branching is at least $D$. This step uses the reference tree representation and bounds used in cases (a)–(c) of G §7.2.1. Explicitly, the common trees have the same relativistic form with different running data, and the extra reference trees have the same single-tree bound with the scale range extended to the reference ultraviolet cutoff. The quartic endpoint bound is $C|\lambda|$, the type 1 ratios are bounded and the successive field rescalings cost at most $2^{c\lambda^2p_v}$ per level, with $c$ enlarged if necessary. These are the single-tree and running-data inputs to the comparison. To see the order count in this use of (7.6), fixing the $q$ labels costs at most $q!$, the local endpoints have $4N+2q$ fields, and the branching factorials cancel as in §2. Each omitted position sum at a source branching costs the displayed factor $2^{2k_u}$ per additional child in (7.6). There are $q-1$ such omissions. The covariance estimates used there are scale independent upon rescaling the linear propagator in G (6.73) to a unit annulus. Thus extending its scale index in the reference estimate introduces no order-dependent combinatorial operation. The maps from the two chiralities to the bond sources in G (6.27) cost at most $C^q$. The only distance used in replacing the branching decay by that in (14) is the lower bound $D$.

2. For a common tree let $w\le0$ be its highest endpoint scale. By G (6.89) the differences of quartic factors at level $k$ are $O(|\lambda|^2 2^{\theta_0 k})$, and the relative changes of field and type 1 normalizations are $O(|\lambda|2^{\theta_0 k})$, for a fixed $\theta_0>0$. Telescope one changed factor at a time. A changed quartic still supplies $O(|\lambda|)$ besides the gain. A linear propagator can also depend on the running data through the cutoff G (6.45). Its scalar factor $(1+z)/(1+z\chi)$ changes by
   $$
    (z-z') (1-\chi)/[(1+z\chi)(1+z'\chi)] .
   $$
   Thus its difference has the same single-scale estimates times $C2^{\theta_0 k}$, since $1+z=Z_{k-1}/Z_k$, and the multipliers after division by $z-z'$ have uniform smooth cutoff bounds for small $z,z'$. Equivalently interpolate the running data and differentiate once. Differentiating a Pfaffian uses the sum of a changed entry times its complementary Pfaffian minor. The Gram bound applies to the minor and the entry supplies the omitted covariance power. The marked line of a spanning tree retains its spatial decay. A change in field rescalings can be estimated by expanding their powers into individual factors. Mixed or interpolated rescalings obey the same bounds up to $2^{\nu p_v/2}$ per vertex on reducing the coupling interval.

   The total number of possible marks is bounded by $C(1+N+q+\sum_v p_v)^2$, because the total number of contracted fields is $4N+2q$. This factor is bounded by $C_\nu^{N+q}\prod_v 2^{\nu p_v/2}$. In particular the subtraction costs no new factorial in $N$. The gain $2^{\theta_0 k}\le C2^{\theta_0 w}$ gives $2^{\theta h}$ by paying $+\theta$ along a path to $w$, for $0<\theta\le\theta_0$, allowing a constant for the last step.

3. If the root is negative and a reference endpoint is above scale 0, the same payment along a path through scale 0 gives $2^{\theta h}$ directly. For nonnegative roots this factor is at least one. A fixed part of one branching decay supplies $e^{-c\sqrt{2^hD}}$ in all cases. Decreasing $c$ in the remaining factors gives the minimum in (14). The estimate is uniform in the reference cutoff, which can subsequently be removed at separated points. This establishes the required order count without using any bound on the path-dependent constants later in G §7 or on the dependence on shape in G (6.90).

Let $m'_u$ count the immediate leaf children in the reduced tree. With $\sum m'_u=q$, extract from (14)
$$
 \prod_u 2^{m'_u k_u}e^{-c\sqrt{2^{k_u}D}}
 \le D^{-q}(Cq)^{2q},
$$
by maximizing $x^{2m}e^{-cx}$. The remaining branch exponent satisfies
$$
 (2-q)h+\sum_u [2(s_u-1)-m'_u] k_u
 =\sum_{v:m_v\ge2}(m_v-2).                                      \tag{15}
$$
Indeed $2(s_u-1)-m'_u=(m_u-2)-\sum_{w}(m_w-2)$, with $w$ the branching children in $B$. Telescoping leaves one $m_v-2$ for each unit step carrying a multi-slot cluster. Adding the dimensions now leaves $\le-0.48p_v+\theta$ on those vertices, and the $m_v=0,1$ dimensions remain strictly negative at proper vertices. Counting as in §2 costs $C^q$. Finally
$$
 \sum_{h\in\mathbb Z}\min\{2^{\theta h},e^{-c\sqrt{2^hD}}\}
 \le D^{-\theta/2}
 \sum_h (2^hD)^{\theta/2} e^{-(c/2)\sqrt{2^hD}}\le C D^{-\theta/2}.
$$
This proves (13), with $\delta=\theta/2$. In particular the cost in the logarithm of the prefactor is only polynomial in the order.

## 6. Summing the smallest scale

Continue with $q=j$ single slots and the dominant type 1 part. Let $S_q(l)$ be its contribution to the left of (4) at minimum $l$, taking the absolute value **after** the tree sum for each list and each set of centers. Equation (12) gives $S_q(l)\le C^q$. We now prove
$$
 S_q(l)\le e^{Cq^2}2^{-c_2 l/q^2}                                 \tag{16}
$$
with a fixed $c_2>0$. Put $L=2^l,\ \rho=\delta/(8q)$. Orders and input scales are integers, and real thresholds in the estimates can be rounded outwards at fixed cost. By (12) the lists with $\max n_i>(1+\rho)l$ cost at most $C^q2^{-\gamma'\rho l}$. For the other lists all $R_i$ are in $[L,L^{1+\rho}]$. Split the position sum at minimum separation $D=L^{1-\rho}$. Bounded $l$ with $D<3$ is covered by (12).

**Separated positions.** Use (13) for the full dominant type 1 sum. At each slot the sum of the $\ell^1$ norms over the allowed scales is $\le CL^{1+\rho}$, by (3) and a geometric sum. The cost is at most
$$
 e^{Cq^2}L^{q(1+\rho)-(q+\delta)(1-\rho)}
 \le e^{Cq^2}L^{-\delta/2}.
$$

**Close positions.** These include exact coincidences. Here the cancellation in (13) is unnecessary. If
$$
 h<-l-\rho l/(4q)\quad\text{or}\quad
 \max_i a_i>-l+\rho l/2,
$$
then $U\ge \rho l/(4q)$ by $|l+h|$ or $|n_i+a_i|$. Use (12) on the restricted test. For the remaining trees, take a union bound on pairs of distance $<D$ in the absolute convolution estimate. More explicitly the indicator of the union is inserted first and bounded by the sum of indicators after absolute values. For a specified pair $i,j$, insert just the singleton translation multiplier of $i$ from §4.1. One may equivalently insert all multipliers and hold the other translation shifts fixed. The allowed shift of $i$ has at most $CD^2$ choices, independently of the global translation. By (5) the total absolute kernel weight of those choices is at most
$$
 C(1+p)^2 D^2 2^{2a_i}\le C(1+p)^2 L^{-\rho}.
$$
With each shift fixed, Hölder in the global translation gives
$$
 \prod_i \|f_{n_i}\|_q\le C^q L^{2-q}.
$$
The factor $2^{h(2-q)}$ in (2) times this last power of $L$ is at most $L^{\rho/4}$ by the lower bound on $h$. Use (2) with the original dimensions, paying for the polynomial cut factor as in §2. Summing over the at most $q^2$ pairs, $C(l+1)$ roots and $(l+1)^q$ comparable lists gives at most
$$
 C^q q^2(l+1)^{q+1}2^{-3\rho l/4}\le e^{Cq^2}2^{-\rho l/2}.
$$
For the last inequality maximize $(l+1)^{q+1}2^{-\rho l/4}$, using $1/\rho=O(q)$. This proves (16).

Use the smaller of (12) and (16). Up to $l=C_0 q^4$ use $C^q$ per minimum. Beyond that use (16), taking $C_0$ large enough that $e^{Cq^2}2^{-c_2 C_0 q^2}\le1$. The geometric tail costs $O(q^2)$. Polynomial factors times $C^q$ can be absorbed in a new $C^q$. Together with §4.3 and the composition bound, this proves (4). In particular no superexponential estimate has been summed as a power series.

## 7. Local limits, clustering and recovery of a pair of faces

Define
$$
 b_j=\lim_{N\to\infty}\kappa_j(X_N(0)),\qquad j\ge3.
$$
Existence and $|b_j|\le j!C^j$ follow by expanding the finite sums and using (4). Reflection in the diagonal through a face center preserves the bipartite colors and reverses orientation. The signed height difference changes sign under this transformation of the matching and path. The averaging measure $\mu_R$ is invariant under this reflection about its center. Thus $X_N(x)$ has a symmetric law, and $b_j=0$ for odd $j$. A translation may reverse all height signs but leaves even cumulants unchanged.

For fixed lists of input scales, mixed connected coefficients with a nonempty group at each of two centers go to zero as the centers separate. Here are details for the limiting operation. A slot containing inputs from both groups vanishes by disjoint supports for sufficiently large separation. Otherwise, for a fixed tree (2) is absolutely summable in relative coordinates, and at least one relative offset must escape every bounded set. There are boundedly many possible anchor positions for fixed input scales. This gives convergence to zero for the tree. The fixed-list unrestricted majorants in §4 are summable over trees and roots, including for the dominant type 1 part by (12) at a fixed minimum. The one-slot term has disjoint supports. Dominated convergence proves the claim, and (4) then allows summing over all lists. Consequently
$$
 \lim_{r\to\infty}\lim_{N\to\infty}\kappa_j(X_N(x)-X_N(y))
       =(1+(-1)^j)b_j .
$$
The inner quantities are bounded by $j!(2C)^j$ uniformly in $x,y,N$.

For fixed $x,y$, the error in replacing $H_{xy}$ by $X_N(x)-X_N(y)$ is $\sum_z\mu_{2^N}(z)H_{x+z,y+z}$. It is bounded deterministically by the length of a fixed dual path and has mean zero. Its second moment tends to zero. Indeed the covariance of two translates of the path sum tends uniformly to zero as the translation separation grows, by G (1.9) applied to finitely many bond pairs, regardless of parity. Pairs within any fixed distance have total averaging weight tending to zero since $\|\mu_R\|_\infty=R^{-2}$. This proves convergence in every finite moment and hence of each cumulant. It identifies the inner limit and proves the higher-order claims of (1).

## 8. The additive constant in the variance

Let $V(z)=\mathrm{Var}(H_{0z})$, with integer differences between faces. By G (1.7), $F(z)=V(z)-K\pi^{-2}\log|z|$ is bounded off zero. Set $F(0)$ to any finite value. If $d$ is a coordinate direction, stationarity of increment variances and polarization give
$$
 \Delta_d^2 V(z):=V(z+d)+V(z-d)-2V(z)
    =2\,\mathrm{Cov}(H_{0,d},H_{z,z+d}).
$$
For clarity, the external formula G (1.9) for equal direction-$j$ bonds at displacement $z\ne0$ reads, writing $Z=z_1+iz_2$,
$$
 -\frac K{2\pi^2}(-1)^{z_1+z_2}\Re\frac{i^{2j}}{Z^2}
 +\frac{\widetilde K}{2\pi^2}(-1)^{z_j}|z|^{-2\kappa}
 +O(|z|^{-2-\theta_2}).
$$
Here $\theta_2>0$ and $\kappa$ is close to 1, so $2\kappa>1$. For $d=e_s$ the crossing bond has $j=3-s$. The product of crossing signs is $(-1)^{z_1+z_2}$. Thus the smooth term in $\Delta_d^2V$ is precisely $K\pi^{-2}\partial_s^2\log|z|$, since the two derivatives for $s=1,2$ are $-\Re Z^{-2},+\Re Z^{-2}$, respectively. The discrete second difference differs from that derivative by $O(|z|^{-4})$. Therefore
$$
 \Delta_{e_s}^2 F(z)=\widetilde K\pi^{-2}(-1)^{z_s}|z|^{-2\kappa}
                    +O(|z|^{-2-\theta_3})
$$
for some $\theta_3>0$. Write $T_s$ for a forward unit shift and $G_0=(1+T_1)(1+T_2)F/4$. The alternating term gains a difference in $s$, so both pure second differences of $G_0$ are $O(|z|^{-2-\xi})$ for some $\xi>0$.

For each coordinate choose the outward sign at $z$, so $|z\pm n e_s|\ge (|z|+n)/\sqrt2$ along that ray. The first differences of a bounded function with absolutely summable second differences along the ray have limit zero, by telescoping and boundedness. The outward first difference of $G_0$ is consequently $O(|z|^{-1-\xi})$ by summing the tail. This bounds any neighboring difference by choosing the inward endpoint as the start. Along a coordinate axis these differences sum, and around the boundary of a lattice square of radius $R$ in the sup norm they give variation $O(R^{-\xi})$. Thus $G_0$ has a single limit at infinity. Applying the same ray argument to $F$ itself gives first differences $O(|z|^{1-2\kappa}+|z|^{-1-\theta_3})=o(1)$. Hence $F-G_0=o(1)$, proving the existence of $B_\lambda$.

## 9. Fixed charge

For a fixed pair the height difference is bounded, so its moment generating function is entire and equals one at zero. The formal logarithm has zero linear coefficient and the cumulants as Taylor coefficients after division by factorials. By (4) and §7 its terms of order at least three converge normally on a disk of radius independent of the pair and of sufficiently small $\lambda$. Exponentiating the series agrees with the entire generating function near zero, hence on that disk by the identity theorem. This also proves zero-freeness there. At $i\alpha$ use §8 for order two and dominated convergence for the rest. The result is (1). The real finite exponent in the formula for $A_\lambda$ ensures strict positivity.

**Scope of the proof.** The constructive expansion, its absolute per-volume estimates and the separated-current comparison specified in §§2 and 5 are external analytic inputs. No uniform-in-order height estimate, point-source limit, contact version of the continuum cancellation or finite-volume electric-correlator asymptotic is assumed. Subject to those published inputs for the state specified in the question, no additional open lemma is intended. The proposed extension from the published estimates to (4), especially the application of the momentum supports on cuts and the tracking of constants from G (7.6) through the comparison leading to G (7.12), merits expert review. The accompanying exact computation checks finite identities and inequalities only.


# Evidence for the eleven-dimensional I3322 question

**29 December 2026.** The research question is whether $\beta_{11}>1/4$. The supporting computations certify a narrow interval for this number. They leave the strict test open.

## Literature and status

**[1] The peer-reviewed source.** Károly F. Pál and Tamás Vértesi, *Maximal violation of a bipartite three-setting, two-outcome Bell inequality using infinite-dimensional quantum systems*, Physical Review A **82**, 022116 (26 August 2010). I checked the [DOI](https://doi.org/10.1103/PhysRevA.82.022116), its [APS record](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.82.022116), the [arXiv journal reference](https://arxiv.org/abs/1006.3032) and the [author manuscript](https://arxiv.org/pdf/1006.3032). The earlier title on arXiv differs from the journal title. Both records give the same DOI.

Section III, Eq. (15) gives the signs of the joint and marginal terms in the Schmidt-basis calculation. Figure 1 and its discussion put the first improvement for the better low-dimensional family at $n=12$. Section V explicitly frames the minimum dimension needed to beat the two-qubit score and acknowledges the possibility of better finite-dimensional constructions. This is the journal basis for the question. The report of a first crossing is numerical. Their separate conjecture about attaining the unrestricted maximum is a different question.

**[2] Fixed dimension versus the supremum.** Jef Pauwels, *The quantum supremum of the $I_{3322}$ Bell inequality is not attained in finite dimension*, [arXiv:2608.29734](https://arxiv.org/abs/2608.29734), 30 August 2026. I checked the [text](https://arxiv.org/pdf/2608.29734), especially Eq. (1), Proposition 1 and §VI, p. 10. The preprint treats nonattainment at the supremum and explicitly identifies the fixed-dimension thresholds as open at the time. Nonattainment by itself gives no test for a crossing at the lower score $1/4$.

**[3] The current finite-dimensional gap.** Maurizio Falconi, *The maximum of the $I_{3322}$ Bell inequality up to local dimension six is $1/4$*, [arXiv:2612.40716v2 and ancillary file list](https://arxiv.org/abs/2612.40716v2), 28 December 2026. I checked the [versioned text](https://arxiv.org/pdf/2612.40716v2) and [source archive with numerical certificates](https://arxiv.org/src/2612.40716v2). Use v2. Several search results still describe v1, which stops at four. The relevant locators are Eq. (1), Proposition 5, Theorems 10, 15, 17 and 18, Lemmas 19 and 21–25, and in particular §11, “Open questions”, p. 34. There the author identifies the unresolved range $7\le k\le11$ and discusses the restrictions of the chain argument. Table 3 reports numerical trials. These cannot certify a universal inequality. Both [2] and [3] are cited as preprints.

I searched public web and arXiv results with variants of `I3322`, `I_{3322}`, `local dimension`, `Schmidt number`, `exact thresholds`, `eleven`, `twelve`, `1/4` and `0.25`, and the author names and identifier of [3]. I looked specifically for a sub-twelve strategy, a fixed-dimension upper proof and a way in which unrestricted nonattainment might settle the test. I found no resolution for the unrestricted eleven-dimensional case as of the audit date. The linked v2 is more recent than most search summaries. The repository screen is in `duplicate_check.md`.

## Conventions and elementary reductions

Use the row and column order $I,1,2,3$, where the index $I$ denotes an identity effect. The coefficient matrix is

$$
C=\begin{pmatrix}
0&-1&-2&0\\
0&1&1&-1\\
-1&1&1&1\\
0&-1&1&0
\end{pmatrix}.
$$

The Bell operator is $\mathcal B=\sum_{ij} C_{ij}A_i\otimes B_j$. Deterministic local assignments give exactly the 64 choices of six bits after setting both identities to one. Their maximum is zero by enumeration in `classical`. Convex mixtures preserve this bound.

At fixed dimension the state and effect sets are compact. Linearity in the state gives a pure maximizer for fixed measurements. For each effect separately the variable contribution has the form $\operatorname{Tr}(HE)$ with $H$ Hermitian. Diagonalize $H$ and take $E$ to be the projector onto its positive spectral subspace. This maximizes that contribution since each diagonal entry of an effect is in $[0,1]$. Repeating for the six effects never decreases the value. No extra dimension or simultaneous diagonalization is required. Randomization gives an average of scores.

Zero padding of the state and taking direct sums of effects with zeros show $\beta_d\le\beta_{d+1}$. For a pure state of Schmidt rank $r$, compressing each effect by the local isometry from $\mathbb C^r$ onto the Schmidt support preserves all probabilities and yields valid effects. For a mixed state of Schmidt number at most $r$, apply the compression to each pure component of a decomposition of ranks at most $r$ and use linearity. Thus a bound for $\beta_r$ is also a bound at Schmidt number $r$ in arbitrary finite local dimensions. If a score exceeds it, both local dimensions must exceed $r$.

## The exact constructions

**Two dimensions.** Use $|\Phi\rangle=(|00\rangle+|11\rangle)/\sqrt2$. With the usual real Pauli matrices $Z=\operatorname{diag}(1,-1)$ and $X$ swapping the two basis states, choose on both sides

$$
A_1=B_1=(2I+\sqrt3 Z-X)/4,\quad
A_2=B_2=(2I+\sqrt3 Z+X)/4,\quad
A_3=B_3=(I+X)/2.
$$

These are projectors by $Z^2=X^2=I$ and $ZX=-XZ$. All marginals equal $1/2$. The upper left $2\times2$ joint block has diagonals $1/2$ and off-diagonals $3/8$ by $\langle M\otimes N\rangle=\operatorname{Tr}(M^TN)/2$. Each signed difference involving setting 3 gives $1/4$. The score is $-2+7/4+1/2=1/4$. This is [3], §3. The same example furnishes both lower endpoints $\beta_6,\beta_{11}\ge1/4$.

**Twelve dimensions.** This is a compact transcription of [3], §7.4 and `lower_bound_strategy_d12.json`. Label the basis from 1 to 12. Use the unnormalized state $\sum_i d_i|ii\rangle$ with

$$
d=(196,300,396,488,579,668,757,846,931,1000,998,891).
$$

Let $P_\pm(p,q)$ project onto $(p,\pm q)^T$, with the projector divided by $p^2+q^2$ when formed from the unnormalized column. Set $J=P_+(1,1)$. Consecutive blocks occupy successive basis positions.

* For $A_1,A_2$ take the scalar 1, then five $P_-,P_+$ blocks respectively with $(p,q)$ in order $(9,41),(5,21),(15,61),(1,4),(16,53)$, then scalar 0 for $A_1$ and 1 for $A_2$.
* For $B_1,B_2$ take six $P_-,P_+$ blocks respectively, using $(31,6),(13,3),(33,8),(4,1),(23,6),(19,9)$.
* $A_3$ has six copies of $J$. $B_3$ has scalar 1 at both ends and five copies of $J$ between them.

For any pair of effects, including identities, the expectation is $\sum_{ij}d_i d_j A_{ij} B_{ij}/\sum_i d_i^2$. Direct substitution yields

$$
I_{3322}=
\frac{168537926881665035081795643221209}
{673986236299034595853419863330360}
>\frac14+\frac{6}{100000}.
$$

The checker reconstructs these matrices and checks Hermiticity, idempotence and the fraction. I additionally compared every entry of this reconstruction with the ancillary JSON. A local phase change by $i$ on Alice's second basis vector gives a complex test with the same score. This guards against confusing transpose and adjoint.

## Exact upper bound for the proposed score

The following self-contained finite certificate uses the operator reduction in [3], §§4.2–4.3. The tangent polygon and its integer checks here provide a convenient reproducible bound. There is no claim that this is the optimal dimension-independent bound.

Write $Z_A=A_1+A_2-I$, $X_A=A_2-A_1$, $W_A=2A_3-I$, and likewise for Bob. Operators on different sides are tensored. Expansion gives

$$
1+I_{3322}=\langle Z_A Z_B+(Z_A-Z_B)/2+(X_A W_B+W_A X_B)/2\rangle.
$$

For either side $Z^2+X^2=I$ and $ZX=-XZ$. On each eigenspace of $Z^2$ with eigenvalue $0<a^2<1$, $X/\sqrt{1-a^2}$ exchanges the eigenspaces of $Z$ at $a$ and $-a$ isometrically. Choose matching bases. This yields pairs with labels $a,-a$ and off-diagonal coupling $s(a)=\sqrt{1-a^2}$. For $Z^2=I$ one has $X=0$ and singleton labels $\pm1$. For $Z^2=0$ diagonalize $X$ to give singleton labels 0 with $X=\pm1$.

Let $u_i,v_j$ be these labels. In the two bases put $p_{ij}=|\psi_{ij}|^2$ and let $R_i,C_j'$ be its row and column sums. Write $w(u,v)=uv+(u-v)/2$. A pair $i,i'$ contributes at most $s(u_i)\sqrt{R_iR_{i'}}$ to the term $\langle X_A W_B\rangle/2$ by Cauchy–Schwarz on the two row vectors, since $\|W_B\|\le1$. A singleton of label zero contributes at most $R_i/2$, and a singleton of label $\pm1$ contributes zero. The column version applies to the other term.

It suffices to find nonnegative $f,g$ on $[-1,1]$ satisfying

$$
4f(u)g(u)\ge 1-u^2,\qquad
w(u,v)+f(u)+g(v)\le L,\qquad L=1.250876. \tag{1}
$$

Indeed use Alice's weight $h(u)=(f(u)+g(-u))/2$ and Bob's weight $h(-v)$. Since $w(u,v)=w(-v,-u)$, averaging the two cells gives the same upper bound with these weights. Furthermore

$$
\sqrt{h(u)h(-u)}
\ \ge\ \frac{\sqrt{f(u)g(u)}+\sqrt{f(-u)g(-u)}}2
\ \ge\ s(u)/2 .
$$

The first inequality is Cauchy–Schwarz on two nonnegative two-vectors. Thus $h(0)\ge1/2$ and $h(u)R_i+h(-u)R_{i'}$ dominates each pair by the arithmetic–geometric mean inequality. Summing against $p_{ij}$ proves $1+I_{3322}\le L$.

### Why the finite grid covers the continuum

For $n=1024$ and $-n\le i<n$ take

$$
(x_i,y_i,z_i)=((2i+1)n,\ n^2-i(i+1),\ n^2+i(i+1)),\qquad
(u_i,s_i)=(x_i/z_i,y_i/z_i).
$$

These points are the intersections of consecutive tangents to the upper unit semicircle. The tangent with parameter $t$ has equation $2tu+(1-t^2)s=1+t^2$. Substitution gives equality at vertex $i$ for $t=i/n$ and $t=(i+1)/n$. Its normal has length $1+t^2$, so the disk is below every nonvertical tangent. The outermost tangents are vertical at $\pm1$. The abscissae increase from $-1$ to $1$ since $(t+t')/(1+tt')$ increases in either variable on the interior. Every segment joining adjacent vertices therefore lies above or on the semicircle.

The checker uses integers $F_i,G_i$ with denominator $D=10^{14}$. It establishes nonnegativity and directly tests

$$
4F_iG_i z_i^2\ge D^2 y_i^2,\qquad
[2(DL-F_i)z_i-Dx_i] z_j
\ge D(2x_i-z_i)x_j+2z_iG_jz_j.
$$

These are the product and cell tests for every vertex and every ordered pair of vertices. The interpolation of $F_i/D,G_i/D$ is affine on each segment. Its geometric mean is at least the interpolation of the endpoint geometric means by Cauchy–Schwarz, hence at least $s(u)/2$. The second inequality in (1) is separately affine on each grid rectangle and follows from its four corners. This proves (1) everywhere, including the two ends.

The search for trial weights starts at $F_i=2D$, rounds the abscissae down and the heights up, and takes the least integer $G_i$ compatible with the rounded product. It updates $F_i/D$ from the minimum of $L-w(u_i,u_j)-G_j/D$ over $j$, retaining four units of rounding slack. The sorted-line envelope in `transfer` speeds up this search. Its correctness and convergence are unnecessary for soundness. `product_test` and `cells` check all **2,048 products and 4,194,304 ordered cells** using the original rational vertices, with no rounding tolerance. This yields exactly

$$
1/4\le\beta_{11}\le 62719/250000=0.250876.
$$

## What the restricted results cover

### Open chains

Here is a separate certificate of [3], Theorem 10(a), using the same polygon construction with $n=128$. In the paired bases above, call a pure state aligned when its nonzero amplitudes occupy distinct rows and distinct columns. Make these amplitudes vertices, joining two if their rows are paired or their columns are paired. Assume each component is a path of at most eleven vertices, including isolated vertices. Double edges count as a cycle.

Along a path, label successive vertices by $(u,v)$ or $(-v,-u)$, alternating these two conventions so the second entry at one vertex is the first at the next. This is possible because a row or column edge flips the relevant label and the edge types alternate. The value of $w$ is unchanged. Write the successive pairs as $(c_{r-1},c_r)$ and the absolute amplitudes as $d_r$. The row and column estimates above give, for a length-$m$ path, an upper contribution to $1+I_{3322}$ of

$$
\sum_{r=1}^m d_r^2 w(c_{r-1},c_r)
+e(c_0)d_1^2+e(c_m)d_m^2
+\sum_{r=1}^{m-1}s(c_r)d_rd_{r+1},
\qquad e(c)=\tfrac12\mathbf1_{\{c=0\}}.
$$

An unoccupied partner contributes zero. A free nonzero endpoint can be replaced by $-1$ or $1$ without decreasing the upper bound, since its dependence is affine and it has no endpoint bonus. For $m=1$ this argument applies successively at both ends. It suffices to take $c_0,c_m$ from $E=\{-1,0,1\}$.

Put $T=1.2499$. Working from the right, the code checks the following inequalities, where $u,v$ range over the full polygon interval and $a,b$ over $E$.

* $w(a,b)+e(a)+e(b)\le T$ handles one vertex.
* $w(u,b)+f_1(u)+e(b)\le T$ handles the last vertex of a longer path.
* $4f_j(u)g_j(u)\ge1-u^2$ and $w(a,v)+e(a)+g_j(v)\le T$ for $1\le j\le10$.
* $w(u,v)+f_{j+1}(u)+g_j(v)\le T$ for $1\le j\le9$.

All weights are nonnegative. As in (1), the geometric mean argument and bilinear interpolation extend the finite tests to all internal labels. On an internal edge with $j$ vertices to its right, pay $g_j(c_r)d_r^2$ from the left vertex and $f_j(c_r)d_{r+1}^2$ from the right. Their sum dominates the edge contribution. The cell tests now bound the path by $T\sum_r d_r^2$. Summing over paths and subtracting one gives $I_{3322}\le0.2499$. There is no endpoint from which to start on a cycle, and a general amplitude matrix need not be aligned. The two-qubit example already gives a double edge.

### Dimensions through six

The dimension-six conclusion uses the analytic lemmas of [3]. The independent score bracket (1) does not use that conclusion. For transparency the standalone program also checks the finite inequalities needed by [3], Theorem 18, so the statement about the first crossing has its own arithmetic replay.

* In [3], §9, Theorem 15 removes the case in which every absolute label on both sides is at least $0.518$, and the case in which one side has no absolute label in $(0.849,0.909)$. `spectral_checks` brackets $\sqrt3$ between consecutive multiples of $2^{-64}$, checks the affine comparisons and quadratic minima in §9.1, then checks the two weight functions in §9.2 on the common refinement of their knots. It tests the slack products for all ordered pairs of knots and singleton labels. Quadratics are checked at both ends and at any interior minimum. The central-interval estimate for the allowed correction uses 128 subdivisions and monotonicity of the two separate factors in the epsilon inequality.
* For the remaining cases, write $K_b$ for the two-by-two operator block of [3], Lemma 19. Its diagonal blocks are $D(\pm b)=5I/4-\Lambda-Z_A/2\mp b(Z_A-I/2)$ and its off-diagonal blocks are $-s(b)W_A/2$. The role of $\Lambda\ge\pm X_A/2$ is to upper-bound $X_A\otimes W_B/2$ by $\Lambda\otimes I$. Positivity of every required $K_b$ then bounds the remaining operator by $5I/4$, including the singleton cases $b=0,1$. The source's matrix-weight construction and reduction of positivity to scalar tests are in §§10.1–10.6.
* `dimension_six` reconstructs the ten parameter domains in Table 2 and bisects them according to the binary trees of Lemma 25. A skipped box must be outside the strictly ordered region. The retained finite union of closed boxes covers its closure, including equality. `segment` checks the three quadratic Bernstein coefficients using a lower chord for $s$. For each leaf, `certify_box` subdivides Bob's allowed interval. It tests either both ends with a tangent upper bound on $s$, or the special central-product test of Lemma 24(b). In `matrix_test` the variables $p_i$ are rounded down, $q_i,r_i$ and the squared off-diagonal bound up. The inequalities of Lemma 23 are checked on the defect interval endpoints or rectangle corners. The fixed-point unit is $2^{-64}$. The 1,003 retained leaves required 31,845 accepted subintervals in this implementation.
* The first five trees cover two pairs with arbitrary singletons on one side. Fewer pairs can be padded with unused blocks. In dimension six, if neither side has at most two pairs then both have exactly three and no singletons. Exchange the parties and negate the labels if necessary so Alice has the smallest absolute label $a$. For $a>17/32$ Theorem 15(a) applies. Otherwise either Theorem 15(b) applies or one of her other labels lies in $[217/256,233/256]$. The last five trees cover this case with $b\ge a$. This is the case split in [3], Theorems 17 and 18. Together with the qubit example it gives $\beta_6=1/4$.

The arithmetic data at the end of `verify_proposal.py` are from M. Falconi [3], `anc/upper_bound_d6.json` and the `weights` array of `anc/label_weights.json`. The original files have SHA-256 digests `b95fbcdae85205e100aeea7d38b316d934b24ce84c31f172e5ad618bb98cf7ce` and `573904858b77b8a952fc882c53d8c78be55eb0b1135188b4078c778c1c46d969` respectively. The checker reads the embedded numbers as compressed JSON. They contain no executable code. I separately ran the author's single-process verifiers for these files and `chains_n11.json`. All passed. The standalone chain test generates its own weights. The dimension-six replay verifies the finite computations, while the preprint’s analytic reductions still require mathematical review.

## Reproduction and candidate format

Run `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 verify_proposal.py`. Python 3.8 or newer suffices. No network access, third-party packages or additional files are required. The default run exits zero only after checking the constructions, interval certificates and negative controls. A deliberately corrupted weight, the same cell table at $1/4$, a missing subtree, a zero state, invalid projectors, an exact tie and an over-dimension strategy must all fail their respective checks.

For a positive answer, run `python3 verify_proposal.py candidate.json`. The top level is an object with exactly five keys.

| Key | Required value |
|---|---|
| `n` | Integer from 1 to 11, padding the smaller local space if needed |
| `den` | Positive integer common to all six projector matrices |
| `psi` | An $n\times n$ array of unnormalized amplitude numerators, Alice indexing rows |
| `A`, `B` | Each an ordered list of three $n\times n$ arrays of projector numerators |

Every entry is a four-integer JSON array `[p,q,r,s]` representing $p+q\sqrt3+i(r+s\sqrt3)$. For projectors divide by `den`. The state has no denominator since its common scale cancels. Each projector numerator $M$ must satisfy $M=M^\dagger$ and $M^2=\text{den}\,M$. The checker computes the expectation via $A\psi B^T$, divides by the squared norm and squared common denominator, and tests the sign of four times the score numerator minus the denominator. The sign of a real $a+b\sqrt3$ with opposing terms follows from comparing $a^2$ and $3b^2$. No decimal tolerances enter.

To make a valid **negative** test file, run the following in the package directory.

```sh
python3 -B -c 'import json,verify_proposal as v; print(json.dumps(v.qubit()))' > tie.json
python3 verify_proposal.py tie.json
```

The second command must exit nonzero because the qubit strategy ties the threshold. A strict witness can always be sought even over Gaussian rationals. Approximate a basis for each projector range by full-column-rank Gaussian rational matrices $V$ and use $V(V^\dagger V)^{-1}V^\dagger$ (zero for rank zero). Approximate the nonzero state the same way. Continuity preserves a strict inequality, and clearing denominators gives the input format. Other exact representations are also legitimate mathematical submissions.

For a negative answer, an expert should verify the coverage of the projector parameter space and the proof of $\mathcal B\le I/4$. One possible finite formulation uses real and imaginary coordinates of six Hermitian idempotents and a unit amplitude vector. A certificate of infeasibility of those polynomial constraints together with $\langle\mathcal B\rangle>1/4$ would suffice. Rejecting any finite collection of candidates alone gives no such proof.

## Redacted work record

On 29 December 2026, Codex read the brief and the public issue form, screened candidate questions against the catalog and recent literature, and selected the threshold after reading the journal paper and the revised preprint. Searches and near matches are recorded in `duplicate_check.md`. The dimension-six and chain computations from the preprint were replayed before the independent arithmetic checks. A tangent-polygon certificate was constructed for the unrestricted score. A false-bound control exposed an omitted denominator factor in an initial cell comparison. The corrected exact integer formula is displayed above. Final tests used the packaged verifier and a separate invocation on the tie fixture. This is a preparation summary without raw session data, credentials or private paths.

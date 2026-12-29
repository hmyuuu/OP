# Proofs, literature audit and candidate format

Notation: $H=(\mathbb C^2)^{\otimes N}=\bigoplus_j V_j\otimes\mathbb C^{\mu_j}$, where $V_j$ has spin $j$ and $\mu_j$ is its multiplicity. $J_a$ are total spin operators. $U_R$ means $U(R)^{\otimes N}$. A *word* is a product of up and down spins along $\hat z$. $F_A(N)$ is the score of the balanced word.

## 1. Proofs

### Lemma 1 (finite form)

$$F(\psi)=\tfrac12+\tfrac12\max_E {\rm Tr}[E\,B(\psi)],\qquad B(\psi)=\int dR\,(\hat z\cdot R\hat z)\,U_R\,\psi\,U_R^\dagger ,$$

over $E\ge0$ with ${\rm Tr}_{V_j}E_{jj}=(2j+1)\mathbf 1_{\mu_j}$ for every $j$.

*Proof.* Take a POVM $G(dg)$. Rotate it by a Haar-random $Q$ and rotate the guess too. The score does not change, because $R$ is Haar distributed. So Bob may use the covariant POVM $U_QEU_Q^\dagger\,dQ$ with guess $Q\hat z$ and seed $E\ge0$. Its score is

$$\mathbb E[n\cdot g]=\int dR\,dQ\,(Q\hat z\cdot R\hat z)\,{\rm Tr}[E\,U_{Q^{-1}R}\,\psi\,U_{Q^{-1}R}^\dagger]={\rm Tr}[E\,B(\psi)].$$

Completeness is $\int dQ\,U_QEU_Q^\dagger=\mathbf 1$. By Schur's lemma, blocks between different $j$ vanish. The $j$ block equals $\mathbf 1_{V_j}/(2j+1)\otimes{\rm Tr}_{V_j}E_{jj}$. ∎

*Dual.* If $\bigoplus_j\mathbf 1_{V_j}\otimes Y_j\ge B(\psi)$, then $F(\psi)\le\frac12+\frac12\sum_j(2j+1){\rm Tr}\,Y_j$. This follows by pairing the inequality with $E$. The verifier uses it for all upper bounds.

*Structure of $B$.* The weight $\hat z\cdot R\hat z$ is the matrix element $D^1_{00}(R)$. So $B(\psi)$ is one third of the projection of $\psi$ onto the operators $T^{jk}_{10}$ (rank one, component zero) that map spin $k$ to spin $j$. The verifier builds $B$ this way. It also compares it with a direct Haar integral for random tilted states at $N=2,3$.

### Lemma 2 (convexity, and one tilted spin)

(a) $F$ extends to mixed states as a convex function. It depends only on the twirled state $T(\psi)=\int\frac{d\varphi}{2\pi}e^{-i\varphi J_z}\psi e^{i\varphi J_z}$.

(b) If at most one spin of a product state is off the $\hat z$ axis, then $F(\psi)\le F_A(N)$.

(c) Shared randomness and separable mixed signals do not raise $F_{\rm prod}(N)$.

*Proof.* (a) $F$ is a maximum of functions that are linear in $\psi$. The weight $\hat z\cdot R\hat z$ does not change under $R\to RR_z(\varphi)$, so $B(\psi)=B(T(\psi))$.
(b) Let the tilted spin have height $z$ and let the others form a word $w$. The coherence $|{\uparrow}\rangle\langle{\downarrow}|\otimes|w\rangle\langle w|$ changes $J_z$ by one, so the twirl removes it. Hence $T(\psi)=\frac{1+z}2|{\uparrow}w\rangle\langle{\uparrow}w|+\frac{1-z}2|{\downarrow}w\rangle\langle{\downarrow}w|$. By (a), $F(\psi)$ is at most the larger of two word scores. The balanced word is the best word (PRA 64, 022305).
(c) This is convexity. ∎

With two tilted spins the twirl keeps the coherence between $|{\uparrow\downarrow}\rangle$ and $|{\downarrow\uparrow}\rangle$. That coherence is a resource which words do not have. This is why the argument stops at one spin.

### Theorem 3 (explicit ceiling and leading order)

Let $j_0=2.4048\ldots$ be the first zero of the Bessel function $J_0$. For $0<\delta<\pi/4$ put $\kappa=\frac{\sin2\delta}{2\delta}$ and $\kappa'=\frac{\sin(3\delta/2)}{3\delta/2}$. Every product state of $N$ spins satisfies

$$1-F(\psi)\ \ge\ \frac{\kappa^2\kappa'^2}{2N+4j_0^2/\delta^2}.$$

Consequently $\lim_{N\to\infty}N(1-F_{\rm prod}(N))=\frac12$.

*Proof.*

*Local problem.* Write $R=R_0S$. Here $R_0$ is Haar distributed and $S=\exp(-i(v_1J_1+v_2J_2))$ is independent of it, where $v$ has density $q$ on the disc $|v|\le\delta$. Then $R$ is Haar distributed. Give $R_0$ to Bob. This can only help him, and he can undo $R_0$. He must now estimate $S\hat z$, which has polar angle $|v|$. The map from $v$ to $S\hat z$ is, up to a fixed rotation by a right angle, the exponential map of the sphere at the pole.

*Quantum Fisher information (QFI).* We have $\partial_aU(v)=-iA_aU(v)$ with $A_a=\int_0^1U(sv)J_aU(sv)^\dagger ds=e_a\cdot J$ and $|e_a|\le1$. The state $U(v)\psi$ is a product state with unit Bloch vectors $s_i$. So the diagonal QFI elements are $4{\rm Var}(e_a\cdot J)=\sum_i\left(|e_a|^2-(e_a\cdot s_i)^2\right)\le N$. The trace of the $2\times2$ QFI matrix is at most $2N$ for every $v$.

*Bayesian bound (van Trees).* Let $p(x|v)$ be the outcome distribution of any measurement and $\hat v(x)$ any estimator. Let $q$ vanish on the boundary. Integration by parts gives $\sum_a\int(\hat v_a-v_a)\,\partial_a[p\,q]\,dv\,dx=2$. By Cauchy–Schwarz, $4\le\mathbb E|\hat v-v|^2\cdot\mathbb E|\nabla\log(pq)|^2$. The cross term in the last factor vanishes because $\int p\,dx=1$. Classical Fisher information is at most the QFI. Therefore

$$\mathbb E|\hat v-v|^2\ge\frac4{2N+I(q)},\qquad I(q)=\int\frac{|\nabla q|^2}q=4\int|\nabla\sqrt q|^2 .$$

Choose $\sqrt q$ as the lowest Dirichlet eigenfunction of the disc, $\sqrt q\propto J_0(j_0|v|/\delta)$. Then $I(q)=4j_0^2/\delta^2$.

*From angles to coordinates.* Let $\theta$ be the angle between the guess $g$ and $S\hat z$. If $g$ has polar angle at most $2\delta$, let $\hat v$ be its coordinates. Otherwise let $\hat v=0$.

- First case. Both points lie in the cap of radius $2\delta<\pi/2$, which is geodesically convex. The metric $dr^2+\sin^2r\,d\phi^2$ is at least $(\sin r/r)^2\ge\kappa^2$ times the flat metric. So $\theta\ge\kappa|\hat v-v|$. Also $\theta\le3\delta$, so $\sin(\theta/2)\ge\kappa'\theta/2$.
- Second case. Here $\theta>\delta\ge|v|=|\hat v-v|$. So $\sin(\theta/2)\ge\sin(\delta/2)\ge\kappa'\delta/2\ge\kappa'|\hat v-v|/2$.

In both cases $\frac{1-n\cdot g}2=\sin^2(\theta/2)\ge\frac{\kappa^2\kappa'^2}4|\hat v-v|^2$. Averaging gives the ceiling.

*Limit.* Let $N\to\infty$ and then $\delta\to0$. This gives $\liminf N(1-F_{\rm prod})\ge\frac12$. For even $N$, PRA 64, 022305 gives $1-F_A(N)=\frac1{2N}+O(N^{-2})$. For odd $N$, Bob can ignore one spin, so $F_{\rm prod}(N)\ge F_A(N-1)$. Together these give $\limsup\le\frac12$. ∎

### Proposition 4 (product states stay strictly below the entangled optimum)

$F_{\rm prod}(N)<F_O(N)$ for $3\le N\le97$ and for all sufficiently large $N$.

*Proof.* Large $N$: $1-F_O=O(N^{-2})$ by PRA 63, 052309, while $1-F_{\rm prod}$ is of order $1/N$ by Theorem 3. For $38\le N\le97$ the verifier evaluates the ceiling and finds it below $F_O(N)$.

For $3\le N\le40$, let $p_m$ be the weight of $\psi$ at $J_z=m$, and let $F_O(N,|m|)$ be the optimum over eigenstates with that $|m|$. By Lemma 2(a), $F(\psi)\le\sum_mp_mF_O(N,|m|)$. The value is $F_O(N,|m|)=(1+x)/2$, where $x$ is the largest zero of $P^{(0,2|m|)}_{N/2+1-|m|}$ (PRA 63, 052309). The verifier finds that it strictly decreases in $|m|$. So equality with $F_O(N)$ needs $p_m=0$ except at the smallest $|m|$. A product state with support only on $m=0$, or only on $m=\pm\frac12$, has at most one tilted spin, because each tilted spin widens the $J_z$ support by one. Lemma 2(b) then gives $F(\psi)\le F_A(N)$, and the verifier finds $F_A(N)<F_O(N)$. The set of product states is compact, so the maximum is attained and the strict inequality holds for it. ∎

*Dependence.* This proof uses the published formula for $F_O(N,|m|)$. I did not re-derive it. A separate numerical search over states and measurements reproduced it to $10^{-8}$ for $N=2,\ldots,6$ and all $|m|$. The monotonicity and the gaps are double-precision evaluations.

### Observation 5 (the $m$-told relaxation is too weak)

If Bob is told $m$, the score of $\psi$ becomes $\sum_mp_mF(\psi_m)$, where $\psi_m$ is the normalised component at $J_z=m$. This is an upper bound on $F(\psi)$. Take $N=3$ and

$$s_1=\left(\tfrac{52}{677},0,\tfrac{675}{677}\right),\quad s_2=(1,0,0),\quad s_3=\left(\tfrac{52}{677},0,-\tfrac{675}{677}\right).$$

Let $w_{j,m}$ be the weights in the sectors. A rank-one seed at the same $m$ gives a relaxed score of at least

$$\tfrac12+\tfrac12\sum_m\Big[\sum_j\tfrac{m^2}{j(j+1)}w_{j,m}+2\sum_j\tfrac{j^2-m^2}{j\sqrt{4j^2-1}}\sqrt{w_{j,m}w_{j-1,m}}\Big]=0.8448744>\tfrac{38}{45}.$$

The certified true score of this state is below $0.78783$. So the relaxation cannot prove the conjecture, even at $N=3$. ∎

## 2. What was tried numerically (evidence, not proof)

- **Alternating search.** For a fixed state, the measurement was improved by a multiplicative fixed-point iteration. For a fixed measurement, the spins were updated one at a time by a $2\times2$ eigenproblem. Starts were random in both.

| $N$ | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|
| random starts | 1158 | 575 | 306 | 131 | 52 | 14 |
| best value | 0.84444444 | 0.88477346 | 0.90689334 | 0.92354892 | 0.93415674 | 0.94263553 |
| $F_A(N)$ | 0.84444444 | 0.88477346 | 0.90689334 | 0.92354892 | 0.93415674 | 0.94263553 |

  In every case the best configuration was a balanced word. Many starts stopped at words with larger $|m|$, which behave as local optima of this search. The $N=8$ sample is small.
- **Small collective tilts.** For $N=3,5,7,9$, tilting one spin, tilting all spins to one side, and opening the spins into cones all lowered the score.
- **Relaxation of Observation 5.** Its optimum over product states was about 0.844875, 0.885605 and 0.910923 for $N=3,4,5$. All exceed $F_A(N)$.

The search used NumPy and is not part of the verifier. The verifier independently certifies upper bounds for named and random tilted states at $N=3,4$.

## 3. Literature audit (29 December 2026)

Bibliographic data were checked against Crossref or DOI metadata for the seven papers in the table.

| Source | Read | What it settles | What it leaves open |
|---|---|---|---|
| Bagan, Baig, Muñoz-Tapia, PRA 64, 022305 (2001) | arXiv:quant-ph/0012045v2 | Best word; $F_A$; $1-1/(2N)$ for words | Signal "must be an eigenstate of" $n\cdot S$; tilted products not considered |
| Bagan et al., PRA 63, 052309 (2001) | arXiv:quant-ph/0012006 | Optimum over all eigenstates of $n\cdot S$, entangled for $N>2$ | Product states only remarked on, as words |
| Gisin, Popescu, PRL 83, 432 (1999) | arXiv:quant-ph/9901072 | Antiparallel beats parallel, $N=2$ | $N>2$ |
| Peres, Scudo, PRL 86, 4160 (2001) | arXiv:quant-ph/0010085 | Entangled signals, $N^{-2}$ error | Product states |
| Jeffrey et al., PRL 96, 150503 (2006) | published PDF | Experiment with one and two spins | $N>2$ |
| Tang et al., PRL 124, 060502 (2020) | arXiv:2002.07364 | Experiment, both two-spin protocols | $N>2$ |
| Sacchi, PRA 114, 022466 (2026) | arXiv:2606.18040v2 | Two antiparallel spin-$j$ coherent states | Tilted products, more than two spins |

Also read: the conference summary arXiv:quant-ph/0106155, which uses the same definition of product state. 

The review by Bartlett, Rudolph and Spekkens, Rev. Mod. Phys. 79, 555 (2007), was keyword-searched in arXiv:quant-ph/0610030 and the matching passages were read. For product states it refers to PRA 64, 022305 and adds no result. For unrestricted signals it takes the state to be an eigenstate of $J_z$ without loss of generality. That step is Lemma 2(a). It does not carry over to product signals, because the $J_z$ components of a tilted product state are in general entangled. Observation 5 shows that the loss is real: the averaged component score of a product state can exceed $F_A(3)$.

The 26 OpenAlex records that cite PRA 64, 022305 were screened by title. Web searches covered tilted, separable and unentangled direction encodings, and antiparallel-spin work from 2023 to 2026. None gave a result for general product states. This is a search result, not a proof that no such result exists.

**Openness, stated plainly.** The 2001 paper poses the question of the best product states and answers it for words. No source found says that the tilted case is open. That gap was identified here by comparing the paper's definition with the full set of product states.

## 4. Candidate format

A JSON object with exactly two keys:

- `N`: integer from 3 to 7.
- `bloch`: list of `N` triples. Each entry is an integer or a string `"p/q"`. Each triple must satisfy $x^2+y^2+z^2=1$ exactly.

The program computes a two-sided enclosure of $F(\psi)$. It ignores any score claimed by the submitter by refusing extra keys. It accepts only if the lower end exceeds $F_A(N)+10^{-8}$. Measured times for one candidate were about 1 s, 9 s and 87 s at $N=5,6,7$.

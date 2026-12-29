# OP-0081: proofs, literature audit and candidate format

Notation. The chain has $N$ qubits. A window $W$ is a set of $k$ neighbouring sites. A string $P$ on $W$ has $X$, $Y$ or $Z$ on every site of $W$ and the identity elsewhere. $A_W(\rho)=\sum_P\operatorname{Tr}(P\rho)^2$ over the $3^k$ strings on $W$. $F_n$ is the maximum of $\sum_W A_W(\psi)$ over pure states of $n$ sites, with $W$ over the $n-k+1$ windows inside. $B_k=\frac12 3^{k/2}$ for even $k$.

Status labels: **[proved here]** has a proof below, **[certificate]** is a proof finished by exact arithmetic in `verify_proposal.py`, **[numerical]** is floating-point evidence only.

## 1. The limit and its meaning in estimation

**The limit exists.** Join two blocks as a product state. Windows that cross the join add a value $\ge0$. So $F_{m+n}\ge F_m+F_n$. Also $F_n\le3^kn$. Fekete's lemma gives $E_k=\lim F_N/N=\sup_n F_n/n$.

**Upper bounds from finite blocks. [proved here]** For every $n\ge k$,

$$E_k\le\frac{F_n}{n-k+1}.$$

*Proof.* Take the best state of $N$ sites. Slide a block of $n$ sites along it. The reduced state of the block is a mixture of pure states, and $A_W$ is convex, so the windows in the block sum to at most $F_n$. There are $N-n+1$ block positions. Each window lies in $n-k+1$ of them, except at most $2n$ windows near the ends. Hence $(n-k+1)F_N\le(N-n+1)F_n+2n(n-k+1)3^k$. Divide by $N$ and let $N\to\infty$. ∎

**Lower bounds from repeating states.** Repeat a $p$-site state. The average of $A_W$ over $p$ consecutive window positions is a lower bound on $E_k$. The two ends of a long chain do not matter.

**Fisher information. [proved here]** Let a measurement have elements $M_b$ on $N$ qubits. Let the state be $\rho_\theta=(I+\theta P)/2^N$. The Fisher information about $\theta$ at $\theta=0$ is

$$\lambda_P=\sum_b\frac{(\operatorname{Tr}M_bP)^2}{2^N\operatorname{Tr}M_b}.$$

Let $\Lambda_k(N)$ be the largest value of $\min_P\lambda_P$ over all measurements, with $P$ over all strings on all windows. Then $\lim_{N\to\infty}\Lambda_k(N)=E_k/3^k$.

*Proof, upper bound.* Splitting $M_b$ into rank-one parts does not decrease $\lambda_P$ (Cauchy–Schwarz). So let $M_b=w_b|\phi_b\rangle\langle\phi_b|$ with $\sum_bw_b=2^N$. The minimum over $P$ is at most the average over $P$. That average is $\sum_b\frac{w_b}{2^N}\frac{\sum_WA_W(\phi_b)}{3^k(N-k+1)}\le\frac{F_N}{3^k(N-k+1)}$.

*Lower bound.* Take a $p$-site state $\psi$ and repeat it along the chain. Shift the pattern by a random number of sites from $0$ to $p-1$. Apply an independent random single-qubit Clifford gate to every site. The random Pauli gates in this group make the elements sum to the identity, so this is a valid measurement. If a block crosses an end of the chain, extend the chain by sites in the maximally mixed state. This does not change $\lambda_P$. The random Cliffords send every string on $W$ to every other string on $W$ equally often. So $\lambda_P$ is the average of $A_W/3^k$ over the shifts. Choose $\psi$ with $F_p/p$ close to $E_k$. The windows inside the blocks alone give at least $F_p/(p\,3^k)$. ∎

For Bell pairs, $\lambda_P=B_k/3^k=1/(2\cdot3^{k/2})$. The factor $1/2$ is the chance of the correct pairing.

**Number of copies.** Theorem 3 of Chen, Gong and Ye [3] concerns a set $A$ of Pauli strings and $\delta_A=\min_\pi\max_\psi\mathbb E_{P\sim\pi}\langle\psi|P|\psi\rangle^2$, with $\pi$ a probability distribution on $A$. Without quantum memory, $\Omega(1/(\varepsilon^2\delta_A))$ copies are necessary and $O(\log|A|/(\varepsilon^2\delta_A))$ are sufficient. For all strings on all windows, the argument above gives $\delta_A\to E_k/3^k$. The theorem has a logarithmic gap, so it does not resolve a 5.8% difference. The Fisher information does.

## 2. Known states

For a stabilizer state, $\langle P\rangle^2$ is 1 if $\pm P$ is in the stabilizer group and 0 otherwise. So $A_W$ counts group elements with support exactly $W$.

- **GHZ state of $m\ge2$ qubits.** All $m$ sites: $g_m=2^{m-1}$, plus 1 if $m$ is even. On $j<m$ sites, only $Z^{\otimes j}$ can occur, and it occurs exactly when $j$ is even: count 1 or 0. A Bell pair has $g_2=3$.
- **Bell pairs.** A window that starts at a pair boundary has $A_W=3^{k/2}$. A window that starts inside a pair has $A_W=0$. The average is $B_k$.
- **$k=16$, pattern (Bell, Bell, GHZ$_{10}$, Bell).** The period is 16. Four windows start at a block boundary. Each contains all four blocks and has $A_W=3^3\cdot513=13851$. Four windows start inside the GHZ block after an even number of its sites (2, 4, 6, 8). Each has $A_W=1\cdot3^3\cdot1=27$. The other eight windows give 0. The average is $(4\cdot13851+4\cdot27)/16=55512/16=3469.5>3280.5$. So $k_*\le16$. **[proved here]**

**Search below 16.** For $k=10,12,14$ the verifier lists every pattern of GHZ blocks (size 1 means a single qubit) with period at most $k$. Without Bell pairs everywhere, the best values are $99.9$, $310.5$ and $1000.93$. Bell pairs give $121.5$, $364.5$ and $1093.5$. I also ran simulated annealing over general stabilizer blocks of 6 to 12 qubits, some with added Bell pairs. For $k=10,12,14$ it found nothing above $B_k$. The same program found $3469.5$ at $k=16$. **[numerical]** The search does not cover non-stabilizer states or long periods.

## 3. Upper bound for $k=2$ and $k=4$

Let $\psi$ be pure on $n$ sites. For a subset $S$ let $A_S$ be the sum of $\langle P\rangle^2$ over strings with support exactly $S$, and $p_S=\operatorname{Tr}\rho_S^2=2^{-|S|}\sum_{U\subseteq S}A_U$. Three facts hold.
1. $A_\emptyset=1$ and $A_S\ge0$.
2. $p_S=p_{S^c}$, because $\psi$ is pure.
3. $Q_T=\sum_S(-1)^{|S\cap T|}p_S\ge0$ for every $T$. This is a shadow inequality [5]. Direct proof: with $\mathrm{SW}_x$ the swap of two copies at site $x$, $Q_T=\operatorname{Tr}\bigl[(\rho\otimes\rho)\prod_{x\in T}(1-\mathrm{SW}_x)\prod_{x\notin T}(1+\mathrm{SW}_x)\bigr]$. The factors commute and are positive.

The verifier stores numbers $\sigma_T\ge0$ and $\mu_S$. It checks, for every subset $U$, that the coefficient of $A_U$ in

$$\sum_{W}A_W+\sum_T\sigma_TQ_T+\sum_S\mu_S(p_S-p_{S^c})$$

is at most $t$ for $U=\emptyset$ and at most 0 otherwise. This proves $F_n\le t$. The results are $F_3\le3$ for $k=2$ and $F_5\le9$ for $k=4$. So $E_2\le3/2$ and $E_4\le9/2$. **[certificate]**

## 4. Upper bound for $k=6$, $8$ and $10$

**Anticommutation bound** (Lovász number, see [4]). Take $n=2k-1$ sites. There are $k$ windows, and all contain the middle site. Index vectors by the $k\,3^k$ strings. Let $J$ be the all-ones matrix. Let $Y$ be real symmetric, and nonzero only where the two strings anticommute. If $J+Y\le t$, then $\sum_WA_W(\rho)\le t$ for every state $\rho$.

*Proof.* Let $v_P=\operatorname{Tr}P\rho$, $a=\sum_Pv_P^2$ and $V=\sum_Pv_PP$. Let $M_{PQ}=\operatorname{Re}\operatorname{Tr}(\rho PQ)$. Then $M\ge0$, $M_{PP}=1$, and $M_{PQ}=0$ for anticommuting $P,Q$. Put $G_{PQ}=v_PM_{PQ}v_Q$. So $G\ge0$, $\operatorname{Tr}G=a$ and $\operatorname{Tr}YG=0$. Therefore $a^2=\langle V\rangle^2\le\langle V^2\rangle=\operatorname{Tr}JG=\operatorname{Tr}(J+Y)G\le ta$. ∎

**Reduction by symmetry.** Let the entry of $Y$ between string $P$ on window $W_i$ and string $Q$ on window $W_j$ depend only on $i$, $j$ and the set $D\subseteq W_i\cap W_j$ of sites where they differ. Call it $y_{ij}(D)$. The strings anticommute exactly when $|D|$ is odd. The mirror image of the chain gives $y_{ij}(D)=y_{j'i'}(D')$.

On each site split $\mathbb R^3$ into the span of $(1,1,1)$ and its complement. The matrix "equal" has eigenvalues 1 and 1 there. The matrix "different" has eigenvalues 2 and $-1$. Sites outside the overlap contribute the factor 3 on $(1,1,1)$ and 0 on the complement. So $J+Y$ splits into one block for each subset $S$ of a window. The block rows are the windows that contain $S$, and

$$K_S[i,j]=3^k\delta_{S,\emptyset}+3^{\,k-|W_i\cap W_j|}\sum_{|D|\ \mathrm{odd}}y_{ij}(D)\,(-1)^{|D\cap S|}\,2^{|D\setminus S|}.$$

The condition is $K_S\le t$ for all $S$. The blocks are at most $k\times k$. The verifier tests them by exact elimination. It also compares the block formula with the full matrix, word by word, for $k=2$ and $4$.

**Results. [certificate]**

| $k$ | $n$ | parameters | proved bound on $F_n$ | consequence |
|---|---|---|---|---|
| 6 | 11 | 164 | 81 | $E_6=27/2$ |
| 8 | 15 | 904 | 324 | $E_8=81/2$ |
| 10 | 19 | 4624 | 1250 | $E_{10}\le125$ |

**How the exact certificates were made.** A numerical solver gave $y$. If the bound is tight at Bell pairs, $tI-K_S$ must vanish on a known vector for each $S$ that is a union of pairs. These are linear equations with integer coefficients. I rounded $y$ and then solved these equations exactly. The verifier does not use this step. It tests only the final numbers.

**Where the method stops. [numerical]** For $k=10$ and $n=19$, the numerical optimum of this bound is $1249.20$, or $124.92$ per window. Bell pairs give $121.5$. So this relaxation, at this size, cannot prove that Bell pairs are optimal. The gap may come from the relaxation or from a better state. I do not know which. Natural next steps are more sites, unequal window weights, the facts of Section 3 added to the same program, or products of three strings.

I did not compute useful upper bounds for $k=12$ and $14$.

## 5. Summary of the logic

- $E_k=B_k$ for $k=2,4,6,8$, so $k_*\ge10$.
- $E_{16}>B_{16}$, so $k_*\le16$.
- $k_*$ is even by definition. So $k_*\in\{10,12,14,16\}$.

The definition of $k_*$ uses even $k$ because a chain of Bell pairs has no clean match for odd $k$.

## 6. Literature audit (29 December 2026)

DOI, title, authors, volume and page of all five cited works were checked in Crossref. I opened the arXiv version of each work.

| Work | What it contains | What it does not contain |
|---|---|---|
| [1] Ippoliti, *Quantum* 8, 1293 (2024) | Bell and GHZ block measurements. Cost $3^{k/2}$ for strings that fit Bell pairs, and $(3/2)^k$ for large GHZ blocks. Section 5.1 says that the set of compatible strings shrinks with block size. Section 5.3 asks for "more complex many-body entanglement structures optimized for learning different classes of properties of quantum states". | No optimum over all positions, no mixed patterns, no threshold in $k$ |
| [2] Ippoliti et al., PRL 130, 230403 (2023) | Random shallow circuits, cost about $k2^k$ for neighbouring-spin strings | No structured entangled bases |
| [3] Chen, Gong, Ye, FOCS 2024 | Copy number for any set of Pauli strings, up to a logarithm. Theorem 11 treats all full strings on one block, with $(3/2)^n$. | No chain, no windows at all positions |
| [4] de Gois, Hansenne, Gühne, PRA 107, 062211 (2023) | Lovász-number bound on sums of squared expectation values | No application to windows on a chain |
| [5] Huber et al., J. Phys. A 51, 175301 (2018) | Shadow inequalities | No application to windows on a chain |

**Later work.** I listed the papers that cite [1] in Semantic Scholar (35 records) and OpenAlex (49 records) and read all titles. I read or text-searched these nearest papers:
- arXiv:2610.04621 finds the best middle gate for one fixed block between two layers of random gates. It treats one block, not all positions.
- arXiv:2406.11788 (holographic shadows) and arXiv:2212.11963 give scaling with polynomial factors, not exact optima.
- arXiv:2412.18973 (derandomized shallow shadows) is an algorithm for given lists of strings.
- arXiv:2404.19211 (triply efficient shadow tomography) uses commutation graphs of other sets of strings.
- arXiv:2606.09947 uses Bell measurements to certify GHZ states.

None gives $E_k$, $k_*$ or a comparison of Bell and GHZ patterns over all positions. Web searches for the same question found nothing further. An absence of search hits is not a proof of novelty.

## 7. Candidate format

`python3 -I -B verify_proposal.py --candidate FILE` reads one JSON object. Exit code 0 means accepted, 1 means rejected.

**A state that beats Bell pairs.** Give $p$ commuting, independent generators as strings of length $p$ over `I`, `X`, `Y`, `Z`, with $p\le20$. Signs are not needed. The block is repeated along the chain. The program accepts only if the exact average is larger than $B_k$.

```json
{"type": "state", "k": 10, "generators": ["XXII", "ZZII", "IIXX", "IIZZ"]}
```

This example has the right form, but it is the Bell-pair state, so it is rejected.

**A certificate.** Give the parameters $y_{ij}(D)$ of Section 4 as integers over a common denominator `den`.

```json
{"type": "theta", "k": 10, "den": 16384, "y": [0, 0, 0]}
```

- The list `y` must follow the order of `key_list(k)` in the program. The keys are $(i,j,D)$ with windows counted from 0 and $D$ a bit mask (site $x$ is bit $x$). Each key is the smaller of itself and its mirror image. The keys are sorted.
- The optional entry `"bound"` is a rational number, given as a string, for $F_{2k-1}$. The default is $kB_k$. With the default, an accepted certificate proves $E_k=B_k$. With a larger bound it proves $E_k\le\texttt{bound}/k$ and leaves the case open.

Other proofs, such as stronger relaxations, non-stabilizer states or a written argument, are welcome but need their own check.

## References

Numbers [1] to [5] are as in `proposal.md`.

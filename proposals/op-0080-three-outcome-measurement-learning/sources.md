# Sources, proofs and checks

Notation: $F_d(N)$ is the best average fidelity with $N$ adaptive uses. $F_d^{\rm par}(N)$ allows only parallel uses. $\bar P$ is the projector orthogonal to $P$ for a qubit. $\Theta$, $O$ and $o$ refer to $N\to\infty$ at fixed $d$.

**Status.** Sections 1 and 6 quote published results. Sections 2 to 5 are new to my knowledge. No one has reviewed them.

## 1. Published results used

1. **Scaling.** $1-F_d(N)=\Theta(1/N^2)$. Lewandowska et al., PRA 106, 052423, Theorem 1.
2. **Unitary-box relaxation (qubit).** Replace the measurement box by $N$ parallel uses of the unitary. The optimal score $\tilde F(N)$ of this easier task satisfies $F_2(N)\le\tilde F(N)$, also for adaptive measurement uses. Same paper, Lemma 3 in Appendix B. The follow-up paper, PRA 110, 042422, Section III C, reduces indefinite causal order to the same bound.
3. **Port-based learner.** Port-based teleportation with entanglement fidelity $F^*_d(N)$ gives a parallel learner. The teleportation channel can be taken covariant, so its average state fidelity is $(dF^*_d+1)/(d+1)$. Hence $1-F_d^{\rm par}\le\frac{d}{d+1}(1-F_d^*)$. For $d=2$ the paper gives the score $\frac13+\frac23\cos^2\frac{\pi}{N+2}$, so $1-F_2^{\rm par}(N)\le\frac{2\pi^2}{3N^2}(1+o(1))$.
4. **Teleportation constant.** $F_d^*(N)\ge1-\lambda_1/(dN^2)-O(N^{-3})$. Here $\lambda_1$ is the first Dirichlet eigenvalue of the simplex $\{x_1\ge\dots\ge x_d\ge0,\ \sum x_i=1\}$. Christandl et al., CMP 381, 379, Theorem 1.4.
5. **Table for $d=2$, $N\le5$** (solver tolerance $10^{-5}$). PRA 110, 042422, Section IV.

| $N$ | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| parallel | 0.7499 | 0.8114 | 0.8676 | 0.8955 | 0.9187 |
| adaptive | 0.7499 | 0.8114 | 0.8684 | 0.8968 | 0.9189 |
| indefinite order | 0.7500 | 0.8114 | 0.8698 | 0.8981 | 0.9204 |

## 2. Exact formula for qubit schemes

**Retrieval as discrimination.** Let the memory state be $\phi_U$, and let $\Omega_i=\int dU\,P_{U,i}\otimes\phi_U$. The best retrieval gives

$$F=\tfrac12+\tfrac14\bigl\|\Omega_0-\Omega_1\bigr\|_1 .$$

**One weight $m$.** Suppose $\phi_U$ is the pure state $\sum_j\sqrt{p_j}\,U|j,m\rangle\otimes|r_j\rangle$, with unit vectors $r_j$ and $j\in\{N/2,N/2-1,\dots\}$, $j\ge|m|$. The Haar average is block diagonal in the total spin $J$ of the new qubit and the memory. Block $J=j+\frac12$ is reached from $j$ and from $j+1$. Put $a=j+1$ and $\rho_j=p_j/(2j+1)$, with $\rho_j=0$ outside the allowed range. In this block the operator is $|v_+\rangle\langle v_+|-|v_-\rangle\langle v_-|$, where the entries of $v_\pm$ are $\sqrt{p_j}$ and $\sqrt{p_{j+1}}$ times Clebsch-Gordan coefficients. The squared coefficients are $\frac{j+1\pm m}{2j+1}$ and $\frac{j+1\mp m}{2j+3}$, and the products for $j$ and $j+1$ have opposite signs. Therefore

$$\|v_+\|^2+\|v_-\|^2=2a(\rho_j+\rho_{j+1})=:S,\qquad |\langle v_+|v_-\rangle|=\sqrt{a^2-m^2}\,|\rho_j-\rho_{j+1}|=:O .$$

The trace norm of a difference of two rank-one terms is $\sqrt{S^2-4O^2}$. This gives

$$T_{a,m}(\rho_j,\rho_{j+1})=2\sqrt{4a^2\rho_j\rho_{j+1}+m^2(\rho_j-\rho_{j+1})^2},\qquad F=\tfrac12+\tfrac14\sum_JT .$$

At the two ends of the range one entry is zero. The formula then gives $2|m|\rho$, which is correct.

**Unitary box.** The replacement $U\to Ue^{i\varphi\sigma_z}$ leaves $P_U$ unchanged. So the average over $U$ removes coherence between different $m$ in the input state. The trace norm is convex, so one value of $m$ is optimal:

$$\tilde F(N)=\max_m\max_p\Bigl[\tfrac12+\tfrac14\sum_JT\Bigr],\qquad \sum_j(2j+1)\rho_j=1 .$$

**Parallel measurement box.** The box applies $U^\dagger$ to each input and then reads a string $z$ in the standard basis. By covariance we may take the input maximally entangled between each spin-$j$ space and a reference, with weights $p_j$, and with some state on the multiplicity space of dimension $m_j$. Let $z$ have weight $m$.

- The part of $|z\rangle$ in sector $j$ is $|j,m\rangle\otimes|\zeta_{j,z}\rangle$. Permutations act transitively on strings of weight $m$. So $\|\zeta_{j,z}\|^2=m_j/\binom{N}{N/2-m}$.
- With a maximally entangled multiplicity state, the memory after outcome $z$ is, up to normalisation and a fixed known rotation, $\sum_{j\ge|m|}\sqrt{p_j/(2j+1)}\;U|j,m\rangle\otimes|r_{j,z}\rangle$. It stays coherent over $j$.
- For any other multiplicity state, the weight in sector $j$ may depend on $z$. Its sum over all $z$ of weight $m$ is still $p_j/(2j+1)$.
- $T$ is concave on the positive quadrant. It is twice the square root of a quadratic form of signature $(1,1)$, because $(2a^2-m^2)^2-m^4=4a^2(a^2-m^2)\ge0$. So equal weights are optimal by Jensen's inequality.

With $r_j=p_j/(2j+1)^2$ this gives the exact optimum:

$$F_2^{\rm par}(N)=\max_{r\ge0}\Bigl[\tfrac12+\tfrac14\sum_{m}\sum_{J}T_{a,m}(r_j,r_{j+1})\Bigr],\qquad\sum_j(2j+1)^2r_j=1 .$$

**Tests.** The formula agrees with a brute-force Haar average for $N=1,2$ in the verifier, and for $N\le4$ with random weights in a separate exploratory run (15 digits). Its maximum is $0.750000,\,0.811420,\,0.867647,\,0.895647,\,0.918810$ for $N=1,\dots,5$. This matches the published parallel row to within $2\times10^{-4}$.

## 3. Parallel qubit constant: $N^2(1-F_2^{\rm par})\to2\pi^2/3$

The upper bound on the error is item 3 of Section 1. The lower bound uses the tangent of a concave function. $T$ is concave and homogeneous of degree one. So for any positive reference $s$,

$$T(r,r')\le r\,\partial_1T(s,s')+r'\,\partial_2T(s,s').$$

Sum these bounds, and let $W_j(s)$ be the total coefficient of $r_j$. Then $F_2^{\rm par}\le\frac12+\frac14\max_jW_j(s)/(2j+1)^2$. The top term $T(r_{N/2},0)$ is bounded with the same tangent and an extra value $s_{N/2+1}>0$.

*Expansion.* Put $\delta_a=(s_{j}-s_{j+1})/(s_j+s_{j+1})$ for $a=j+1$. Then

$$\partial_1T=2a-\tfrac{a^2-m^2}{a}(2\delta_a-\delta_a^2)+O(a\delta_a^3),\qquad \partial_2T=2a+\tfrac{a^2-m^2}{a}(2\delta_a+\delta_a^2)+O(a\delta_a^3).$$

At the lower end $a=|m|$ the factor $a^2-m^2$ vanishes, so the end term has the same form. Summing over $|m|\le j$ gives

$$\frac{W_j}{(2j+1)^2}=2-\frac{(2j+3)(2\delta_{j+1}-\delta_{j+1}^2)-(2j-1)(2\delta_j+\delta_j^2)}{3(2j+1)}+O(\delta^3).$$

*Reference.* Take $s_j=g(x)^2$ with $x=j+\frac12$, $g(x)=\sin(\pi x/X)/x$ and $X=(1+\eta)N/2$, $\eta>0$ fixed. Then $s$ is a smooth positive function of $x^2/X^2$ on the whole range. So $\delta_a=a\,E(a^2)$ with $E$ smooth on the scale $X^2$ and of size $X^{-2}$. Hence the finite differences equal their derivatives with error $O(X^{-3})$, uniformly in $j$. With $u=-g'/g$ the fraction becomes $\frac23(u'+2u/x-u^2)$. The function $g$ solves $-(x^2g')'=\lambda x^2g$ with $\lambda=\pi^2/X^2$, so $u'+2u/x-u^2=\lambda$. Therefore

$$1-F_2^{\rm par}(N)\ge\frac{\lambda}{6}-O(N^{-3})=\frac{2\pi^2}{3(1+\eta)^2N^2}-O_\eta(N^{-3}).$$

Let $N\to\infty$ and then $\eta\to0$. $\square$

## 4. Adaptive qubit constant: $N^2(1-F_2)\to j_0^2$

**Lower bound on the error.** By item 2 of Section 1 it is enough to bound $\tilde F(N)$. Use the tangent method for one $m$, with coefficients $W_j$ compared to $2j+1$. Take $s_j=g^2$, $g=J_0(c\sqrt y)$, $y=(j+\frac12)^2-m^2$, $c=j_0/X$, $X=(1+\eta)N/2$, for **every** $m$. Since $y\le N^2/4+O(N)$, the function $g$ is positive and smooth in $y/X^2$, uniformly in $m$. The expansion of Section 3 gives

$$\frac{W_j}{2j+1}=2+\frac{4\,(y\,g_y)_y}{g}+O(X^{-3})=2-c^2+O(X^{-3}),$$

because $4(yg_y)_y=-c^2g$ is the Bessel equation. So $1-\tilde F\ge c^2/4-O(N^{-3})=j_0^2/((1+\eta)^2N^2)-O_\eta(N^{-3})$. Let $\eta\to0$.

**An adaptive scheme that reaches it.** Fix $\eta>0$.

1. *Rough estimate.* Spend $\lceil N^{0.9}\rceil$ uses on eigenstates of the three Pauli operators. By Hoeffding's inequality the signed axis of outcome 0 is known within angle $\theta\le N^{-0.4}$, except with probability $e^{-\Omega(N^{0.1})}$. Work in the estimated frame. Up to an irrelevant right phase, $U$ is then a rotation by an angle at most $\theta$.
2. *Main use.* Let $N'=N-\lceil N^{0.9}\rceil-\lceil\eta N\rceil$, $K=N^{0.8}$ and $M=N^{0.65}$. Send in $N'$ qubits. In sector $j$ prepare $\sum_{|m'|\le\min(j,K)}|j,m'\rangle|m'\rangle$ with a maximally entangled multiplicity state. Choose the sector weights so that the weight of each single term $|j,m'\rangle|m'\rangle$ is a common constant times $p_j$.
3. *Weight outcome.* The box returns a string of weight $m$. The rotation generator is tridiagonal in $m'$ with norm at most $j$. So its matrix elements with $|m-m'|>M$ are at most $\sum_{n\ge M}(j\theta)^n/n!\le(3j\theta/M)^M$ for large $N$. This is smaller than any power of $N$, because $j\theta\le N^{0.6}$.
4. *Good outcomes, $|m|\le K-M$.* The cut-off at $K$ is then invisible up to that tiny error. The memory is $\sum_{j\ge|m|}\sqrt{p_j}\,U|j,m\rangle\otimes|r_{j,z}\rangle$ after normalisation. This is the optimal form for a unitary box, with $|m|\le K=o(N)$. The optimal retrieval of Section 2 can be taken covariant, so its score does not depend on $U$.
5. *Error for good outcomes.* Choose $p_j\propto(2j+1)J_0(j_0(j+\frac12)/X')^2$ with $X'=N'/2+1$. Use $\sqrt{1-t}\ge1-\frac t2-\frac{t^2}2$ for $0\le t\le1$. The leading error is $\frac14\sum_a\frac{a^2-m^2}{a}\frac{(\rho_j-\rho_{j+1})^2}{\rho_j+\rho_{j+1}}\to\frac14\cdot\frac{\int_0^{X'}xg'^2dx}{\int_0^{X'}xg^2dx}=\frac{j_0^2}{4X'^2}$. The factor $a^2-m^2\le a^2$ only helps. Removing $j<|m|$ changes the norm by $O(K^2/N^2)$. The quadratic remainder and the top term are $O(N^{-3})$. So the error is $(j_0^2+o(1))/N'^2$.
6. *Bad outcomes, $|m|>K-M$.* Their probability is $O(M/K)=o(1)$. Discard the memory and run the port-based learner on the $\lceil\eta N\rceil$ reserved uses. Its error is $O(1/(\eta N)^2)$, so the contribution is $o(1/N^2)$.

In total $1-F_2(N)\le(j_0^2+o(1))/((1-\eta)^2N^2)$. Let $\eta\to0$. $\square$

*Remark.* The lower bound also covers indefinite causal order, by item 2 of Section 1. So for qubits, indefinite order gives no gain in the leading constant.

*Numerical support.* For $N=1600$ the verifier finds $(N+2)^2(1-F_2^{\rm par})\in[6.0397,6.5667]$, against $6.5797$. For the unitary box, over all $m$, it finds $(N+3)^2(1-\tilde F)\in[5.5484,5.7832]$, against $5.7832$. These two runs use double precision with a margin of $10^{-11}$. They support the limits but do not replace the proofs.

## 5. Pair reduction: $1-F_d(N)\ge\frac{2(d-1)}d(1-F_2(N))$

Take any learner for dimension $d$ and a pair $\{i,k\}$ of outcomes. Let $V$ be a known Haar unitary on $\mathbb C^d$. Let the unknown qubit unitary $u$ act on the span of $|i\rangle,|k\rangle$. Then $U=V(u\oplus1)$ is Haar random. One use of the qubit box simulates one use of the box $P_U$. First test whether the state lies in $V\,{\rm span}(|i\rangle,|k\rangle)$. If it does, use the qubit box. If not, measure the remaining known basis vectors.

The learner returns $\{Q_l\}$. To answer a qubit query in the span, report $i$ for $Q_i$, $k$ for $Q_k$, and toss a fair coin for every other outcome. Let $E_{il}$ be the average of ${\rm Tr}(P_{U,i}Q_l)$ for $i\ne l$. The error of this qubit learner is

$$\tfrac12\Bigl[E_{ik}+E_{ki}+\tfrac12\sum_{l\ne i,k}(E_{il}+E_{kl})\Bigr]\ \ge\ 1-F_2(N).$$

Sum over all pairs. Each $E_{il}$ appears once with factor 1 and $d-2$ times with factor $\frac12$. The sum is $\frac d4\sum_{i\ne l}E_{il}=\frac{d^2}4(1-F_d)$. There are $d(d-1)/2$ pairs, so the claim follows. For $d=3$ the factor is $\frac43$. With Section 4,

$$\liminf_{N\to\infty}N^2(1-F_3(N))\ \ge\ \tfrac43j_0^2\approx7.7109 .\qquad\square$$

The published reduction gives $1-F_d\ge\frac1d(1-F_2)$. The factor here is larger.

## 6. Upper end of the bracket: $14\pi^2/3$

For $d=3$ the simplex in item 4 of Section 1 is a triangle. Its corners are $(1,0,0)$, $(\frac12,\frac12,0)$ and $(\frac13,\frac13,\frac13)$. Define on the plane $\sum x_i=1$

$$f(x)=\sum_{\sigma\in S_3}{\rm sgn}(\sigma)\cos2\pi\bigl(x_{\sigma(2)}+3x_{\sigma(3)}\bigr).$$

- $f$ is odd under exchange of two coordinates, so it vanishes on $x_1=x_2$ and $x_2=x_3$.
- The reflection in the line $x_3=0$ maps $(x_1,x_2,x_3)$ to $(x_1+x_3,x_2+x_3,-x_3)$. It maps the wave vector $(a,b,c)$ to $(a,b,a+b-c)$. On the plane, a shift of all three integers by the same amount does not change the wave. So the image is the negative of an odd permutation of $(a,b,c)$. Hence $f$ is odd under this reflection as well.
- $f$ is not zero. Its Laplace eigenvalue is $4\pi^2\bigl(0+1+9-\frac{16}3\bigr)=\frac{56}3\pi^2$.

So $f$ is a Dirichlet eigenfunction of the triangle and $\lambda_1\le56\pi^2/3$. Only this inequality is needed. Therefore $1-F_3^*\le\frac{56\pi^2}{9N^2}(1+o(1))$. Item 3 of Section 1 multiplies this by $\frac34$:

$$\limsup_{N\to\infty}N^2(1-F_3(N))\ \le\ \tfrac{14}3\pi^2\approx46.058 .\qquad\square$$

## 7. Literature audit (29 December 2026)

| Source | Read | What it contributes |
|---|---|---|
| Lewandowska, Kukulski, Pawela, Puchała, PRA **106**, 052423 (2022), [doi](https://doi.org/10.1103/PhysRevA.106.052423) | arXiv:2204.03029v2: main text, Lemma 3 | $\Theta(1/N^2)$ law; open-problem statement; qubit port-based score |
| Bisio, D'Ariano, Perinotti, Sedlák, Phys. Lett. A **375**, 3425 (2011), [doi](https://doi.org/10.1016/j.physleta.2011.08.002) | arXiv:1103.0480v2: abstract, conclusions, search of the text | task; $N\le2$ solved; sequential optimum at $N=3$; scaling named as next question |
| Christandl et al., CMP **381**, 379 (2021), [doi](https://doi.org/10.1007/s00220-020-03884-0) | arXiv:1809.10751: introduction, Theorem 1.4, conclusion | port-based constant as a Laplace eigenvalue |
| Lewandowska, Kukulski, PRA **110**, 042422 (2024), [doi](https://doi.org/10.1103/PhysRevA.110.042422) | arXiv:2405.11202v1: full text | qubit table; indefinite order; no constant |
| Turoboś, Marcinkowska, Puchała, arXiv:2610.36972v1 (27 October 2026, preprint) | abstract, introduction, search of the text | memory cost of heralded schemes; still quotes only $1-\Theta(N^{-2})$ for average fidelity |

I read the arXiv versions, not the typeset journal pages. I checked titles, volumes, pages and DOIs of the four journal papers with Crossref. I listed citing papers with Semantic Scholar (for the 2011 and 2022 papers) and OpenAlex (for the 2022 paper) and screened them by title. The Semantic Scholar query for the 2024 paper failed because of a rate limit. No title pointed to a leading constant for this task. An unpublished or differently worded result could still exist.

Topics examined and dropped because they are already settled:
- Tightness of the two-parameter Nagaoka bound. Physics Commons issues #3778, #5344 and #10748 describe strict gaps.
- Three orthonormal bases for all pure states in dimension 4. arXiv:2607.27719 reports a negative answer, according to a search summary. I did not read that paper.

## 8. Candidate format

A claimed bracket is one JSON file with rational strings:

```json
{"lower": "8", "upper": "46", "proof": "link or file name of the proof"}
```

Run `python3 -I -B verify_proposal.py --candidate FILE`. The screen passes if the interval is ordered, does not contradict the known bracket, improves at least one end, and names a proof. The exit code is 0 for a pass and 1 for a fail. **A pass is not a verification.** The proof must be reviewed.

For an exact value, submit a proof of both bounds. For an explicit learner at fixed $N$, also submit its memory states and retrieval operators, so that the score can be recomputed. For an upper bound on $F_3(N)$ at fixed $N$, submit a dual-feasible point with exact or interval arithmetic.

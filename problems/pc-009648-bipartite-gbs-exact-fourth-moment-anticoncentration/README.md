# PC-9648 (PC-009648) — Partial Result

**Card:** Sampling-scale average-case hardness in linear-mode bipartite Gaussian BosonSampling
**Live page:** https://openrsi.foundation/openrsi-physics/commons/p/PC-009648/ (read 2026-12-31; status "open", "Provisionally open", last checked 2026-12-13)
**Field:** quantum_information / computation-and-complexity
**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Claim type: Partial Result. The novelty is incremental.** This is not a full solution. The #P-hardness question stays open. Weak anticoncentration for this ensemble was already proved by Kolarovszki, Kaposi, Zimborás and Oszmaniec (arXiv:2604.15258, Prop. 6). See "Prior work and novelty" below.

## The question

Let $U$ be Haar-random on $U(m)$, with $m\ge2.1n$. Let $S,T$ be independent uniform occupation strings of $n$ photons on $m$ modes, so $D=\binom{m+n-1}{n}$ strings. Let $V=U[S|T]$ (row $i$ repeated $s_i$ times, column $j$ repeated $t_j$ times). The conditional probability is $p_U(S,T)=|\mathrm{Per}V|^2/(D\prod s_i!\prod t_j!)$. The card asks: is it #P-hard to estimate $|\mathrm{Per}V|^2$ to additive error $\prod s_i!\prod t_j!/(D\,\mathrm{poly}(n))$ on at least 3/4 of the inputs? The source is Bouland et al., arXiv:2312.00286, Sec. 7, Conjecture 4; Phys. Rev. X 16, 021059 (2026).

## What is proved here (all exact, for every $m\ge2$, $n\ge1$, so also for $m\ge2.1n$)

| Result | Statement | Status |
|---|---|---|
| Theorem A | $\mathbb E_U\lvert\mathrm{Per}V\rvert^2=\prod s_i!\prod t_j!/D$ for every pair $(S,T)$. So the card's error target is exactly (mean)/poly(n). | Standard (Schur orthogonality) |
| Theorem B | $\mathbb E_U\lvert\mathrm{Per}V\rvert^4=(\prod s!\prod t!)^2\sum_J a_J(S)a_J(T)/d_{(n+J,n-J)}(m)$ for every pair, collisions allowed, with $a_J(S)=\frac{2J+1}{2}\int_{-1}^1P_J\prod_iP_{s_i}$ (Legendre). | The Schur-lemma structure is prior work ([KKZO26] Prop. 1; [MTM+26] Prop. 2). **The Legendre closed form for $a_J$ is new** (not found in our search). |
| Theorem C | $\bar R(n,m)=\mathbb E_{S,T}[\mathbb E_U\lvert\mathrm{Per}\rvert^4/(\mathbb E_U\lvert\mathrm{Per}\rvert^2)^2]$ has a closed form. **$\bar R(n,m)<n+1$ for every $m\ge2$**, each term increases strictly in $m$, and $\bar R\to n+1$. | $\bar R$ equals $\mathrm{AC_{SBS}}(m,n,m)$ of [KKZO26], who prove $\Omega(mn/(m+n))$ and $O(\sqrt{mn})$. **The sharp, uniform, non-asymptotic bound $n+1$ is new.** |
| Corollary D | Weak anticoncentration: $\Pr_{U,S,T}[p_U\ge\theta/D^2]>(1-\theta)^2/(n+1)$, uniformly in $m$. This is the Aaronson–Arkhipov Gaussian constant. | Qualitative statement: prior work ([KKZO26] Prop. 6). Explicit uniform constant: new. |
| Corollary D′ | For at least 3/4 of the pairs $(S,T)$: $\Pr_U[p_U\ge\theta/D^2]>(1-\theta)^2/(4(n+1))$. | Elementary (Markov) |
| Corollary F | $\mathbb E_U\sum_{S,T}p_U^2<(n+1)/D^2$, so $\mathbb E\,H_2>2\ln D-\ln(n+1)$. | Restatement of Theorem C |
| Proposition E | For $S=ne_1$ and collision-free $T$: $\Pr_U[p_U\ge\theta/D^2]\le\rho/\sqrt\theta$. We prove $\rho^2<e^{-0.14n}$ rigorously for even $n\in[10,200]$ at $m=\lceil2.1n\rceil$. Pointwise anticoncentration fails, so the averaging over $S,T$ is essential. | Related to [KKZO26] Eq. (98) (moment ratio, $d=1$). The direct probability bound is ours. |

**Method.** First, Schur's lemma on $\mathrm{Sym}^n\otimes\mathrm{Sym}^n$, which is multiplicity-free by Pieri's rule. Second, an exact identity $C_{U(m)}=C_{U(2)}+(m-2)N$ between the Casimirs of the commuting pair $U(m)\times U(2)$. This identity maps the isotypic projectors to total-spin projectors of $m$ per-mode spins $j_i=s_i$. Third, the two-mode rotation amplitude $\langle s,s|R_\beta|s,s\rangle=P_s(\cos\beta)$. Averaging over $S$ turns $\prod P_{s_i}$ into the Gegenbauer polynomial $C^{(m/2)}_n$, and the DLMF connection formula gives a closed form. Each term increases strictly in $m$. A telescoping identity shows that the $m\to\infty$ limits sum to exactly $n+1$.

**Independent cross-checks.** Theorems A and B agree with exact Weingarten-calculus values in 64 cases ($n=2,3$, collisions on both sides). For a collision-free input, our formulas reproduce exactly the published closed form $P_2(m,n)$ of Mhiri et al. (arXiv:2604.14323, Theorem 1, Eq. (40)), in 75 cases.

## What is NOT proved (open gaps)

* The card's question, #P-hardness at the sampling scale, is **not** proved. The best known error is $e^{-5n\log n-O(n)}$ ([BBD+] Theorem 8).
* **Strong** anticoncentration is **not** proved. The conjecture needs $\Pr[\lvert\mathrm{Per}V\rvert^2\ge\varepsilon]>1/4$; otherwise "output 0" already meets the error target. For this ensemble, $\bar R=\Theta(n)$ when $m=\Theta(n)$: the lower bound is from [KKZO26], and our exact values give $\bar R\approx0.69n$ at $m=\lceil2.1n\rceil$. So no fourth-moment (Paley–Zygmund) argument can give a constant fraction here. This differs from standard BosonSampling with a collision-free input, where [MTM+26] and [KKZO26] get a constant fraction. The random input pattern $S$ is what makes $\bar R$ grow.
* External classical inputs used without our own proof: Pieri's rule, the hook-content formula, DLMF 18.5.8/18.7.9/18.12.4/18.12.11/18.18.16, Dirichlet moments, Schur orthogonality, Paley–Zygmund, and Toda's theorem (used only in a remark). The verifier tests the first four on small cases.
* We did not read Appendix D of [KKZO26] (Prop. 12, explicit bounds). It might already contain explicit constants that we have not compared with.

## Prior work and novelty (literature check, 2026-12-31)

* **Physics Commons / GitHub.** The live card shows status open, `n_solutions` 0, and no recorded progress beyond the source paper. We searched the `OpenRSI-Foundation/physics-commons` repository, and GitHub globally, for issues and PRs matching `PC-9648`, `PC-09648`, `PC-009648`, "bipartite Gaussian BosonSampling" and "BosonSampling linear". There is no issue or PR about this card. The only hits were fuzzy matches on other cards, such as issue #9648, a challenge to PC-4684. Nothing was posted.
* **[KKZO26] Kolarovszki, Kaposi, Zimborás, Oszmaniec, arXiv:2604.15258** (v1 16 Apr 2026, v2 20 Nov 2026). Sec. VI.2, Eq. (53), is Scattershot / Twofold Scattershot Boson Sampling postselected to $n$ photons per leg: $p_U=|\mathrm{per}(U_{n,m})|^2/(|S_{d,n}|\,n!\,m!)$. With $d=m$ this is exactly the card's distribution. Eq. (20) is the Pieri decomposition, Prop. 1 Eq. (30) is the Schur-lemma second-moment formula, and Eq. (96) defines $\mathrm{AC_{SBS}}$, which equals our $\bar R$. **Prop. 6, Eq. (97): $\mathrm{AC_{SBS}}(m,n,m)=\Omega(mn/(m+n))$ and $O(\sqrt{mn})$; "weakly anticoncentrates when d=m".** They state that they do not cover "Bipartite Gaussian Boson Sampling". However, the postselected bipartite distribution of [BBD+] Eq. (20) coincides with their Eq. (53) at $d=m$. No Legendre expression and no $n+1$ bound appear in the parts we read.
* **[MTM+26] Mhiri, Thomas, Monbroussou, Chabaud, Holmes, Kashefi, arXiv:2604.14323** (15 Apr 2026). Standard BosonSampling with a collision-free input. Lemma 1 (multiplicity-free decomposition, credited to Arienzo et al., PRX Quantum 6, 020305 (2025)), Prop. 2 Eq. (33), Theorem 1 Eq. (40) (exact $P_2$), Theorem 2 ($P_2=c+1+o(1)$ for $m=cn$), and Corollary 2 (constant-probability anticoncentration for $m=cn$). They treat no random or collision-containing inputs and no bipartite GBS. Our Check 13 reproduces their Eq. (40) exactly.
* **[Nez21] Nezami, arXiv:2104.06423.** Representation-theoretic moments of permanents of $k\times k$ Haar minors. These are collision-free; there is no repeated-row formula and no anticoncentration proof.
* **[BBD+] Bouland et al., arXiv:2312.00286 / PRX 16, 021059.** Anticoncentration is only conjectured there (Conjecture 2): "it remains open to prove anticoncentration for any variant of BosonSampling". That was the status at v2 (Mar 2025), before [KKZO26] and [MTM+26].
* **[GBA+22] Grier et al., Quantum 6, 863 (2022), arXiv:2110.06964.** Bipartite GBS hardness for $m\sim n^2$, under conjectures. It contains no Haar fourth moments.
* **Not overlapping, abstracts read:** arXiv:2607.22088 (i.i.d. Gaussian permanents), arXiv:2608.17065 (Gaussian Gram hafnians), arXiv:2609.01241 and arXiv:2312.08433 (hafnian second moments in GBS).
* **Not found anywhere:** a Legendre or Gegenbauer formula, or per-mode $U(2)$ spin coupling, for permanent moments with collisions; and a bound $\bar R<n+1$ uniform in $m$.

## Files

* `proof.md`: full statements and proofs, the prior-work map (§0.1), the verification map, and references.
* `verify_all.py`: standalone verifier. It uses only the Python standard library, exact `Fraction` arithmetic, rational interval bounds for $\pi$ and $e$, a single thread, and no network. It runs 13 checks and 13 negative-control mutations. Each mutation must make its check return False, and all 13 do.
* `verification_output.txt`: exact stdout of the command below.

## Reproduce

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py > verification_output.txt
```
The command exits with code 0. Two independent runs produce byte-identical output. Runtime is about 20–30 s.

## Verified sources (opened online, 2026-12-31)

* Card: https://openrsi.foundation/openrsi-physics/commons/p/PC-009648/
* [BBD+] https://arxiv.org/abs/2312.00286 (HTML v2: Sec. 6 Conjecture 2; Sec. 7 Eq. (20), Conjecture 4, Theorems 7–8, footnote 10). Crossref https://api.crossref.org/works/10.1103/xc7b-sjm5 gives Phys. Rev. X 16(2), 021059, published 2026-06-24.
* [KKZO26] https://arxiv.org/abs/2604.15258 (HTML v2, read up to Appendix A).
* [MTM+26] https://arxiv.org/abs/2604.14323 (HTML v1, read through the start of Appendix B).
* [AA13] https://theoryofcomputing.org/articles/v009a004/ (Theory of Computing 9(4), 143–252: Lemma 8.8 $\mathbb E[P_n^2]=n+1$; Theorem 8.6).
* [CS06] https://arxiv.org/abs/math-ph/0402073 and Crossref 10.1007/s00220-006-1554-3 (Prop. 2.3 Eq. (9); Cor. 2.4 Eq. (11)).
* [Nez21] https://arxiv.org/abs/2104.06423
* [GBA+22] https://quantum-journal.org/papers/q-2022-11-28-863/ (arXiv:2110.06964).
* DLMF: https://dlmf.nist.gov/18.18#E16, https://dlmf.nist.gov/18.12#E4, https://dlmf.nist.gov/18.12#E11, https://dlmf.nist.gov/18.5#E8, https://dlmf.nist.gov/18.7#E9, https://dlmf.nist.gov/18.3, https://dlmf.nist.gov/18.9
* Hook-content formula: Stanley, arXiv:0807.0383 (quotes EC2 Cor. 7.21.4). Pieri's rule: Gudim, arXiv:1410.0427 §2.3 (quotes Fulton–Harris §6.1). We did not inspect the two books.
* Not opened: Arienzo et al., PRX Quantum 6, 020305. It is cited only as [MTM+26]'s source for the decomposition.

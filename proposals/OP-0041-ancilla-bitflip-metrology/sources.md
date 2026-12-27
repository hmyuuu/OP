# Source record and bounds for one-qubit memory

Checked 28 December 2026 in Taipei. The two published papers below motivate the question. The exact optimization target and the bounds in the second half of this file are this proposal's formulation and calculations. They are open to independent review.

## Published sources

**[1] Sisi Zhou.** [Limits of Noisy Quantum Metrology with Restricted Quantum Controls](https://doi.org/10.1103/PhysRevLett.133.170801). *Physical Review Letters* **133** (17), 170801, 22 October 2024. The [Crossref record](https://api.crossref.org/works/10.1103/PhysRevLett.133.170801) lists APS, journal article, author, title, volume and date. [arXiv:2402.18765v2](https://arxiv.org/abs/2402.18765v2) identifies the published version and links the same journal DOI. Crossref lowercases the DOI.

- The [opened author PDF](https://arxiv.org/pdf/2402.18765v2#page=2) contains the paper and supplement. Figure 1(e) on PDF p. 2 allows bounded noiseless memory and unital controls. Every unitary control in the proposal belongs to this class.
- On [p. 3](https://arxiv.org/pdf/2402.18765v2#page=3), Eq. (2) is a dephasing channel followed by an $X$ rotation. Theorem 2 gives an order- $N$ upper bound for strategies (c) and (e). Theorem 3 on p. 4 gives a unitary construction of this order in the case at hand. The noise axis and signal axis are interchanged relative to [2] by Hadamard conjugation. The parameter in [1] is half the rotation angle in [2], so its QFI for that parameter is four times the QFI used here.
- The [Discussion, p. 5](https://arxiv.org/pdf/2402.18765v2#page=5) identifies the question of “how the QFI varies as the size of the ancilla changes”. In [Supplement section E.4, printed p. 15, PDF p. 22](https://arxiv.org/pdf/2402.18765v2#page=22), Theorem S3, Eqs. (E58)–(E59), the bound is $`2^{n_A}\mu_1 N`$. The text says “$\mu_1$ is a constant independent of $n, n_A$”. Here $n_A=1$. This proves the order of growth without identifying the sharp prefactor.

**[2] Qiushi Liu and Yuxiang Yang.** [Efficient tensor networks for control-enhanced quantum metrology](https://doi.org/10.22331/q-2024-12-18-1571). *Quantum* **8**, 1571, 18 December 2024. The [Crossref record](https://api.crossref.org/works/10.22331/q-2024-12-18-1571), [journal publication](https://quantum-journal.org/papers/q-2024-12-18-1571/) and [arXiv:2403.09519v3](https://arxiv.org/abs/2403.09519v3) agree.

- In the opened [journal PDF, Sec. 3.1, p. 8](https://quantum-journal.org/papers/q-2024-12-18-1571/pdf/#page=8), Eq. (21) uses $`U_Z(\theta)=e^{-i\theta\sigma_z/2}`$ after a stochastic $X$ error. Table 1 separates unitary from general channel controls. Figure 3 compares protocols at $p=0.1$ through 100 calls. The orange curve uses one ancilla and unitary controls. The blue curve allows general controls, including irreversible recovery. Their operating point of 1 radian is equivalent to zero since a known inverse rotation after each call can be folded into the next gate or the final measurement.
- The [p. 9 discussion](https://quantum-journal.org/papers/q-2024-12-18-1571/pdf/#page=9) says the ancilla “could still be useful by improving the coefficient of the scaling”. The authors compare with a specific strategy approaching $(1-p)/p$. Their finite data give no matching asymptotic converse. The pointwise definition in the draft also addresses the rank issue noted on p. 8, footnote 2.

## Follow-up review

The [OpenAlex citing list for Zhou](https://api.openalex.org/works?filter=cites:W4403640699&per_page=100&select=title,publication_date,doi) returned 25 titles dated 2024–2026. Its work record displayed 27 citations, so the list alone may omit items. The [list for Liu and Yang](https://api.openalex.org/works?filter=cites:W4392873945&per_page=100&select=title,publication_date,doi) returned 15 titles dated 2024–2026. The two lists overlap. I screened the titles, used targeted web and full-text literature searches, and checked these particularly close results.

| Work | What its result covers |
|---|---|
| Q. Liu and Y. Yang, [Heisenberg-Limited Quantum Metrology without Ancillae](https://doi.org/10.1103/vmd7-twd5), *Phys. Rev. Lett.* **135**, 140801 (2025), [PDF](https://arxiv.org/pdf/2403.04585v3#page=1) | Sufficient spectral conditions for quadratic growth in strategies with repeated channels, including interleaved unitary control. Here growth is already known to be linear. |
| P. Dulian, S. Kurdziałek and R. Demkowicz-Dobrzański, [QMetro++ – Python optimization package for large scale quantum metrology with customized strategy structures](https://doi.org/10.22331/q-2026-01-29-1991), *Quantum* **10**, 1991 (2026), [PDF](https://arxiv.org/pdf/2506.16524v3#page=1) | Tensor-network optimization and general QFI bounds. No sharp converse for this two-qubit unitary model was identified. |
| Q. Liu and S. Zhou, [Subsystem Quantum Error Correction for Noisy Quantum Metrology](https://arxiv.org/pdf/2606.19628#page=3), preprint, June 2026 | Their bit-flip example on p. 3 involves resetting a gauge subsystem. Unitary changes of basis around the reset do not make the reset a closed two-qubit unitary. |
| J. Naikoo, [Entanglement depth and ancilla efficiency in quantum channel estimation](https://arxiv.org/pdf/2608.11042#page=8), preprint, August 2026 | Restricts the rank of the input reduced state in an ancilla-assisted channel optimization. The resource here is memory retained throughout the sequence. |
| L. S. V. Santos and S. Nimmrichter, [Genuine advantages of coherent feedback-control in quantum metrology](https://arxiv.org/pdf/2612.04655#page=1), preprint, December 2026 | Derives bounds on classical feedback and studies thermometry and electron sensing. Those bounds do not determine the optimum over coherent two-qubit unitaries. |

Representative search strings included `"bit flip noise" "one ancilla" "unitary control" QFI estimation coefficient Liu Yang noisy optimal metrology 2026 2025`, `"unitary controls" ancilla "SQL" metrology "coefficient" ancilla-free scaling bit-flip 2026 Liu Yang` and the literature query `coefficient SQL one ancilla unitary control optimal bit flip noise quantum metrology Liu Yang 2026 2025 normalized QFI sequential strategies`. No matching determination of $c_1$ was found. This is a dated literature assessment. The papers pose the broader dependence on memory and motivate the coefficient. The limsup formulation is a precise specialization.

## Bounds derived for this draft

These arguments are independent of the literature claims above. In all calculations below, cyclically relabel Pauli axes by a known change of basis taking the original $X$ to $Z$ and the original $Z$ to $Y$. Thus the probe first undergoes a random $Z$ and then $e^{-i\theta Y/2}$. Identities on the memory are implicit. Write $\eta=1-2p=4/5$.

### Upper bound for arbitrary two-qubit unitaries

Condition on the independent classical error string only to form an upper bound by convexity of SLD QFI. Its probabilities are parameter independent. Let $V_k$ denote the suffix unitary along a fixed string starting just before call $k$, including the remaining controls. Set $`G_k=2i V_k^\dagger\dot V_k`$ at zero, $G_{N+1}=0$ and take the last control $U_N=I$. For an error bit $e_k$,

```math
G_k=Z^{e_k}(Y+U_k^\dagger G_{k+1}U_k)Z^{e_k}.
```

In dimension $d$ put $\langle A,B\rangle=\mathrm{Tr}(AB)/d$ for Hermitian matrices, $`\|A\|^2=\langle A,A\rangle`$, $`A_k=\mathbb E G_k`$ and $`m_k=\mathbb E\|G_k\|^2`$. Define $`B=U_k^\dagger A_{k+1}U_k`$ and $r=\langle Y,B\rangle$. Then $`m_k-m_{k+1}=1+2r`$. Averaging the conjugation by $Z$ multiplies its anticommuting subspace by $\eta$ and fixes its commuting subspace. The anticommuting part of $B$ has squared norm at least $r^2$. Hence

```math
\|A_k\|^2-\|A_{k+1}\|^2\le\eta^2(1+r)^2-r^2.
```

Adding this inequality divided by $\eta$ to the moment identity gives an upper bound of $9-\tfrac9{20}(r-4)^2$ on the combined increment. Summing gives $`m_1+\|A_1\|^2/\eta\le9N`$. For a unitary branch, the SLD spectral formula bounds QFI by the variance of $G_1$, since the generator is $G_1/2$. That variance is at most a quarter of the squared spectral diameter, hence at most $\mathrm{Tr}(G_1^2)/2$. Averaging proves $F_Q\le9dN/2$. This yields 18 per call for $d=4$ and 9 for $d=2$.

### No-memory boundary

Start in $|0\rangle$ and add a known $Y$ rotation of angle $\delta$ after every call. Absorb the last rotation into the readout. On a branch the net rotation angle is $(\theta+\delta)S_N$, with $S_0=0$, $`S_j=1+(-1)^{e_j}S_{j-1}`$. A computational-basis measurement sees probability $\mathbb E\sin^2((\theta+\delta)S_N/2)$. At fixed $N$ its Fisher information at zero tends to $\mathbb E S_N^2=9N-40(1-\eta^N)$ as nonzero $\delta$ tends to zero. This follows by expanding the sine and iterating the first two moments. Dividing by $N$ and taking the limit proves sharpness for $d=2$. At exactly zero bias the pointwise QFI instead equals $(\mathbb E S_N)^2$, since only the averaged first derivative enters. Treating these two values as equal would change the benchmark.

### A finite witness with one memory qubit

Use basis indices $0,1,2,3$ for $00,01,10,11$, probe first. Define

```math
T_{ij}=|j\rangle\langle i|-|i\rangle\langle j|,\qquad J=T_{02}+T_{13}=-iY\otimes I,\qquad P_j=|j\rangle\langle j|.
```

Start in $|00\rangle$. Use one row per block, in the order shown.

| Calls at $N=100$ | $v$ | $w$ | $y$ | $z$ |
|---|---:|---:|---:|---:|
| 1–34 | −56 | −14 | 4 | 14 |
| 35–67 | −3 | −30 | −25 | 30 |
| 68–100 | 29 | −65 | −71 | 50 |

For $a(t)=2\arctan(t/2000)$ use the following gate after each call. Products act rightmost first.

```math
\exp(i a(y)P_2+i a(z)P_3)
\exp(a(v)T_{12}+a(w)T_{03})\exp(a(1)J).
```

Measure odd parity $`P_1+P_2`$ after the final gate. This last gate can be incorporated in the POVM. The sine and cosine of $a(t)$ are the rational numbers $4000t/(2000^2+t^2)$ and $(2000^2-t^2)/(2000^2+t^2)$. The script propagates the state and twice its derivative using a shared integer denominator. If $q$ denotes the odd probability, the certified classical FI per call $`q'(0)^2/[100q(0)(1-q(0))]`$ lies in $`[10.14536098,10.14536099)`$. Omitting the bias $a(1)$ leaves parity fixed at the operating point and breaks the regular Bernoulli calculation. The checker rejects this and a nonunitary gate.

### A lower bound for the limsup

Use $N$ divisible by three, with each block lasting $N/3$ calls. Let $h=N^{-1/2}$ and use a local variable $`u=\sqrt N\,\theta`$. For each row of the table set

```math
B=(vT_{12}+wT_{03})/100,\qquad
D=i(yP_2+zP_3)/10,\qquad
K=(1/100+u/2)J,\qquad A=B+K .
```

The **control** is $e^{h^2D}e^{hB}e^{hJ/100}$. The unknown rotation is part of the query. Combining it with this last factor gives $e^{hK}$. These scaled gates define a separate family from the finite rational witness. They depend only on $N$ and the row.

Let $P$ project matrices onto the probe's two diagonal blocks, $Q=I-P$, and write $`L_M(x)=[M,x]`$. The error average acts as $P+\eta Q$. Expansion of the controlled step gives

```math
\left[I+hL_A+h^2\left(L_{D+[B,K]/2}+\tfrac12 L_A^2\right)+O(h^3)\right](P+\eta Q).
```

The first-order term exchanges the two subspaces, while the second-order terms preserve them. With $x=P\rho$ and $b=Q\rho$, within each constant block the recurrence is

```math
\begin{aligned}
x_{j+1}&=x_j+h\eta L_A b_j+h^2(L_{D+[B,K]/2}+\tfrac12L_A^2)x_j+O(h^3),\\
b_{j+1}&=\eta b_j+hL_A x_j+O(h^2).
\end{aligned}
```

Here are details controlling both the limit and its derivative. Work at $u=0$ with each matrix augmented by its first $u$ derivative. Every linear map $T(u)$ acts on such pairs by the block matrix with $T$ on both diagonals, $T'$ below and zero above. The expansion and the subspace relations hold in this finite-dimensional space as well. For small $h$ the norms of the diagonal blocks of the step on these two subspaces are bounded by $1+Ch^2$ and $`\eta+Ch^2<1`$, and the cross terms by $Ch$. Thus the fast component, starting from zero, is at most $C' h$ times the running maximum of the slow component by geometric summation. That maximum grows by at most a factor $1+C''h^2$ per step and stays bounded for $N=h^{-2}$ steps. This justifies uniform remainders and $`x_{j+1}-x_j=O(h^2)`$.

Subtracting $`hL_A x_j/(1-\eta)`$ from the fast recurrence now gives

```math
b_j=\frac{h}{1-\eta}L_A x_j+O(h^2)+O(h\eta^j)
```

with $j$ counted from the current block's start. The last term allows for the $O(h)$ initial mismatch at each switch. Substitution gives an Euler step of size $h^2$ with generator on the diagonal blocks

```math
\mathcal L=L_{D+[B,K]/2}+\left(\tfrac12+\frac{\eta}{1-\eta}\right)L_A^2
=L_{D+[B,K]/2}+\tfrac92L_A^2.
```

The per-step errors $O(h^3+h^2\eta^j)$ sum to $O(h)$ after bounded propagation. The limiting state and derivative therefore come from the product of three augmented exponentials $`e^{\mathcal L_3/3}e^{\mathcal L_2/3}e^{\mathcal L_1/3}`$ on the initial pair $(P_0,0)$. In this product each generator is understood to act on the augmented space. The parity observable sees only diagonal blocks.

The checker represents each block-diagonal Hermitian matrix by its four diagonal entries followed by the real and imaginary parts of entries 01 and 23. The augmented generator for each duration has denominator 60000. For example, the numerator of its state action is

```math
L_{200\widehat D+[\widehat B,\widehat K]}+9L_{\widehat A}^2,\qquad
\widehat M=100M.
```

Differentiation uses $\widehat K'=50J$. The code truncates each exponential at order 160 with exact integer sums. The sum $`b_*`$ of the three induced infinity norms is $916381/60000$. The initial vector has infinity norm 1. All omitted products have total degree at least 161, so the multinomial theorem bounds the error in any coordinate by

```math
\sum_{j\ge161}\frac{b_*^j}{j!}\le
\frac{b_*^{161}}{161!}\frac{1}{1-b_*/162}<10^{-20}.
```

The script adds two coordinate errors for each of $q$ and $\partial_u q$, verifies $`0<q<1/2`$ and $`\partial_u q>0`$ throughout, and brackets the Bernoulli FI. Since $`\partial_\theta=\sqrt N\,\partial_u`$, the limiting FI **per call** lies in $`[10.33307446,10.33307447)`$. This proves the proposed lower bound subject to the analytic argument above. The interval encloses the performance of this particular readout. A better protocol or measurement could exceed it.

## Redacted work log

Local date 2026-12-28, Asia/Taipei. Times are approximate. No external submission was made.

- 02:00–02:04 — Read the brief and issue form, downloaded the two public catalogs, located Zhou's classification and checked the published DOI. Screened distinct questions about restricted controls and the size of noiseless memory.
- 02:04–02:08 — Followed citations and checked the two-qubit case against Liu and Yang's Fig. 3. Chose the sharp linear coefficient, defined the SLD convention and screened catalog and GitHub results. Derived the error-history bound and the vanishing-bias benchmark.
- 02:08–02:11 — Explored real and complex control sequences with a small numerical optimizer. Restricted the useful three-block sequence to real plane rotations and two phases, rounded the half-angle parameters and selected a binary parity measurement. No numerical optimizer output is trusted as a proof.
- 02:11 onward — Implemented exact finite propagation and an independently checkable Taylor bound. As a cross-check, direct complex channel matrix powers with centered finite differences gave about 10.33308 per use at three million uses. That floating-point check is diagnostic only. Replayed the integer checker and reviewed the search record.

# PC-3295 (PC-003295) — Partial Result

**Card:** Near-Fermi-surface momentum occupations of the true 3D mean-field Fermi-gas ground state
(mathematical_physics / kinetic-and-mean-field-limits; https://openrsi.foundation/openrsi-physics/commons/p/PC-003295/)

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Claim type:** **Partial Result.** This is not a Full Solution. The pointwise statement in the card's checker scope is still open.

## The card's target (checker scope, quoted from the live page)

> "For radial, nonincreasing, nonnegative summable Fourier coefficients, the pointwise exact ground-state occupation defect agrees with the discrete RPA defect up to o(1/(k_F e(q))), uniformly for | |q| - k_F | <= 1 on both sides of the Fermi surface and over all normalized ground states."

## What is proved

Notation: $\delta n_\Psi(q)=|n_\Psi(q)-\mathbf 1_{B_F}(q)|$. The functions $e(q)$ and $n^{\rm RPA}(q)$ are the discrete objects of Benedikter–Lill–Naidu (arXiv:2511.03654).

**Theorem 1 (energy-weighted RPA sum rule for the true ground state).** Take the card's class of potentials ($\hat V\ge0$, radial, nonincreasing, summable), or the class with $\sum\hat V_k|k|<\infty$. Then, uniformly over all normalized ground states, and over all states with energy $E_{\rm GS}+o(k_F)$:

$$\sum_{q\notin B_F} e(q)\,n_\Psi(q)+\sum_{q\in B_F}e(q)\bigl(1-n_\Psi(q)\bigr)=\sum_q e(q)\,n^{\rm RPA}(q)+o(k_F),$$

and the right-hand side lies between $c_V k_F$ and $C_V k_F$. So the exact ground state reproduces the RPA defect profile at leading order in this weighted $\ell^1$ sense, on both sides of the Fermi surface.

- An explicit finite-$k_F$ inequality comes with the theorem (Theorem 1(i) in `proof.md`).
- Corollary 4.1: no low-energy state can stay above, or below, the RPA profile by a fixed factor at every $q$.

**Lemma 3.1 (new exact identity, every $k_F$).** $\sum_q e(q)n^{\rm RPA}(q)=E_{\rm bos}-\partial_\mu E_{\rm bos}=\frac1\pi\sum_\ell\int_0^\infty\bigl[\log(1+x_\ell)-\tfrac{x_\ell}{1+x_\ell}\bigr]dt$.

The BLN discrete momentum distribution and the Christiansen–Hainzl–Nam (CHN) discrete correlation energy are therefore exact Hellmann–Feynman partners. Other exact by-products:

- $0\le n^{\rm RPA}(q)\le\|\hat V\|_1/(16\pi^4k_Fe(q))$, with strict positivity on its support.
- The exact f-sum rule $\sum_{p\in L_k}\lambda_{k,p}=|k|^2N/2$.
- An explicit lower bound $\sum_q e(q)n^{\rm RPA}(q)\ge\frac{k_F}\pi G(\hat V_{\ell_0}/(1080\pi^2))$, where $G(x)=\log(1+x)-x/(1+x)$.

**Theorem 2 (RPA static structure factor, mode by mode, true ground state).** Assume $\sum\hat V_k|k|<\infty$ and $\hat V_{k_0}>0$. Then $\langle\rho_{k_0}^*\rho_{k_0}\rangle_\Psi=|L_{k_0}|-\Sigma^{\rm RPA}_{k_0}+o(k_F^2)$, and $\Sigma^{\rm RPA}_{k_0}\asymp k_F^2$.

## Method

1. **Exact sandwich (Prop. 2.3).** Every ground state $\Psi$ of $H(\mu)=H_{\rm kin}+\mu k_F^{-1}H_{\rm int}$ gives a supergradient of the concave function $E_c(\mu)=E_{\rm GS}(\mu)-E_{\rm FS}(\mu)$. Also $\langle H_{\rm kin}\rangle_\Psi-T_{\rm FS}=\sum_qe(q)\delta n_\Psi(q)$ exactly (Lemma 2.1). Together these bound the weighted defect between two difference quotients of $E_c$, at every finite $k_F$.
2. **External input.** The CHN ground-state energy theorems (Forum Math. Pi 2023 Thm 1.3; JAMS 2026 Cor 1.3) give $E_c(\mu)$ at three fixed couplings $\mu\in\{1-h,1,1+h\}$. A CHN lattice-sum bound (Prop. A.1) controls $\partial_\mu^2E_{\rm bos}$ uniformly, at $O(k_F)$.
3. **Exact identity.** Lemma 3.1 identifies the Legendre-type combination $E_{\rm bos}-\partial_\mu E_{\rm bos}$ with $\sum_qe(q)n^{\rm RPA}(q)$. Let $k_F\to\infty$, then $h\to0$.

## Honesty statement: what is and is not established

- **Self-contained and rigorous:** Prop. 2.3; Lemmas 2.1, 2.2, 3.1, 3.2, 3.3, 5.1, 5.2, 5.3, 6.1.
- **Conditional on published theorems** that we quote but do not re-prove: Theorem 1(ii), Theorem 2, and Lemmas 3.4 and 6.2. The theorems are CHN23 Thm 1.3 and Props A.1, A.2 (arXiv:2106.11161v3), and CHN24 Assumption 1.1 and Cor 1.3 (arXiv:2405.01386v2). We read "radially decreasing" in CHN24 as non-increasing.
- **Open:** the pointwise $o(1/(k_Fe(q)))$ statement. So is any localization to $||q|-k_F|\le1$. Theorem 1 controls one linear functional of the defect, not the defect at each $q$. No convergence rate is claimed. `proof.md` §8 explains why single-mode Hellmann–Feynman needs energy precision far beyond current results. That is the obstruction noted in BLN Remark 4. It also names a concrete next target: CHN-type energy asymptotics for perturbed dispersions.
- No Lean formalization is provided. The card's checker type is Lean.
- A search of public Physics Commons issues for PC-3295, PC-03295 and PC-003295 found no prior solution. Issue #2684 (on PC-4412) explicitly says it does not resolve PC-3295. A search of arXiv found no prior statement of Theorem 1, Theorem 2, or Lemma 3.1. Novelty is claimed only to the extent of these searches.

## Files

| File | Content |
|---|---|
| `proof.md` | Full statements and proofs, the external inputs with exact sources, an open-gap analysis, and the verification map |
| `verify_all.py` | Standalone verifier: stdlib only, zero network, single thread, deterministic. Exact rational and rigorous interval arithmetic. 38 checks and 14 negative-control mutations |
| `verification_output.txt` | Byte-for-byte stdout of the command below |

Reproduce (takes about 50 s):

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

Expected result: exit code 0. The last lines are `SUMMARY: 38/38 checks passed; 14/14 negative-control mutants killed` and `OVERALL: ALL VERIFIED`. The command was run twice and both outputs are byte-identical to `verification_output.txt`.

What the verifier certifies:

- the exact lattice lemmas, including the f-sum rule, for many $k_F$ and all $\ell$ in a box;
- the kinetic identity on random exact occupation profiles;
- the calculus identities;
- Lemma 3.1 end to end with interval quadrature: both sides enclose the same value, about 30.86 (×π);
- the Hellmann–Feynman sandwich on a genuine truncated fermionic many-body Hamiltonian, with certified eigenvalue enclosures and Davis–Kahan eigenvector bounds.

It does **not** check the external CHN theorems.

## Primary sources (verified online, 2026-12-31)

- Benedikter, Lill, Naidu, arXiv:2511.03654v2 (2026).
- Benedikter, Giacomelli, Lauritsen, Lill, arXiv:2602.12067v2. Card source; not used in the proofs.
- Benedikter, Lill, J. Math. Phys. 66, 081901 (2025), doi:10.1063/5.0268726.
- Christiansen, Hainzl, Nam, Forum Math. Pi 11 (2023) e32, doi:10.1017/fmp.2023.31, arXiv:2106.11161v3.
- Christiansen, Hainzl, Nam, J. Amer. Math. Soc. 40 (2026) 235–316, doi:10.1090/jams/1080, arXiv:2405.01386v2.
- Christiansen, Hainzl, Nam, Commun. Math. Phys. 401 (2023) 1469–1529, doi:10.1007/s00220-023-04672-2.

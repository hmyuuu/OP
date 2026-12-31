# PC-4907 — Partial Result

**Problem:** PC-4907 (PC-004907), *Scalable relativistic wavefunction methods for vibrational parity violation in chiral molecules*.
Live page: https://openrsi.foundation/openrsi-physics/commons/p/PC-004907/
**Claim:** **Partial Result** (not a full solution). No relativistic coupled-cluster calculation was run.
**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result in a few lines

The problem asks for convergence "for the transition difference itself", $T_{n\to n'}=E^{\rm PV}_{n'}-E^{\rm PV}_n$. This work gives the exact link between electronic-structure error and transition error. It also gives an exact vibrational layer and a cheap protocol for the expensive correlated step. The protocol is tested on published quasi-relativistic data.

1. **Transfer identity (Theorem 1).** An electronic error curve $\delta(q)$ changes the transition by exactly $\int\delta(\rho_{n'}-\rho_n)$. Constant errors cancel. The change is at most $\|\delta'\|_\infty W_1(\rho_n,\rho_{n'})$, and this bound is sharp (1-D). In polynomial form, $T=\sum_{k\ge1}b_k\Delta M_k$, so **$E_{\rm PV}(q_e)$ has zero weight**. This answers the question left open by Sunaga & Saue (arXiv:2107.00682): their CCSD benchmark of the absolute $E_{\rm PV}$ does not test the vibrational-shift protocol. The relevant targets are $b_1,b_2,(b_3)$, weighted by the kernel $\Delta M_k$.
2. **Exact Morse layer (Theorem 2).** For a Morse mode, $\langle u\rangle_n=\langle u^2\rangle_n=(n+\tfrac12)/\lambda$ exactly ($u=1-e^{-ax}$). There is an exact rational recursion for all $\langle u^k\rangle_n$. A PV curve quadratic in $u$ gives levels exactly linear in $n$. On this class the second-order perturbative formula printed by Darquié et al. (arXiv:1007.3352) is **exact**, provided its $P^{[n]},V^{[n]}$ are read as derivatives. The $u^3$ term adds exactly $p_3(3/\lambda^2-3/(2\lambda^3))$ to the fundamental.
3. **Kernel (Theorem 3).** For harmonic + cubic potentials, $\Delta\langle q\rangle=-3g/\omega$ and $\Delta\langle q^3\rangle=5\,\Delta\langle q\rangle$ (fundamental).
4. **Conditioning (Theorem 4).** Harmonic/anharmonic cancellation amplifies relative errors by $\kappa=(|H|+|A|)/|T|$, and the bound is sharp.
5. **Test on published data (Brück et al., arXiv:2102.09897; C–F stretch of CHBrClF, CHClFI, CHBrFI, CHAtFI; ZORA-HF and ZORA-LDA):**
   * HF and LDA disagree in the **sign** of $E_{\rm PV}(q_e)$ for all four molecules. The transition changes by only 0.2–0.7 % of that disagreement.
   * $\kappa$ = 3.10, 2.23, 2.00, 1.44 (HF). Real cancellation is present.
   * One kernel number fitted on HF predicts the LDA transition within 1–5 % (interval-enclosed), although the true HF→LDA change is up to 35 %.
   * The C–F kernel is near-universal: $\Delta\langle q\rangle=0.18$–$0.21$, $\Delta\langle q^2\rangle=1.07$–$1.10$. Leave-one-molecule-out reproduces all 8 published transitions within 10 %. The harmonic-only kernel gets the sign wrong in 6/8.
   * 3 local gradient points give the PV curvature within 1.7 % of a 17-point global fit.
   * **Found in the source:** Table S23 prints LDA CHBrFI $b_4=-0.003719$ (energy fit) but $+0.00372$ (gradient fit). The conclusions hold for either sign.
6. **Protocol (KFP, proof.md §6).** Kernel from a cheap anharmonic force field. Only $b_1,b_2(,b_3)$ at the relativistic CC level, from 3–5 points or analytic gradients. Rigorous error budget $|\delta T|\le\sum|\delta b_k||\Delta M_k|+\dots$. Convergence is monitored on $T$ to accuracy $\varepsilon_T/\kappa$.

## What remains open (honest gaps)
* No relativistic CC (or any new electronic-structure) calculation. There is no heavy-element complex demonstration and no basis/correlation convergence study of our own. This is the core of PC-4907.
* Multi-mode effects are large in the source data (up to −105 % of the 1-D transition, CHAtFI LDA). Our test is 1-D only.
* The 6 % / 10 % agreement levels are empirical. No proved bound is given for the kernel truncation error.
* The multi-dimensional $W_1$ bound would need Kantorovich–Rubinstein duality. We did not verify it, so we do not claim it.
* The cubic force constants of Tables S12–S15 were not used: their header units could not be read with confidence.

## Files
* `proof.md` — statements and proofs (Theorems 1–4), the data analysis, the protocol, and the gaps.
* `verify_all.py` — stdlib-only, zero network, single thread. Exact `Fraction` and closed-interval arithmetic (no floats in any check). 27 checks plus 11 negative-control mutations; every mutation must fail.
* `verification_output.txt` — exact stdout of the command below.

## Reproduce
```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py > out.txt
cmp out.txt verification_output.txt     # byte-identical (checked on two consecutive runs)
```
Runtime is under 1 s. Expected last lines: `== SUMMARY: 27 checks, 0 failed` / `ALL CHECKS PASSED`.

## Sources (all opened and read for this work)
* Problem page: https://openrsi.foundation/openrsi-physics/commons/p/PC-004907/ (statement; $\Delta\nu=2(E_{n'}-E_n)/h$).
* A. Sunaga, T. Saue, *Towards highly accurate calculations of parity violation in chiral molecules: relativistic coupled-cluster theory including QED-effects*, https://arxiv.org/abs/2107.00682 (card: Molecular Physics, 2021). §4.2 and the conclusions state that the vibrational-shift protocol still has to be judged at the CC level.
* J. Ginges, A. Borschevsky, *Atomic Parity Violation: Standard Model Tests*, https://arxiv.org/abs/2611.07997, §6.2, Eq. (36) ($\Delta E=2E_{n\to n'}$). It notes that accurate relativistic CC calculations exist only for a few of the smallest systems.
* B. Darquié et al., *Progress toward a first observation of parity violation in chiral molecules by high-resolution laser spectroscopy*, https://arxiv.org/abs/1007.3352, §V (perturbative formula; harmonic/anharmonic cancellation stated qualitatively).
* S. A. Brück, N. Sahu, K. Gaul, R. Berger, *Quasi-relativistic approach to analytical gradients of parity violating potentials*, https://arxiv.org/abs/2102.09897 (v2). Tables II, IV, S7 caption, S23, S24 transcribed into `verify_all.py`.
* N. Saleh et al., *An oxorhenium complex bearing a chiral cyclohexane-1-olato-2-thiolato ligand …*, https://arxiv.org/abs/1803.02770, Table 2 (context only). With the B3LYP force field fixed, the 4-component PV shift of the 4-c1 antisymmetric Re=O stretch is 0.078 Hz (B3LYP), 0.166 Hz (PBE) and −0.828 Hz (HF). This shows the method sensitivity of a heavy-element candidate. It is not used in any check.
* Process: https://openrsi.foundation/openrsi-physics/join.txt. GitHub issues searched for PC-4907 / PC-04907 / PC-004907: no earlier submission for this problem was found.

No physical constants are used: all data stay in the source units ($10^{-12}$ cm$^{-1}$, dimensionless normal coordinates). Nothing was posted online.

**Tools used:** Claude (Anthropic) agent with Python 3 stdlib, `curl`, and `pdftotext`/`pdftoppm` for reading the source PDFs.

# PC-4729 — Partial Result

**Card:** PC-4729 (`PC-004729`). *Does the uniform electron gas saturate the three-dimensional Lieb–Oxford inequality?*
**Live page:** https://openrsi.foundation/openrsi-physics/commons/p/PC-004729/
**Type of submission:** **Partial Result.** This is **not** a full solution. The equality $C_3=-e_{\rm UEG}$ is neither proved nor disproved.

## Contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Files

| File | Content |
|---|---|
| `README.md` | This summary. |
| `proof.md` | All statements, complete proofs, sources, and open gaps. |
| `verify_all.py` | Standalone verifier. Python stdlib only, no network, single thread, exact rationals plus outward-rounded dyadic interval arithmetic (320 bits). It runs 36 checks and 15 negative-control mutations. |
| `verification_output.txt` | Exact stdout of the command below. |

Reproduce:

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

Expected: exit code 0, the last line is `OVERALL: ALL CHECKS PASSED`, and the output matches `verification_output.txt` byte for byte. The run takes about 7 s.

## Current status of the 3D question (checked in the sources, 2026-12-31)

* $C_3\ge-e_{\rm UEG}$ (Lewin–Lieb–Seiringer 2018). They state equality as a conjecture.
* $e_{\rm Jel}=e_{\rm UEG}\le\zeta_{\rm BCC}(1)\simeq-1.4442$ (Lewin–Lieb–Seiringer 2019).
* $C_3\le C_0-\delta$, with $C_0=\tfrac9{10}(4\pi/3)^{1/3}\simeq1.4508$ and $\delta>4.8\times10^{-23}$ (Pálsson, arXiv:2612.12980, Dec 2026 preprint). Physics Commons issue #9691 (accepted, AI-checked) refines this to $\delta=3.5\times10^{-17}$.
* $e_{\rm UEG}>-1.44810608529710981$ (Physics Commons issue #687, accepted, reviewer-confirmed in #2721). This improves the Lieb–Narnhofer bound $-1.4508$.
* $\Lambda_N$ is attained and strictly increasing in $N$ (Rosenzweig, arXiv:2608.17155, preprint).

## Results

### Part I — 3D (short consequences of cited theorems)

**Theorem A** (proof.md §3):

* $1.4442295\le-\zeta_{\rm BCC}(1)\le-e_{\rm UEG}<1.4481061$. The upper bound is the accepted community certificate in Physics Commons issue #687.
* $-e_{\rm UEG}\le C_3\le C_0-\delta$.
* The saturation gap satisfies $0\le C_3+e_{\rm UEG}<0.006564$, which is less than 0.46 % of $C_3$.
* $C_3=-e_{\rm UEG}$ holds if and only if $\Lambda_N\le-e_{\rm UEG}$ for every $N$. In that case the value is attained at no finite $N$.

**Proposition A.4 (certification window).** An explicit trial state proves $C_3>-e_{\rm UEG}$ *unconditionally* exactly when its ratio exceeds $W=1.44810608529710981$. Such a ratio must lie in $(W,\,C_0-\delta]$, a window of width $<0.002687$ that starts $0.268\%$ above the bcc value. The best published finite trial ($1.4119$ at $N=60$) is more than $0.0362$ short. Below $W$, a trial state can only give a conditional answer, for example conditional on bcc crystallization. This makes the card's suggested first step (optimize modulated droplets and compare with the bcc value) a precise, checkable target: certify a ratio above $1.44811$.

### Part II — exactly solvable 1D Riesz analogue (new mathematics)

Setting: $d=1$, $0<s<1$, where $-e_{\rm UEG}(s,1)=-\zeta(s)=\tfrac12+\tfrac s2\log 2\pi+O(s^2)$.

* **Theorem B.** For **every** $N$, the Cauchy density $N/(\pi(1+x^2))$ with the rotating regular $N$-gon plan matches the uniform gas to first order in $s$. So at first order, finite droplets tie with the uniform gas. Proof is exact; bookkeeping verified for $N\le400$.
* **Theorem C.** For $N=1$, $\pi^{3/2}/4\le\Lambda_1(\tfrac12,1)\le\Gamma(\tfrac14)/(2\Gamma(\tfrac34))$. In general $R_1^{\rm C}(s)\le\Lambda_1(s,1)\le\tfrac12\pi^{s-1/2}\Gamma(\tfrac{1-s}2)/\Gamma(1-\tfrac s2)$, and both bounds equal $\tfrac12+\tfrac s2\log 2\pi+O(s^2)$. Hence $\Lambda_1(s,1)=-\zeta(s)+O(s^2)$. The upper bound comes from Lieb's sharp HLS constant, which I evaluate in closed form by a conformal substitution.
* **Theorem D.** The first-order (logarithmic) Lieb–Oxford functional $c_N(\rho,P)$ is exactly invariant under all real Möbius maps.
* **Theorem E.** For the cyclic (Seidl) plan on the circle, the second variation at the uniform/Cauchy state is diagonal in Fourier modes, with eigenvalues $H_N(k)=\tfrac N8[k(N-k)-r(N-r)]$, $r=k\bmod N$. These are zero for $1\le k\le N$ and negative for $k>N$. Mode 1 is the Möbius symmetry. Modes $2..N$ are flat at second order but are not symmetries.
* **Conjecture F (sharp 1D logarithmic Lieb–Oxford inequality).** $c_N\le\tfrac12\log 2\pi$ for every $N$, with equality only on the Cauchy orbit. This is proved for $N=1$ (sharp log-HLS: Carlen–Loss, Beckner). For $N\ge2$ the support is Theorem E and numerics; the proof is open.

**Meaning.** In the 1D model the question "do finite modulated droplets beat the uniform gas?" is exactly degenerate at first order in $s$, for all $N$. It is decided only at order $s^2$. There, all numerics (proof.md §8) put the finite-$N$ values strictly below $-\zeta(s)$, which supports saturation. This also explains the very slow approach of finite-$N$ values to the UEG value.

## What is rigorous and what is not

| Item | Status |
|---|---|
| Theorem A, Prop. A.4 | Rigorous, given the cited theorems. [P26], [R26] and [DML26] are 2026 preprints. #687 and #9691 are community results, not peer reviewed. I read their statements, not their full proofs. |
| Theorems B, C, D, E | Rigorous proofs in proof.md. Finite identities are checked by `verify_all.py`. |
| Conjecture F ($N\ge2$) | Open. |
| Second-order statement "$\Lambda_N(s,1)<-\zeta(s)$ for small $s$" | Heuristic only (proof.md §7). |
| Tables in proof.md §8 | Floating-point numerics only. They are not part of the verifier. |
| bcc value | Taken to 4 significant digits of Pálsson's excess $4.071\times10^{-3}/r_s$. It is consistent with the value $\simeq1.4442$ in LLS 2019. |

## What `verify_all.py` checks

* **A1–A8:** 3D constants. $C_0$ in two equal forms (exact identity), the bcc value, the window width $<0.00657$, the relative gap, the $\lambda$-unit numbers quoted by Pálsson and by Seidl et al., and the certification window of Prop. A.4.
* **B1–B6:**
  * the Möbius identity (exact, on 300 random rational maps);
  * Möbius covariance bookkeeping;
  * the first-order Cauchy coefficient $=\tfrac12\log2\pi$ for $N\le400$ (exact, over formal logarithms);
  * the chord product $\prod 2\sin(\pi m/N)=N$ (interval);
  * roots-of-unity and Fejér sums (interval);
  * the Fejér polynomial identity (exact Chebyshev algebra);
  * the Hessian sign pattern (exact, $N\le200$, $k\le10N$).
* **C1–C6:**
  * $\zeta(1/2)$ by Euler–Maclaurin with a rigorous tail;
  * $\zeta(0)=-1/2$;
  * $\pi^{3/2}/4<-\zeta(1/2)<\Gamma(1/4)/(2\Gamma(3/4))$, with $\Gamma$ from Stirling under the DLMF 5.11(ii) error bound and the reflection formula as a cross-check;
  * both $N=1$ bounds have first-order slope $\log2\pi$;
  * the floating-lattice ratios on the uniform interval increase and stay below $-\zeta(1/2)$ for $N\le64$.
* **15 mutations:** each changes one claimed constant or identity. Every one must make its check fail, and every one does.

## Sources

The full list with the exact statements used is in proof.md §10. Main sources: arXiv:1705.10676, 1905.09138, 2612.12980, 2608.17155, 2607.11440, 1508.01715, 2203.12473, 1707.07664, 2202.09240, 2312.00614, 1506.04565, and DLMF §5.11.

GitHub (read only; nothing was posted): I found no issue that addresses PC-4729 itself. Related accepted issues that I read: #687 and #9691 (used in Part I), and #3845, #14603, #11093 (checked for overlap with Part II; none found). Issue #4118 lists PC-4729 only as a related entry.

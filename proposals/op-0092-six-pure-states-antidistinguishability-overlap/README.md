# Six pure states and one certain exclusion

[Issue draft](ISSUE_BODY.md) for the Physics Commons New Problem track. Find the largest **squared** pairwise overlap that guarantees a single POVM can always eliminate one of six possible preparations. The unrestricted threshold $q_6$ remains open in the sources checked. The certified interval is **$2/5\le q_6\le4/9$**.

The peer-reviewed anchor is Johnston, Russo and Sikora, *Quantum* **9**, 1622 (4 February 2025), [DOI 10.22331/q-2025-02-04-1622](https://doi.org/10.22331/q-2025-02-04-1622). I matched the DOI, volume, article number and [arXiv:2311.17047](https://arxiv.org/abs/2311.17047) on the [publisher page](https://quantum-journal.org/papers/q-2025-02-04-1622/). The [published paper, §6, p. 17](https://quantum-journal.org/papers/q-2025-02-04-1622/pdf/#page=17) leaves sharpness of Corollary 5.4 unresolved for $n\ge5$.

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

Compare stdout with [verification_output.txt](verification_output.txt). The [verifier](verify_all.py) uses only Python integers and fractions, no network or workers. It checks polynomial identities and signs, rational primal and dual witnesses and 20 rejected mutations. The following reductions explain how the exact arithmetic certifies the bounds. The five-state and cyclic six-state calculations are supporting derivations for this proposal, without a priority claim.

## What the certificates prove

**Universal guarantee.** Theorem 5.1 guarantees exclusion if the largest square root of a Gram eigenvalue is at most the sum of the others. Write a violation as $\sqrt{\lambda_0}=d+\sum_{i>0}x_i$ with $d>0$ and $x_i=\sqrt{\lambda_i}$. For each $n=2,\ldots,6$ the verifier expands $2\sum_i\lambda_i^2-(\sum_i\lambda_i)^2$ and checks nonnegative coefficients and a positive $d^4$ term. Hence violation requires $\|G\|_F^2>n^2/2$. Bounding all $n(n-1)$ off-diagonal squares by $b_n=(n-2)/(2(n-1))$ precludes this.

**Cyclic orbits.** For nonnegative weights $w_r$ of sum $S>0$, take vectors with components $\sqrt{w_r/S}\exp(2\pi i rj/n)$. Their Gram eigenvalues are $nw_r/S$ up to permutation. Theorem 5.1 makes the square-root test exact for circulant Gram matrices. Every such Gram matrix has this Fourier form. At equality, signing the largest square root negatively in the Fourier square root gives a factor with zero diagonal, hence a feasible decomposition by rows.

**Two through five states.** The weights $(1,1)$ and $(4,1,1)$ handle $n=2,3$. For $n=4,5$ use $(1,t^2,(1-t)^2,0,\ldots)$ with

$$
t^2(1+(1-t)^2)=(6-n)(1-t)^2,\qquad 0<t<1.
$$

The difference of the two sides changes sign between 0 and 1. Put $A_k=\sum_r w_rw_{r+k}$ with cyclic indices. The code checks $2A_0=S^2$ and that the equation makes all $A_{k\ne0}$ equal. Fourier transformation then gives $(A_0-A_1)/S^2=b_n$ for every distinct pair. Increasing the dominant square root by any $h>0$ breaks the spectral test while overlaps vary continuously. Thus the exact thresholds are $0,1/4,1/3,3/8$. This independently recovers the published $n\le4$ cases and explains the choice of six.

**Six states with a circulant Gram matrix.** The family $(4+h,1,0,0,1,0)$ in the draft proves the upper bound as $h\downarrow0$. For the converse shift the largest weight to index 0, which preserves all overlap magnitudes. For a failing orbit write $x_i=\sqrt{w_i}$ and $x_0=z_0+\sum_{i=1}^5 x_i$ with $z_0>0$. Sort the remaining amplitudes in decreasing order $\pi$ and write $x_{\pi(j)}=\sum_{k=j}^5 z_k$ with nonnegative successive gaps. With $\omega=e^{2\pi i/6}$ define

$$
P_j=18\left|\sum_{r=0}^5 x_r^2\omega^{jr}\right|^2-8S^2,\qquad j=1,2,3.
$$

In every one of the 120 orders the verifier finds a polynomial among $P_1,P_2,P_3,P_1+P_2$ with all coefficients nonnegative and strictly positive coefficient of $z_0^4$. The first successful choices occur 36, 24, 48 and 12 times respectively. Therefore some squared overlap exceeds $4/9$. This proves the cyclic threshold and leaves arbitrary Gram matrices to be settled.

**Independent checks.** For constant real off-diagonal amplitude $g\in[0,1]$, the spectrum $1+(n-1)g,1-g,\ldots,1-g$ recovers Example 3.3's cutoff $(n-2)/(n-1)$. For six states the checker verifies the Gram decomposition at $g=4/5$ and a separator $5I-J$ at $g=9/10$ with trace pairing $-3$, where $J$ is all ones. For the complex orbit it verifies a zero-diagonal factor at $a=4$ and a separator with Fourier eigenvalues $(-1,9/4,27,27,9/4,27)$ at $a=5$. All six principal blocks pass exact Schur tests and the trace pairing is $-3/7$. Mutations alter bounds, Fourier data, cone coverage, effects and separators.

## Research log

All times are UTC on 1 January 2027. This is a summary of the AI-assisted work. No session export or public submission is included.

- **07:19–07:21** Retrieved the [official form](https://github.com/OpenRSI-Foundation/physics-commons/blob/792b1f151e12305acb4f2cac9840ccdaff01a12a/.github/ISSUE_TEMPLATE/submit-problem.yml) and catalog. Discarded a qutrit random-access candidate already covered by PC-91240.
- **07:22–07:26** Checked the published article, its 23 publisher-listed citation entries and later work. [Johnston et al., September 2026, pp. 2–4](https://arxiv.org/pdf/2609.17411#page=4) explicitly leave Eq. (4) open. At $(n,k)=(6,5)$ its square is $2/5$. [Diebra et al., Eq. (7)](https://arxiv.org/pdf/2503.02568#page=3) addresses finite group orbits. Three complete arXiv metadata searches returned 21, 88 and 55 records (121 distinct) using antidistinguishability, state exclusion, perfect exclusion, quantum state classification, factor width, k-incoherent and related variants. Late results included [stabilizer-restricted measurements](https://arxiv.org/abs/2611.21123), [extended contextuality](https://arxiv.org/abs/2612.44680) and [port-based teleportation](https://arxiv.org/abs/2612.48981). No resolution of the six-state pairwise threshold surfaced through December 2026.
- **07:24–07:31** Derived the orbit witnesses and checked the cone calculation independently by polarizing its quartics. Added negative controls and ran the offline verifier.

## Duplicate screen

- The [full public export](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) parsed completely (80,388,131 bytes, SHA-256 `ce97cd86ba8931f09a0b2e843ae6e0624c5e06e08418e5e63e5c4bd50c3dfb8e`). All 11,752 unique IDs matched the [site index](https://openrsi.foundation/openrsi-physics/data/commons/index.json) and [count](https://openrsi.foundation/openrsi-physics/data/commons/count.json). Also screened all 105 [task records](https://openrsi.foundation/openrsi-physics/data/tasks.json) and the [GitHub index](https://github.com/OpenRSI-Foundation/physics-commons/blob/792b1f151e12305acb4f2cac9840ccdaff01a12a/problems/index.json) (11,272 rows, verified Git blob, including 85 house problems).
- For [GitHub issues](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue), paginated by creation time from issue #17812 to #1 (178 overlapping batches, last batch 80). Deduplicating by number gave 17,603 records. Refreshed all 44 issues updated since 07:20, including new issues #17813–17814. At 07:33 the title/body screen covered **17,605 unique issues, 1,992 open and 15,613 closed**, matching independent GitHub REST counts with `incomplete_results=false`. Also ran targeted searches including comments.
- Screened DOI and suffix, arXiv IDs 2311.17047, 2609.17411 and 2503.02568, author surnames including Johnston, Russo, Sikora and Lovitz, and terms for antidistinguishability, state exclusion, pairwise overlaps, circulant Gram matrices, factor width and pure-state lists. The anchor arXiv ID occurs in [PC-7057](https://openrsi.foundation/openrsi-physics/#commons/PC-7057) on ontological distinctness. [PC-8811](https://openrsi.foundation/openrsi-physics/#commons/PC-8811) and PC-14206 concern epistemic models. [PC-90307](https://openrsi.foundation/openrsi-physics/#commons/PC-90307) asks for a many-copy error exponent for full-rank mixed states and cites both later IDs. The anchor DOI had zero catalog or issue-body hits. Its arXiv ID appears in [#452](https://github.com/OpenRSI-Foundation/physics-commons/issues/452) on PC-7057. [#2943](https://github.com/OpenRSI-Foundation/physics-commons/issues/2943) is PC-90307. [#1275](https://github.com/OpenRSI-Foundation/physics-commons/issues/1275) addresses classical simulation of a real qubit. **No duplicate or near-duplicate found.**

The license and credit boxes in the draft are reserved for the contributor's consent.

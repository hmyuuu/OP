# PC-15461 · A quantitative modulus for strict self-avoiding walks in three dimensions

**Partial Result** · 2026-12-30

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Physics Commons card](https://openrsi.foundation/openrsi-physics/commons/p/PC-015461/) · [Mathematical proof](proof.md) · [Exact finite checks](verify_all.py) · [Reference stdout](verification_output.txt)

## What is proved here

For the uniform strict cubic-lattice walk with the card's time parametrization, the proposed proof gives **tightness at $s_n=n/\log n$**. Every subsequential limit at this scale has a deterministic Lipschitz bound. At any asymptotically larger scale the walk converges to zero. **Nondegeneracy at $s_n$ is unknown.** The proof does not find a scale with a nonconstant limit, establish convergence to such a limit or identify its law.

The three results have different roles.

* **Uniform control of the path.** For $1/2<\gamma<\beta<1$, outside an event of probability at most $\exp(-n^\gamma)$, every pair of vertices separated by $h\ge n^\beta$ steps is at Euclidean distance at most $C_{\beta,\gamma}h/\log n$. This also gives tightness in every little Hölder space of order strictly between zero and one.
* **Bridge counts.** The critical weight of length-$n$ vertical bridges with speed at least $v$ is at most $\exp[-n\exp(-C/v)]$. Both the average through length $n$ and the individual critical bridge weight at length $n$ are $O((\log n)^{-2})$.
* **A random segment.** A uniformly located $h$-step window divided by $h/\log h$ is tight uniformly over the surrounding length $n\ge h$. When the length is sampled uniformly over dyadic powers in $[n^{r_0},n^{r_1}]$, $0<r_0<r_1<1$, every joint limit has a straight local segment. Conditional on the large-scale curve $Y$, the limiting root $U$ and the limit $\Lambda$ of $\log h/\log n$, its mean velocity is $\Lambda Y'(U)$. Zero velocity is allowed. This statement depends on randomizing the observation scale.

## Why this would advance the card

The [2026 hypercubic preprint, Corollary 1.3](https://arxiv.org/pdf/2610.40520) gives an iterated-logarithm saving. [Zenodo 25493146, Theorem 1 and Corollary 2](https://zenodo.org/records/25493146) gives an unspecified positive power of the logarithm and a bridge average of order at most $1/\log n$. The [related four-dimensional submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/3676) reports a logarithmic power of $\log 3/\log(9/2)$, about $0.7304$. Its [small-descent and coordinate-exchange arguments](https://github.com/hmyuuu/OP/blob/main/problems/PC-090001-4d-saw-subballistic-bound/proof.md) are used here. The stronger [square-lattice rate](https://arxiv.org/pdf/2612.12470v2) uses planarity.

The proposed improvement comes from opening large descents in **both diagonal projections on the same walk**. Each operation preserves the other projection exactly. This permits a direct comparison to bridges at nearly triple speed. The argument for the second logarithmic power uses a separate counting construction that cuts one auxiliary bridge to make both turns and controls the number of inverse joins. The proof details these constructions and the search over truncation lengths. Only the pointwise bridge bound uses the external [pattern and shell result, §3, equation (3.1)](https://arxiv.org/pdf/1305.1257v2#page=7). The claims are proposed mathematical results requiring expert review. Priority cannot be certified by a source search.

On 2026-12-30 the live card showed open status. Public [tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) searches for the exact identifiers PC-15461, PC-015461 and PC-0015461 returned no matching issues. The related four-dimensional submission was found by topic. No submission or comment was posted.

## How to review the proof

For the path bound, read §§1–2, 6–8. The only elementary tool from §3 used in this part is the centered maximal inequality. For the renewal improvement, add §§3–5 and 9. Section 10 proves the window assertions, including a bound on the frequency of bad segments when the surrounding walk is arbitrarily long.

The main points to audit are preservation of the second diagonal under unfolding, the two cases in the truncated-mean argument, and the way nearby candidate joins become global cuts in §5. All constants in the asymptotic statements are existential. No claim of practical finite-length accuracy is intended.

## Reproduction

Run from the directory containing the four files.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The verifier is single-threaded Python with standard-library integers and rational numbers. It reads no data files, makes no network requests, and takes no random samples. A successful comparison prints nothing. The final verifier line is `PASS finite checks only`.

The checks enumerate cubic walks through eight steps and projected atom words through length twelve. They exercise 35,680 selections of diagonal descents, including 992 with overlap, 24,210 mark decodings, 306,854 exchanges and 8,138 join inversions. Small constructed examples test multiple reconstructions of one output. They exercise local maps at small sizes and need not satisfy all large-scale probability hypotheses. Additional checks cover window identities, signs, shell ratios, parameter inequalities and eight deliberate mutations. Each mutation must fail its designated assertion. Finite checks cannot validate an asymptotic theorem or establish a continuum law.

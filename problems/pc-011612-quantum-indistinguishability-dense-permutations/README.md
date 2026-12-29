# PC-11612 · Quantum indistinguishability of dense permutations at bounded query depth

**Claim — Full Solution for the fixed-depth problem.**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

For any fixed number $d$ of parallel layers, the answer to the [Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011612/) is **yes**. For $T,d\ge1$ the acceptance gap is bounded by

$$
 \min\{1,\;40LdQ\, (32pQ^2)^d(1+10QL)^{d-1}(L\delta)^{1/4}\}.
$$

Here $M=2\sum_i N_i$, $L=1+\lceil\log_2 M\rceil$, $Q=dT$ and $p$ is the smallest power of two at least $\max(4,\lceil\log_2(MQ)\rceil)$. This is bounded by a polynomial in $T$ and the domain bit lengths times $\delta^{1/4}$ for fixed tuple length and depth. Even at depth three, the formula is below $2^{-64}$ for one domain of size $2^{1024}$, six calls and $\delta=2^{-1024}$. Constants are conservative. The degree grows with depth.

## Reading the proof

[proof.md](proof.md) gives a self-contained argument for arbitrary joint laws satisfying the card, with coherent forward and inverse evaluation.

1. Section 3 exposes matching edges according to conditional query probabilities under the dense law. At each stage a swap preserves the uniform law on completions of all recorded edges. The entropy bound applies to the whole stopped transcript.
2. Sections 4–5 bound high moments of the largest query amplitude under uniform completion. A backward-propagated vector controls the sum over transpositions involving either endpoint of a query.
3. Sections 6–7 compare the two laws. The auxiliary circuit disables addresses with large conditional uniform query weight. Comparing pre-query states bounds the resulting error using strictly earlier layers. This handles dependence between changed edges and adaptive query locations.
4. Section 8 proves a sharper one-layer estimate $4\sqrt T\,(\delta\ln(\max_i N_i)/2)^{1/4}$. Section 9 gives sources and scope.

The proof addresses each dense law individually. It makes no claim for unbounded depth. Public issue searches for PC-11612, PC-011612, PC-0011612 and “dense permutations” on 2026-12-30 located no competing solution in [physics-commons](https://github.com/OpenRSI-Foundation/physics-commons/issues). [Issue 11612](https://github.com/OpenRSI-Foundation/physics-commons/issues/11612) concerns a different problem. These searches do not establish priority.

## Reproduction

Use Python 3.10 or newer. Run the following commands in the directory containing the four files.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

[verify_all.py](verify_all.py) uses the standard library, a single thread and no network. The first command produces [verification_output.txt](verification_output.txt). The second exits silently with code zero on a byte match. A missed negative control, an unexpected failure reason or a failed positive check raises an error.

### What is checked

Each example has eight directed addresses. The verifier enumerates both orientations of every cylinder, every positive coupling path, and all uniform completions at stage boundaries. It checks the stopped likelihood ratio, both conditional laws, exchange bijections, the cumulative edit budget and weighted transposition incidence. It tests the variance inequality as a positive semidefinite quadratic form on the entire function space of each visited completion fiber.

The circuit has four phase queries in three layers, with two parallel calls in the first layer. The 64 basis labels coherently determine the query addresses. Each phase reads the low bit of the local partner label by XOR phase kickback. An eight-dimensional Walsh transform on the mode register mixes amplitudes after each layer. Integer numerators with a common normalization give exact squared norms. The reported diagonal advantage is the total variation of the final basis measurement distributions. Gradient, eighth moment, mask, hybrid and Hölder estimates use rational arithmetic and outward square-root bounds from integer square roots.

| Law | Parameter $\delta$ | Purpose |
|---|---:|---|
| Uniform on the eight permutations of four labels preserving or reversing parity classes | $1/2$ | One address has uniform mean $17/24$ and dense mean $1/8$. This triggers a mask. |
| Full-support weighted law on $S_4$ | $1/2$ | The tree exposes edges in both directions. |
| Correlated pair on $S_2\times S_2$ | $1/2$ | Equal component permutations receive three times the weight of unequal pairs. |
| Mixture by weights 129 on the first row's support and 128 elsewhere on $S_4$ | $1/128$ | The intermediate regime of (4) has nonzero diagonal advantage $2/1155$. |

The six negative controls test a false density parameter, independent coupling in place of maximal coupling, stale inverse answers, omitted changed endpoints, an underscaled transposition form and omitted masks. The verifier also checks scalar inequalities at 84 size pairs and the large-domain example using integers alone.

These checks are finite audits. The general result requires mathematical review of the proof.

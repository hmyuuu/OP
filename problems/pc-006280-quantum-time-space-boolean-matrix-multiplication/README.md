# Adaptive output and the time–space cost of Boolean matrix multiplication

**Partial Result · [PC-6280 (PC-006280)](https://openrsi.foundation/openrsi-physics/commons/p/PC-006280/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main result

A quantum algorithm that beats the card’s $9/4$ exponent by a fixed $\delta>0$ on arbitrary inputs must use **$\Omega(n^{1+4\delta})$ working bits and qubits** in the explicit-output model below. The result allows the algorithm to decide which entry to write next using information from the input. It also bounds the sum of available workspace widths over time by $\Omega(n^{13/4+3\delta})$ from below at that speed.

For a matching algorithmic result, count every witness triple by

$$
W=\sum_{i,a,j} A_{ia}B_{aj}.
$$

An output one with five witnesses contributes five. For a supplied bound $1\le w\le n^2$ and the promise $W\le w$, the following are tight up to logarithmic factors. The upper bounds assume at least a sufficiently large multiple of $\log^2(2n)$ workspace bits. The lower bounds hold for every $S\ge1$.

| Cost at peak space $S$ | Quantum | Classical with bounded error |
|---|---|---|
| Input probes | $n\sqrt w+n w^{3/4}/S^{1/4}$ | $n^2+n^2\sqrt{w/S}$ |
| Time with computation and output | $n^2+n w^{3/4}/S^{1/4}$ | $n^2+n^2\sqrt{w/S}$ |

For example, with $w=n^2$ and $S=\Theta(n^{4/3})$, the quantum algorithm takes $\widetilde O(n^{13/6})$ time. At that same space every randomized classical algorithm needs $\Omega(n^{7/3})$ time. Both matrices and the answer can each contain $\Theta(n^2)$ ones. For **arbitrary inputs** and $S=\Theta(n^{1-\varepsilon})$, $0<\varepsilon<1$, ordinary quantum search takes $\widetilde O(n^{5/2})$ time while the adaptive classical lower bound is $\Omega(n^{5/2+\varepsilon/2})$.

**What remains open.** The equal-space comparisons do not establish a speedup over classical algorithms with unrestricted memory. For the witness promise, classical computation takes $O(n^2+W)$ word operations with quadratic memory. On arbitrary inputs $W$ can reach $n^3$, and the adaptive quantum time lower bound falls to order $n^2$ at quadratic space. The original unrestricted question remains open.

## Model and proof guide

Inputs permit coherent indexed bit reads. Every output position must be explicitly finalized with a correct value, and the whole matrix must be correct with probability at least $2/3$. Finalized entries are write-only. Readable output buffers and all retained classical information count toward $S$. The proof does not cover a free, mutable, pre-zeroed output array with implicit zeros. The algorithms use coherent reads only for the given inputs.

* [Proof, Sections 1–2](proof.md) gives the theorem statements and constructs a distribution that works for every choice of reported coordinates at one memory scale. Two halves of the middle dimension exchange the roles of rows and columns. Each zero report excludes possible witnesses in both halves.
* Sections 3–4 use an operator norm bound for an entire adaptive measurement, then sum the expected number of correct zero reports across segments. The proof also treats time-varying workspace widths.
* Sections 5–6 give a search algorithm that enumerates productive middle indices in output rectangles. Overflow causes subdivision before any output is committed. The analysis charges duplicate witnesses, local computation, error reduction and all bit writes.
* Sections 7–8 compare related results and identify the model boundaries. No external conjecture or arithmetic matrix multiplication lower bound is used.

The earlier [matrix time–space tradeoffs](https://arxiv.org/pdf/2401.05321v3) give the unrestricted-input peak exponents for a fixed output schedule. The [selective direct product paper](https://arxiv.org/pdf/2609.26678v3) explains why a position-dependent embedding is difficult to apply when output order is adaptive. The proposed advances here are the adaptive extension, the dependence on $w$, and matching algorithms for that promise. Priority and the proof remain subject to expert review.

## Reproduction

Run in this directory with Python 3.10 or later. The verifier is single-threaded and uses only standard-library integers and exact rational arithmetic. It reads no data files and makes no network requests.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) produces [verification_output.txt](verification_output.txt). Compare the exact bytes with

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The checks include all 65,535 nonempty output patterns on a $4\times4$ grid, exact small quantum states with transcript-dependent reports, 520 search averages, 20,480 width profiles, and every matrix pair through dimension three with $W\le n^2$. Larger deterministic tests include concentrated witnesses and buffer overflows. All nine negative controls must be rejected for their intended reasons. The recursive tests use ideal detector answers. Separate tests check the quantum arithmetic. Finite checks do not certify the general proof.

## Public status check

On 2026-12-30 the [live problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006280/) matched the supplied statement and was marked open. Searches of [Physics Commons issues](https://github.com/OpenRSI-Foundation/physics-commons/issues) for `PC-6280`, `PC-06280`, `PC-006280` and the title phrase found no competing submission. The short identifier returned one unrelated issue tagged PC-90824. This was a read-only check. Nothing was submitted or posted.

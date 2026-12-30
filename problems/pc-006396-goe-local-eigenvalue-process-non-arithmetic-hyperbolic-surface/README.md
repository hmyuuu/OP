# PC-006396 · Partial Result

**How sparse can the distinct spectrum be without isometries?**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-006396/) · [Mathematical argument](proof.md) · [Verifier](verify_all.py) · [Recorded stdout](verification_output.txt)

## Fixed-surface conclusion

There are explicit closed non-arithmetic hyperbolic surfaces with trivial full isometry group for which the requested local GOE limit is impossible, even on a subsequence. The obstruction comes from repeated copies of the same spectral problem in a finite cover. A trivial group of isometries on the cover does not prevent these repetitions.

For the genus-235 surface specified in Sections 3 and 6, choose the center uniformly on $[R,2R]$ with the card's unfolding and count all points with multiplicity. Consider one interval of length $14/39$.

| Probability of at least one point | Bound |
|---|---:|
| Genus-235 example, limsup as $R\to\infty$ | $\le 154/1521$ |
| Unit-density Sine₁ | $\ge 350/1521$ |
| Guaranteed separation | $\ge 196/1521$ |

The event is a continuity set for the target law. The argument needs no assumption on convergence of moments.

**Open boundary.** The card asks whether at least one eligible surface has the Sine₁ limit. The examples exclude candidates and the general test gives a necessary condition. The question remains open for the class as a whole, including surfaces whose uniformizing group equals its full commensurator. There is no positive example or universal impossibility proof here.

## What the paper adds

* **Theorem A** gives a finite test once the commensurator coset action is known. Every pair of cosets must be swappable by a group element. A rational number computed from the real permutation representation bounds the density of distinct locations in any subsequential law.
* **Theorem B** produces families with no intermediate orbifold over their base, a uniform positive spectral gap and logarithmically growing systole. For each $\varepsilon>0$ one can choose a family where the hit probability of any fixed bounded interval is $O_I(n^{-1/2+\varepsilon})$ in covering degree $n$, uniformly above a fixed threshold for $R$.
* **Theorem C** realizes the square-root order of the representation bound on a separate explicit family of degrees $n=q(q-1)/6$, $q=3^k$. It also gives a sharp joint asymptotic when $R\to\infty$ and $R/n\to0$. This latter limit probes low physical energies.
* **Section 8** shows why the loss of distinct locations matters even at high physical energies. As degree and $R/n$ both grow, the mean local count tends to the interval length while the probability of any hit tends to zero. The variance diverges.

The square-root comparison concerns the bound derived from symmetry. Accidental coincidences could make the actual distinct spectrum still sparser. The splitting of spectra by representations is classical. Section 9 discusses prior work and the proposed novelty. Priority and the mathematical arguments require expert review.

## Reproduction

From this directory, run the following in a shell with Python 3.9 or later.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

The second command is silent on a byte match. The program uses the Python standard library, integers and exact fractions, one thread, no network and no input files. A failed positive check, an unexpectedly accepted mutation or a rejection for the wrong reason terminates with an error.

| Checked exactly | Coverage |
|---|---|
| Base geometry arithmetic | Six prime cuff labels, bounded powers, distinct pants labels and twist incompatibility |
| Concrete monodromy | All 702 affine elements, normalizer, core, all 117 cosets, character values, double cosets and reversal |
| Probability constants | Real character pairing, genus, interval length and rational separation |
| Low-energy algebra | All trace blocks through length $k$ for $k=3,4,5,6$ and exact positive-definiteness tests of the cyclic forms |
| Primitive-family algebra | Projective conjugations, joint eigenlines, transitivity, tangent bases, polynomial degree cutoffs and flag counts for four $(d,p)$ pairs |
| Negative controls | Eleven deliberately incorrect variants rejected for specific invariant violations |

The finite checks do not compute Laplace eigenvalues, certify the analytic estimates or prove theorems for unbounded parameters. The paper supplies those arguments with external inputs linked at their uses. The primitive-family construction depends in particular on integral surface group representations, expansion under reduction, finite linear group theory and character ratio bounds. The genus-235 exclusion is independent of those higher-rank results and of the joint-limit analysis.

## Public status check

On 2026-12-30 in Asia/Taipei, the live card matched the supplied statement and listed the problem as open. Searches of the [public tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) under PC-6396, PC-006396 and PC-0006396 and the problem title identified no competing submission. Search coverage can change. No submission was posted.


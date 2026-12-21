# Roadmap Target

| Roadmap field | Details |
|---|---|
| **Collection** | [Yang–Mills (PC-141)](https://openrsi.foundation/openrsi-physics/#yang-mills) |
| **Track** | Track E · The mass gap |
| **Block ID** | [YM-E8 · Periodic-time trace to spatial-ground-state correspondence](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E8/) |
| **Theory and regime** | Four-dimensional pure Wilson theory, compact simple $G$ of specified global form in a fixed faithful unitary representation. Same periodic spatial torus, mesh and coupling in both states. Weak coupling $b\to\infty$, including logarithmic growth in inverse mesh. |
| **[Exact roadmap prompt](https://openrsi.foundation/openrsi-physics/data/yangmills.json)** | For every $G$ on the YM-D15 family, at the same spatial torus, mesh and coupling for each $p_k$, compare normalized periodic-time traces with ground-state pairings on the same positive-time lattice words and their translated, reflected products, with the same time cuts, normalization and centering. Prove that the errors vanish for the complete generating test set in the ordered limit $\lim_{k\to\infty}\lim_{N\to\infty}$, or construct ground-state pairings with the same limits directly. |
| **Roadmap contribution criterion** | Mathematical proof or counterexample |
| **Partial scope** | Unconditional trace-to-ground comparison for polynomial words of $\sqrt b$-scaled local plaquette fluctuations. It includes translated and reflected products, and matching nonzero leading connected correlations at lattice separations growing up to $b^{1/500}$. A common shrinking physical scale gives all separated Wick moments of curvature and its differences. A separate inequality covers general insertions conditionally. |
| **What remains open** | Control for the complete YM-D15 renormalized generating tests at fixed physical distances, with their prescribed mixing and contact terms. The growing lattice distances proved here still shrink in physical units on the logarithmic trajectory. |

---

# Wilson plaquette fluctuations in the periodic and ground states

**Contributors** · Huai-Ming Yu and Qingyun Qian

[The proof](proof.md) compares two expectations on exactly the same spatial Wilson lattice. One closes Euclidean time after $m$ steps. The other uses the top eigenvector of the spatial transfer. We compare each to a Gaussian field whose covariance is the orthogonal projection onto lattice curls. A bound on the number of changed plaquettes at each time seam makes the error uniform in how many periods are joined.

## Results for review

| Item | Statement |
|---|---|
| Theorem 1, sections 1–6 | Set $L=\lfloor b^{1/28}\rfloor$. For a fixed number of bounded-size patches anywhere in a half-period, polynomial words of degree $d$ in transported $\sqrt b(U_p-I)$ have trace-to-ground error at most $C_d(\log L)^{(d+1)/2}/\sqrt L$. Patch separations can depend on the mesh. |
| Corollary 2, section 7 | With $X_p=b(1-\operatorname{Re}\operatorname{tr} U_p/h)$ in representation dimension $h$, two spatial $12$ faces at time separation $t\to\infty$ up to $b^{1/500}$ have connected covariance asymptotic to $\dim(G)/(2\pi^4 t^8)$ in both states. |
| Theorem 3, section 8 | On a single scale $s\to\infty$ with $\log s=o(\log b)$, separated smeared invariant Wick words of the curvature and its lattice differences have common Maxwell limits. The proof specifies the same Gaussian subtractions in both states. |
| Proposition 4, section 9 | At any coupling a sharp inequality controls general insertion errors by a periodic reflected covariance and the excited trace weight. It allows several distinct separations, with coefficients constrained by positivity of a polynomial. |

The first three statements are unconditional within the specified lattice regime. The sharp inequality is finite-regulator algebra. To conclude YM-E8 from it, one still needs bounds for the prescribed renormalized fields along the selected family. In particular, the scale $s$ in Theorem 3 has physical size $a_Ns\to0$ in the logarithmic regime. The proof claims no physical mass gap.

## Reproduction

Run from this folder with Python 3.10 or newer. [verify_all.py](verify_all.py) uses the standard library, integers and rational arithmetic. It runs on one thread and has no network dependency.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
export MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 -I -B -S verify_all.py
python3 -I -B -S verify_all.py | cmp - verification_output.txt
```

Each optimized invocation below must return status 1.

```sh
python3 -I -B -S -O verify_all.py
python3 -I -B -S -OO verify_all.py
```

[Expected output](verification_output.txt) records 19 rejected negative controls. A control passes only when the altered calculation fails at its designated check. Unrelated exceptions and surviving mutations stop the run.

- The geometric tests construct a boundary spanning tree, reduce its fundamental loops and enumerate crossing faces. Rational unit quaternions check the $SU(2)$ orientation and gauge conventions.
- Exact curl projections on two small four-tori test the rank comparison and the Fourier symbols in every orientation. The Wick tests independently expand subtractions and enumerate cross contractions.
- An auxiliary $\mathbb Z/2$ model compares direct tree-gauge counting with transfer integration and coupling dissemination. This finite example tests normalization. It does not model the weak-coupling Lie algebra limit.
- Rational transfer matrices test centering, reflection, the optimal constant and cancellation at multiple separations. A singular insertion exhibits a failure of a purity-only inference.

These finite checks do not certify the uniform analytic estimates or continuum statements. Expert review is needed. [The work log](log.md) records the selection, sources, attempts and checks.

## Relation to other work

The [collection data](https://openrsi.foundation/openrsi-physics/data/yangmills.json) describe a purity criterion and the insertion problem. The proof uses the periodic transfer construction of [Borgs and Seiler](https://doi.org/10.1007/BF01208780), lattice positivity as in [Osterwalder and Seiler](https://doi.org/10.1016/0003-4916(78)90039-8), and a free-box strategy motivated by [Chatterjee](https://arxiv.org/abs/1602.01222). [Fedotkin](https://doi.org/10.5281/zenodo.25166286) studies thermal traces using spatial separators. The direct comparison here uses no pressure estimate. The earlier PC-141 results [#693](https://github.com/OpenRSI-Foundation/physics-commons/issues/693) and [#1760](https://github.com/OpenRSI-Foundation/physics-commons/issues/1760) concern a conditional spectral criterion or strong-coupling bounds. Neither is an input.

STATUS: PARTIAL

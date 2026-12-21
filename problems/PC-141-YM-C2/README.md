# PC-141 · YM-C2 · Three-dimensional SU(2) Wilson rectangles

**Partial result for expert review.** The [proof](proof.md) gives an upper bound on the fundamental Wilson loop that gains a logarithm as the short side grows, up to a coupling-dependent cutoff. It also bounds the distance of the full loop distribution from Haar measure. The [requested area law](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C2/) remains open.

## Main estimate

Write $P=2(R+T)$ for the perimeter and $m=\min(R,T)$ for the shorter side. Use the Wilson weight $\exp(b\sum_p\operatorname{ReTr}U_p/2)$ counting each square once. For $W=\operatorname{ReTr}U_{\partial(R\times T)}/2$, the argument gives, with an absolute finite $C$ and $b\ge1$,
$$
 |\mu W|\le
 \exp\left[-\frac{P}{b}
 \left(\frac{3}{4\pi}\log\min(m,b^{1/4})-C\right)\right].
$$
This covers all rectangular sizes in every free-box subsequential limit on $\mathbb Z^3$. The constant $C$ is existential. The coefficient of the logarithm is a one-sided estimate. For the full loop law in total variation, the same upper bound holds with an extra factor 27 and possibly larger $C$.

* For $m\ge b^{1/4}$ the rate per unit perimeter is at least $3\log b/(16\pi b)-O(1/b)$. The full loop law approaches Haar when $b\to\infty$ in this range and $P\log b/b\to\infty$.
* For a numerical estimate at any $b>0$ and $m\ge6$, a separate 13-link construction gives $|\mu W|\le(1+123/(116b))^{-(R+T-12)}$. Equation (2) also covers smaller rectangles by a separate bound.
* At fixed $b$ the logarithm stops growing. The proof leaves open whether the static potential diverges with separation. An area law would require decay on the scale of $RT$.

## What to review

Sections 2–3 derive the slab inequalities by integration by parts on unit quaternions. Section 4 fills a lattice cube with arbitrary boundary links. Sections 5–6 use this construction to control plaquette deficits near a long side. Section 7 combines all four sides. Section 8 gives the full-distribution result using harmonics on the unit three-sphere.

The adaptive extension in section 4, the conditional energy iteration in section 5 and the treatment of conditional means in section 7 are especially important to review. The finite checks do not formally verify any uniform analytic estimate.

## Reproduction

Use Python 3.9 or later from this directory. No dependencies or network access are needed.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
export MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 -I -B -S verify_all.py
python3 -I -B -S verify_all.py | cmp - verification_output.txt
```

The [verifier](verify_all.py) uses integer and rational arithmetic, including rational enclosures for sampled logarithms. It checks quaternion identities, the 13-site test, corner separation, finite log profiles, subdivision and radial paths, Haar exponents, shell and tube counts, and harmonic identities. All 13 deliberate errors must be rejected at their intended checks. See [recorded output](verification_output.txt) and the [work log](log.md). These two invocations must each exit with status 1.

```sh
python3 -I -B -S -O verify_all.py
python3 -I -B -S -OO verify_all.py
```

## Sources and provenance

The [Zenodo catalogue](https://doi.org/10.5281/zenodo.25305117) and [roadmap](https://openrsi.foundation/openrsi-physics/data/yangmills.json) identify the problem. On 21 December 2026 the open and closed issue searches found no competing YM-C2 solution. This is a snapshot of public records.

The approach draws on [Durhuus and Fröhlich](https://doi.org/10.1007/BF01222514), [Simon and Yaffe](https://doi.org/10.1016/0370-2693%2882%2990815-2), [Cao, Nissim and Sheffield](https://arxiv.org/pdf/2509.04688) and [Chatterjee's central-circle comparison](https://doi.org/10.1515/ans-2023-0231). Section 9 lists the sources and explains the differences in scope. Codex (GPT-6) prepared the argument and checks. The native session is retained in place. No posting or independent review was performed here.

STATUS: PARTIAL

# PC-141 · YM-C5 · Low positive energies in the SU(3) Wilson model

**Partial result for expert review.** The [open block](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C5/) asks for a pure vacuum and a positive gap at each sufficiently large inverse coupling. Those questions remain unresolved. The [proof](proof.md) gives a necessary upper bound on any such gap, separately in both charge-conjugation sectors.

## What is claimed

Take four-dimensional even periodic hypercubes at unit spacing, with density proportional to $`\exp(b\sum_p\mathrm{ReTr}U_p)`$, counting each square once. Thus $\beta_W=3b$. For **every direct subsequential limit** at fixed $b\ge 2^{375}$, the spectral projection onto

```math
                    0 < H \le 2^{125}b^{-1/3}
```

has infinite rank in each charge sector. This removes the entire stationary space, including any vacuum degeneracy. The very large threshold is a sufficient analytic condition.

The explicit trials use staggered spatial squares and a common root. Their norm and middle-eigenvalue observables have opposite charge. A local link change gives conditional variance, while reflection positivity and a polynomial derivative estimate bound the cost of a time step. Equations (1)–(2) in the proof give the spectral and correlation conclusions. Section 6.1 gives simultaneous coverage of at least $31/32$ of the **coarse spatial** momentum torus for translations by $16R$, where $R=\lfloor b^{1/3}/2^{20}\rfloor$.

The result allows a vanishing gap at each fixed $b$. It supplies no pure-phase selection, fixed-plaquette conclusion, continuum limit, or physical mass scale. The evidence consists of a mathematical argument for review and finite checks. No independent expert review or formal verification is claimed.

## Reproduce the finite checks

Use Python 3.9 or newer from this workspace. The script uses only the standard library, integer arithmetic and exact fractions. It reads no data files and needs no network access.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
export MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 -I -B -S verify_all.py
```

[Recorded output](verification_output.txt) is the unedited standard output of that run. The program returns nonzero if any required check fails or a negative control unexpectedly succeeds. Each of the following separate commands must also exit with code 1.

```sh
python3 -I -B -S -O verify_all.py
python3 -I -B -S -OO verify_all.py
```

The script checks the scalar margins, tree and rectangle combinatorics, polynomial commutator coefficients, rational SU(3) examples, both eigenvalue tests, and two finite examples concerning stationary states and conditional residuals. Nine mutations test the checks themselves. The finite examples do not verify the infinite-volume arguments, all lattice sizes or spectral calculus. PC-141 is listed for expert review and has no official checker.

## Sources and provenance

* [Physics Commons catalogue](https://doi.org/10.5281/zenodo.25305117), [PC-141](https://openrsi.foundation/openrsi-physics/#commons/p/PC-141) and [live block data](https://openrsi.foundation/openrsi-physics/data/yangmills.json). GitHub searches on 2026-12-21 for `"YM-C5"` found two open challenges and no closed matches. Broader searches found no competing YM-C5 solution. This is a time-limited search.
* [Fredenhagen (1985)](https://link.springer.com/article/10.1007/BF01210746) already excludes zero transfer eigenvalues. [Faria da Veiga and O’Carroll](https://arxiv.org/pdf/2509.03513v2) discuss the charge sectors. The polynomial estimate adapts [Bo Chen, YM-C7, Supplement E, equation (E4)](https://github.com/bochencs/pc141-ym-c7-so3-perimeter-bound-slice-exponents/blob/2b1bc91438e31e8df2881c4996d8448f3a98eb3e/PROOF.md) to periodic SU(3). See [proof, section 8](proof.md#8-sources-and-relationship-to-earlier-work) for detailed comparisons.
* [Work log](log.md) records the searches, false starts, derivation and tests. Codex (GPT-6) prepared the argument and Python checks. The native conversation has been retained in place. No transcript was exported, and no material was posted online.

STATUS: PARTIAL

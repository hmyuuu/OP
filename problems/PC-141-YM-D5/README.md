## Roadmap Target

| Roadmap field | Details |
|---|---|
| **Collection** | [Yang–Mills (PC-141)](https://openrsi.foundation/openrsi-physics/#yang-mills) |
| **Track** | Track D · Continuum limit and identification |
| **Block ID** | [YM-D5 · 3D SU(2) mixed scalar and tensor moments](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D5/) |
| **Theory and regime** | Three-dimensional pure defining $SU(2)$ Wilson measure on periodic lattices. Includes the YM-D4 first-passage scales $a\to0$, $a\beta$ bounded above and away from zero, with physical sides bounded below. |
| **[Exact roadmap prompt](https://openrsi.foundation/openrsi-physics/data/yangmills.json)** | For the 3D pure $SU(2)$ lattice sequence of YM-D4, build the full symmetric stress tensor $T_{\mu\nu}$, with trace, operator-mixing and improvement terms, jointly with the scalar energy on common states, and prove the translation Ward identity with its contact terms. Show a nonzero spin-two two-point component at separated points: at timelike momentum the stress spectral tensor has nonzero weight on the transverse symmetric traceless polarizations. |
| **Roadmap contribution criterion** | Construct an additional renormalized operator and prove uniform mixed-moment estimates |
| **Partial scope** | Construct a local gauge-invariant insertion giving exact translation contacts for scalar plaquette words. Prove uniform mixed $L^{21/20}$ estimates in lattice normalization, an obstruction to an exact periodic divergence, a symmetric contact extension criterion and a conditional test for nonzero timelike spin two. |
| **What remains open** | Match the contact response in the continuum to one renormalized physical stress tensor, allowing finite-mesh corrections. Establish the required macroscopic bounds, mixing, and nonzero normalized Ward response on a common YM-D4 limit. |

---

# [PC-141] Solution: Exact scalar translation contacts and a spin-two test for the 3D Wilson theory (Yang–Mills Track D, Block YM-D5)

**Contributor** · Huai-Ming Yu

### Problem

PC-141 · [Yang–Mills](https://openrsi.foundation/openrsi-physics/#yang-mills) · Track D · Block YM-D5

[The proof](proof.md) constructs a local Wilson-lattice observable whose insertion gives the translation contact terms of scalar plaquette words. It also shows **why the same exact rule cannot be a periodic stress divergence on all finite-lattice probes**. The obstruction is detected by a bounded function of three adjacent plaquette energies. It leaves open the physical Ward identity on smooth tests after the cutoff is removed.

## Results and assumptions

| Result | Scope |
|---|---|
| Theorem 1, equations (3)–(5) | Exact integration by parts for every scalar plaquette polynomial on the periodic Wilson lattice. Uniform mixed $L^{21/20}$ estimates for separated local insertions and fixed-degree rescaled curvature factors. |
| Lemma 2, equation (8) | Uniform joint inverse moments of the smallest row singular value through every exponent below $58/27$. This justifies differentiating a local right inverse and removing its cutoff. |
| Equations (16)–(17) | Several exact disjoint contacts and an $O(\delta^2)$ local error for a bounded regularization. At macroscopic scales the smeared contact estimate assumes corresponding separated scalar bounds. |
| Theorem 3 | For a symmetric conserved separated stress moment with a finite power singularity, the translation force and torque are the exact conditions for a symmetric contact extension. The second-order conserved ambiguity has dimension six per point. |
| Theorem 4 | A nonzero shell translation response of two scalar insertions forces nonzero timelike spin-two stress weight under the stated common reconstruction, reflection and spectral hypotheses. |
| Proposition 5 | A uniform nonzero reading of the summed contact operator rules out an exact periodic divergence with this action on every scalar probe at finite spacing. |

### What to check in the proof

The six links incident to a vertex vary twelve face energies. A right inverse makes the variation of a chosen face independent of the other eleven to first order. The inverse is singular on exceptional configurations. Section 3 combines two estimates on the octahedron to control those configurations under the Wilson measure, including the dependence on the coupling.

Section 7 gives a compactly supported curl formula for the stress flux. A central lattice difference introduces an averaging term. Dropping that term changes the test result. In the continuum argument the dual curl changes sign under an improper rotation in addition to the signs of its indices. This matters in the reflected norm.

The local operator and its finite-mesh obstruction are proved for actual periodic Wilson measures. The argument does not construct a common continuum stress tensor or certify the hypotheses of the tentative [YM3 II manuscript](https://github.com/ethanwsussman/Yang--Mills-LLM-experiment/blob/3932084a9b82fc79466b4a2faad9ec032b637445/YM3/YM3_II.tex). The earlier [four-dimensional spin-two argument in #693](https://github.com/OpenRSI-Foundation/physics-commons/issues/693) motivates the trace-adjusted curl. The three-dimensional calculation here addresses detection of nonzero weight. It gives no mass threshold.

## Reproduction

Use Python 3.10 or later from this directory. [verify_all.py](verify_all.py) uses standard-library integer and rational arithmetic, runs single-threaded and needs neither network access nor data files.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
export MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 -I -B -S verify_all.py
python3 -I -B -S verify_all.py | cmp - verification_output.txt
```

Each command below must refuse optimization and exit with status 1.

```sh
python3 -I -B -S -O verify_all.py
python3 -I -B -S -OO verify_all.py
```

[Expected output](verification_output.txt) includes 16 negative controls. Each changed calculation must fail at its assigned check. The checker verifies the graph ranks, tree partitions, all 144 face responses at a rational $SU(2)$ star, the derivative of the inverse, contact signs, jet dimensions, curl correction, spectral polarization algebra and three-face chain rule. It does not validate the analytic uniform bounds or continuum hypotheses. The [work log](log.md) records the source and issue checks and the verification history.

STATUS: PARTIAL

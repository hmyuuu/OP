# PC-007506 · Six gaps in the Robinson triangle spectrum

**Partial Result** for [Interior of the spectrum of the Penrose Robinson-triangle Laplacian](https://openrsi.foundation/openrsi-physics/commons/p/PC-007506/).

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

The computer-assisted proof certifies **six distinct bounded gaps** of the infinite tile Laplacian. Each entry in the first two columns is a closed interval wholly inside one gap. For $\varphi=(1+\sqrt5)/2$, the third column gives the exact integrated density of states per triangle in the left gap. In the right gap take its complement to 1.

| Lower exclusion | Upper exclusion | Lower gap label |
|---|---|---|
| $[1.332,1.358]$ | $[4.642,4.668]$ | $(46-27\varphi)/10$ |
| $[1.663,1.708]$ | $[4.292,4.337]$ | $(6-2\varphi)/10$ |
| $[2.672,2.678]$ | $[3.322,3.328]$ | $(45-25\varphi)/10$ |

Thus the spectrum has at least seven connected components. Any interval in it has length **strictly below 1.332**. Its total Lebesgue measure is strictly below 5.846. All numbers in the table are exact. The maximal gap endpoints are unknown.

**Both questions on the card remain open.** The result leaves room for arbitrarily short spectral intervals. It does not decide whether one exists, or whether interior points would be dense in the spectrum. It settles the existence part of the related internal-gap question [§8, Question 8.8](https://arxiv.org/pdf/2209.01443#page=35) subject to review of the proof and certificate. Infinitely many gaps remain unproved.

## Why a finite calculation suffices here

The proof tracks the number of eigenvalues below each probe under a bounded perturbation. Successive Schur complements reduce a large patch to two triangle types, seven types of shared edges and eight types of interior vertices. The final vertex inequalities include transmission to opposite ends of shared edges. Rounding and compression errors are carried back to the original tile matrix. The energy allowance at every probe is strictly less than 0.002, uniformly in patch size, apart from a boundary term of vanishing relative rank.

For each pair of probes the frequency-weighted counts agree exactly in $\mathbb Q(\sqrt5)$. Monotonicity and the support of the limiting measure then exclude the whole intervening interval after the error margins. Different labels prove that the exclusions lie in separate gaps.

## Reproduction

Read [proof.md](proof.md) for the theorem, combinatorial table, analytic reduction, error bounds and finite certificate. Run [verify_all.py](verify_all.py) from the delivery directory with a current Python 3 interpreter. Only the standard library is needed. The program is single-threaded and uses integer and rational arithmetic with explicit error bounds. It reads no data files, accesses no network and has no random inputs.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

Compare against [verification_output.txt](verification_output.txt) without writing a temporary file.

```sh
set -o pipefail
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The recorded run exited successfully. A second run matched all 2,309 bytes. The verifier regenerates the local types, checks the substitution geometry and frequency equations, evaluates both vertex inequalities for every word at all six probes, checks the exact labels and remaining widths, and rejects ten deliberately corrupted inputs. It also compares packed and scalar elimination. The linked paper diagram identifies the intended model. The passage to the infinite operator and the mathematical interpretation of the arithmetic are proved in the manuscript and require human review.

## Prior work and scope of novelty

The [original paper](https://arxiv.org/abs/2209.01443) gives the substitution in Definition 2.4, compact modes at 2 and 4, numerical gap evidence in Figure 27 and the relevant questions in §8. [Computing Spectral Size](https://arxiv.org/abs/2407.20353) treats this graph as T1 and discusses boundary pollution and convergent approximations. The [local spectral tests](https://arxiv.org/abs/2608.03526) and [later quasicrystal computations](https://arxiv.org/abs/2612.19076) give further context. The proposed contribution here is an explicit infinite-volume exclusion with six exact labels via local inertia calculations. No periodic approximant hypothesis is used.

On 2026-12-30 in Taipei the live card was open. An all-state search of the [public tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) for PC-7506, PC-007506 and PC-0007506 found no submission addressing this card. The short ID returned one unrelated hit in [issue 12278](https://github.com/OpenRSI-Foundation/physics-commons/issues/12278). A title search also located the [correction to a withdrawn gap claim](https://github.com/OpenRSI-Foundation/physics-commons/issues/13933), credited for spectral reflection, and work on [edge regularity](https://github.com/OpenRSI-Foundation/physics-commons/issues/14031) and [edge asymptotics](https://github.com/OpenRSI-Foundation/physics-commons/issues/14200). I found no prior certificate for these six gaps and labels in the material checked. This search cannot establish priority exhaustively. No submission was posted.

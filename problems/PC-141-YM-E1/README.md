## Roadmap Target

| Roadmap field | Details |
|---|---|
| **Collection** | [Yang–Mills (PC-141)](https://openrsi.foundation/openrsi-physics/#yang-mills) |
| **Track** | Track E · The mass gap |
| **Block ID** | [YM-E1 · Physical-scale SU(2) spatial-transfer bound on the selected Wilson family](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E1/) |
| **Theory and regime** | Four-dimensional pure defining $SU(2)$ Wilson theory, periodic spatial tori, positive isotropic coupling. The finite-regulator inequality includes the weak-coupling sequence of YM-D15. All auxiliary boxes for one test use exactly the same coupling. |
| **[Exact roadmap prompt](https://openrsi.foundation/openrsi-physics/data/yangmills.json)** | For the faithful defining $SU(2)$ action of the YM-D15 family (or one with proved transfer equivalence), let $T_{N,p_k}$ be the positive vacuum-normalized one-step transfer on the selected spatial torus, with ground vector $\Omega_{N,p_k}$. Prove there are $\Delta>0$ and $k_0$ with $\Vert T_{N,p_k}\vert_{\Omega_{N,p_k}^\perp}\Vert \le e^{-\Delta a_N}$ for each $k\ge k_0$ and all $N\ge N_0(k)$; equivalently, up to a smaller $\Delta$, $\liminf_k\liminf_N m_{\rm lat}(N,p_k)/a_N>0$ with $m_{\rm lat}=-\log\Vert T_{N,p_k}\vert_{\Omega_{N,p_k}^\perp}\Vert $. |
| **Roadmap contribution criterion** | Uniform transfer estimate with cutoff-stable norms and overlap, or a rigorously justified block inequality |
| **Partial scope** | A proved block inequality bounds the full vacuum-complement gap on every larger rectangular torus using one thermal purity on one spatial torus. At time $n\ge300$ on spatial side $2n$, purity at least $19/20$ gives lattice gap at least $1/(128n)$. |
| **What remains open** | Prove a sufficient purity bound at bounded physical time along the selected, volume-dependent YM-D15 couplings, uniformly in the required order. No unconditional physical gap is claimed. |

---

# [PC-141] Solution: A single-torus purity bound for the SU(2) transfer gap on rectangular lattices (Yang–Mills Track E, Block YM-E1)

**Contributor** · Huai-Ming Yu

### Problem

PC-141 · [Yang–Mills](https://openrsi.foundation/openrsi-physics/#yang-mills) · Track E · [YM-E1](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E1/)

[The proof](proof.md) gives a finite block inequality for the full physical transfer spectrum. Its only measured input is the thermal purity $P=Z(2n,L^3)/Z(n,L^3)^2$ on a single spatial torus. Use the same defining Wilson coupling on every box. For $L\ge50$, $2\le n\le h=\lfloor2L/3\rfloor$ and $P>1/2$, the conclusion is

$$
 \inf_{\min_i L_i\ge L} m_{\rm lat}(L_1,L_2,L_3)
 \ge \left[\frac{1}{n}\log\frac{1+\sqrt{2P-1}}{1-\sqrt{2P-1}}
                -\frac{\log125}{h}\right]_+ .
$$

The infimum includes arbitrary integer aspect ratios and odd sides. Here the subscript $+$ means the maximum with zero. This result does not assume that the transfer gap is monotone in a transverse length.

## What the test gives

| Measurement | Certified conclusion |
|---|---|
| $L=2n$, $n\ge300$, $P\ge0.95$ | $n\,m_{\rm lat}\ge1/128$ on all target sides at least $2n$ |
| $L=2n$, $n\ge25$ divisible by three, $P\ge0.95$ | $n\,m_{\rm lat}\ge1/64$ on the same targets |
| $L=2n$, $n\ge25$, $P\ge0.97$ | $n\,m_{\rm lat}\ge9/20$ on the same targets |
| $L\ge16n$, $P\ge9/16$ | $n\,m_{\rm lat}\ge1/4$ on all target sides at least $L$ |

For the first three rows the same thresholds on the total two-cube ratio $Z(2n,(2n)^3)/Z(n,n^3)^{16}$ give the corresponding bounds down to target sides $n$. Section 5 proves the extra initialization needed for this extension.

**Remaining physical input.** For example, if the first row holds at each selected coupling for all sufficiently fine meshes at each sufficiently large physical volume, with $n a_N\le\tau_*$ uniformly and the target sides long enough, then YM-E1 follows with $\Delta=1/(128\tau_*)$. We do not establish the purity premise. In particular the degree-102 example in Section 8 certifies the Taylor truncation allowance only. No large Wilson partition ratio has been computed.

## How to review the argument

- Sections 2–3 derive the four transfer representations, purity inversion and the small branch of the scalar inequality.
- Section 4 proves the enlargement step. The first transverse change cancels a term in the initial free-energy drop. The proof bounds the remaining costs and freezes sides individually when they reach their target. The trace estimate keeps all excited-state multiplicities.
- Sections 5–6 give the rational constants and the ordered cutoff implication. Section 7 constructs two abstract transfer examples to test the coefficient of the measured rate and the half-purity threshold. Neither example is a Wilson counterexample.

The [Grover purity method](https://arxiv.org/abs/2611.07400), [rStation paper 4](https://rstation.ai/problems/yang_mills/papers/4), [Ursachi's one-cube note](https://doi.org/10.5281/zenodo.25410008) and the [pinned argument in #4310](https://github.com/DTitovAI/physics-commons-research/blob/9b6833b6157cc574dbaa336f55b83e4fbd0a0000/pc-141-ym-r11/proof.md) are relevant prior work. The last reference also supplies the shifted Taylor approach used for the optional integral test. Ursachi already considers two periods on one spatial cube. The specific claims for review here are the additive loss for arbitrary rectangular targets, its proof by finite dilations, the constants, the mixed-side extension and the limitations established by the examples.

## Reproduction

From this directory run Python 3.10 or later. [verify_all.py](verify_all.py) is a standalone standard-library program using integer and rational arithmetic. It needs no network or external files.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
export MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 -I -B -S verify_all.py
python3 -I -B -S verify_all.py | cmp - verification_output.txt
```

Both optimized commands below must refuse to run and exit with status 1.

```sh
python3 -I -B -S -O verify_all.py
python3 -I -B -S -OO verify_all.py
```

[Expected output](verification_output.txt) includes 17 negative controls. The checker requires each alteration to fail at the designated check. It tests the three rational margins, log enclosures, 6,561 target triples, 836 spectral comparisons, 48 directional trace identities, positive matrix realizations, polynomial tail bounds and quaternion moments. Intervals labeled “lower certificate” enclose an exact rational lower bound, not a measured physical quantity.

The finite tests do not constitute a formal proof of the uniform theorem. Expert review of the [analytic proof](proof.md) is needed. [The work log](log.md) records the selection and verification history.

STATUS: PARTIAL

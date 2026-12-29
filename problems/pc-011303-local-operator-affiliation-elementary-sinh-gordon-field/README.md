# PC-11303 · Local operator affiliation for the elementary sinh–Gordon field

**Full Solution claim for expert review**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

For every mass $\mu>0$, coupling $0<B<2$ and compact Gevrey smearing of finite order $\sigma>1$ supported in a double cone $O$, the crossed elementary field defines a closable operator on the bounded-energy domain in the scalar scattering representation. The proof shows that the closure is affiliated with the intersection of the wedge algebras containing $O$.

The key estimate is [equation (1) in the proof](proof.md#1-statement-and-strategy). With either side of the kernel fixed at $n$ particles, its one-sided energy-weighted operator norm is bounded by

$$
 C_n \exp\big[-c_n m^2/\log^3(m+2)\big]
$$

as the other particle number $m$ grows. The constants can depend on $n$. This makes every output on a weighted finite-particle core an entire vector for each complementary wedge field. Exponentiating those fields on the graph gives the required domain invariance.

The claim uses the explicit bootstrap field and the wedge net specified in [proof.md](proof.md). It leaves open essential self-adjointness, unrestricted Schwartz smearing and identification with other constructions of the model.

## Review guide

| Proof sections | Point to check |
| --- | --- |
| 2–3 | The $d\theta$ normalization, kinematic residue, crossing prescription and hypotheses of the published locality theorem |
| 4 | Two color classes isolate the poles. Expansion along the smaller block retains the complete interaction among at least $m-n$ large-block particles when $m\ge n$. |
| 5–6 | A positive Fourier truncation bounds this remaining product. The disjoint pole factors are handled as singular integral operators on $L^2$. |
| 7–8 | The bounded-energy and weighted domains give the same closure. Graph invariance under both complementary wedge groups puts the polar data in the local algebra. |
| 9 | Primary sources and the relation to the public multipoint convergence argument |

## Reproduction

Run in the directory containing the four files, using Python 3.10 or newer.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) uses only the Python standard library, runs in one thread, and needs no network or data files. Its complete expected stdout is [verification_output.txt](verification_output.txt). For a byte comparison in a shell with `cmp`, run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The finite checks include the following.

* Residues are compared as exact polynomials in $i\sin(\pi B/2)$ at rational exponential rapidities for every pair of slots through seven legs. The checks include spectator and intervening exchange factors.
* The two-color Pfaffian expansion is compared with the direct product for all splits and bit assignments through nine legs. Individual terms are checked for disjoint crossings and the count of retained indices.
* Rational intervals for $\pi$ from the alternating arctangent series and Machin's identity, plus positive Taylor series with geometric tail bounds, check the Fourier formulas at 20 coupling-frequency pairs. The script also checks the quadratic decomposition with rational probe kernels, mixed differences including coincidences, and squared factorial bounds.
* Twelve deliberate mutations must each be rejected. An unexpected acceptance or a failed positive check stops execution with an error.

The verifier audits identities and constants in the argument. The uniform estimates over all particle numbers, the distributional boundary limits and the operator-domain implications require review of the written proof.

## Public status and related work

On 2026-12-30 (Asia/Taipei), the [live Physics Commons card](https://openrsi.foundation/openrsi-physics/commons/p/PC-011303/) displayed **open** with expert review. Searches of public issue titles, bodies and comments in [the problem repository](https://github.com/OpenRSI-Foundation/physics-commons/issues) returned no matches for [PC-11303](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-11303%22), [PC-011303](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-011303%22) or [PC-0011303](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0011303%22). These checks cannot exclude unpublished or unindexed work.

A subject search located [issue 7074 for PC-4055](https://github.com/OpenRSI-Foundation/physics-commons/issues/7074), which treats multipoint series. Section 9 of the proof credits its related Fourier argument and explains the additional real-boundary operator problem addressed here.

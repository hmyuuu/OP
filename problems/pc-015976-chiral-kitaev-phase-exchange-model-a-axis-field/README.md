# PC-15976 · Flux redistribution in α-RuCl₃ exchange models

**Partial Result** for [Physics Commons PC-015976](https://openrsi.foundation/openrsi-physics/commons/p/PC-015976/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What the comparison establishes

A hexagon flux is a six-spin observable with outcomes $+1$ and $-1$. A flux pattern specifies those outcomes on every hexagon and still leaves an entire space of matter states. I show that, for the exchange sets below, a continuation from the weak-field Kitaev model would have to redistribute weight across extensively different microscopic flux patterns. Even a different spin rotation at every site cannot remove this requirement.

The [proof](proof.md) gives four quantitative results on periodic honeycomb layers. Write $F$ for the total number of hexagons.

1. **Zero-field sector cost.** In the pure model a configuration with $m$ negative faces costs at least $m|K|/640$ above the relaxed matter minimum. The proof includes the correction for physical parity. A boundary Green function estimate makes the reflection gain proportional to the number of defective faces cut by a mirror.
2. **Weak a-axis response.** In the pure model with the Zeeman term, the mean ground-state fraction of negative faces scales quadratically in $h_0/|K_0|$ at small fields. Equation (13a) gives uniform two-sided bounds. For $0<h_0/|K_0|\le2\cdot10^{-6}$ there is exponentially little low-energy weight above $F/6000$ negative faces.
3. **Exchange models.** For three published exchange sets and their convex hull, any state with at most $1/2000$ mean fractional disagreement with any one pattern in any local spin frames costs at least **0.025 meV per spin** above the ground energy. Low-energy weight within $F/4000$ flips of any pattern is exponentially small. The bound allows an a-axis Zeeman energy from 0 to 2 meV and bilinear interlayer coupling with incident matrix norms summing to at most 2 meV per spin.
4. **Implication for a path.** Equation (14) bounds the operator norm of the overlap between the two low-energy spaces. It also constrains approximations with at most $\lfloor F/48000\rfloor$ one- or two-spin factors per term, even with arbitrary intervening flux-preserving maps. Equation (15) lower-bounds the integrated mixing of plaquette observables under continuous unitary transport.

The inputs are [the representative star point, Eq. (12)](https://arxiv.org/html/2502.08698v1), [the −25 meV fit](https://arxiv.org/abs/2106.04557) and [the −5 meV field model, Eq. (1) and following text](https://arxiv.org/pdf/1707.08144). Section 1 specifies conventions and finite-size hypotheses. The exchange bound uses rectangular tori with $4LM$ spins per layer, $L\ge10$ and $M\ge20$. The weak-end comparison takes $L,M\ge1000$. The exponential statements are large-volume bounds. Their small exponents limit use on small clusters.

## What remains open

These bounds rule out staying close to a fixed microscopic flux sector or a subexponential list of sectors in one frame. They allow extensive entangling changes to how physical quasiparticles are represented by spins. Such changes are compatible with a gapped path. A measured bare flux defect need not be a physical anyon in a dressed phase.

The proof does not identify a chiral intermediate phase, certify its chirality or a nonclosing many-body gap, or establish a single model with the required measured observables, zero-field order and high-field phase. The existence and stability mechanism asked for by the card remain open.

## Reproduce

Run in this directory with Python 3.9 or later.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

[verify_all.py](verify_all.py) uses standard-library integer and rational arithmetic, a single process and thread, no files as input, and no network. [verification_output.txt](verification_output.txt) is the first command's stdout. The comparison command is silent on equality. Ten deliberate mutations must be rejected for their expected reasons. They cover lattice bandwidth, the integral threshold, interpolation, the matter bound, exchange mixing, trial coherence, density, weak field, quadratic response and spectral filtering.

The verifier checks finite arithmetic and independent examples of the geometry and matrix identities. The dimension-independent arguments in [proof.md](proof.md) require expert review.

## Public record

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-015976/) displayed open status on 2026-12-30 in Taipei. Read-only searches in the public tracker across titles, bodies and comments returned no match for [PC-15976](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-15976%22+in%3Atitle%2Cbody%2Ccomments), [PC-015976](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-015976%22+in%3Atitle%2Cbody%2Ccomments) or [PC-0015976](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0015976%22+in%3Atitle%2Cbody%2Ccomments). This is a dated search, with no guarantee of priority. Nothing was submitted or posted.

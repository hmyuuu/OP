# PC-15802 · Bounds on static string tension in the odd diamond-lattice rotor

**Partial Result** for [Physics Commons PC-015802](https://openrsi.foundation/openrsi-physics/commons/p/PC-015802/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is proved

Consider the **unprojected** half-integer rotor with opposite unit charges. Let $V$ be any pointwise subsequential limit of charged minus neutral ground energies on periodic primitive cubic boxes, minimizing over windings in each sector. Take volume to infinity first at fixed endpoints and fixed $U,K$. Then let $\sigma^+$ be the limsup of the positive part of $V$ divided by graph distance as the endpoints separate in arbitrary directions.

[The proof](proof.md) bounds this slope at both ends of the coupling range and strictly improves the bare path estimate at every positive finite ratio. Write $u=U/K$.

| Regime | Upper bound on $\sigma^+$ | Proof |
| --- | --- | --- |
| Weak coupling, $u\downarrow0$ | $O((U^2/K)(1+\lvert\log u\rvert))$ | Section 3 |
| Every $u>0$ | $(1-5m_{\ast}(u)^2/8)U$ with $m_{\ast}(u)\ge1/24$ defined in equation (1) | Section 2 |
| Example at $u=1$ | $(1-45/10658)U$ | Section 2 |
| Strong coupling, $u\uparrow\infty$ | $O(K)$ with explicit constant $2^{12297}$ | Sections 4–6 |

The main new argument uses a short imaginary-time interval. Unchanged links carry a directed half unit or more of flux. Translating a whole history along a path takes it to the other charge sector. The comparison pays for selecting a path after sampling. A cut estimate then controls the large-distance rate, even when translation-invariant components can have nonzero polarization. The large strong-coupling constant makes this a scaling result. In particular $\sigma^+/U$ tends to zero at **both** ends. No fixed-size projection or exchange of limits is needed.

There are two complementary finite-size results. Section 7 bounds the absolute energy difference by a constant times $KL$ for sufficiently large $u$ on a torus of side $L$. Section 8 gives a neutral level splitting at most $4\pi^2 K L_3/(L_1L_2)$ for even, even, odd primitive lengths at every coupling.

## What remains open

The estimates allow strictly positive tension at any fixed ratio. The neutral low level could be due to near-degenerate vacua. Neither a photon nor a Coulomb law follows. Existence and uniqueness of the thermodynamic potential are also left open. A full answer still needs to establish a Coulomb phase at every positive finite ratio or exhibit an intermediate regime of linear confinement.

## Reproduction

Run in this directory with Python 3 and the standard library.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

For byte comparison against [verification_output.txt](verification_output.txt) use

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

[The verifier](verify_all.py) uses integer and rational arithmetic, one thread, no data files and no network. It checks lattice incidences, a curl polynomial, shortest-path estimates, packing, trial series, flux spreading, history translation, stationary and cut identities, probability constants and the twist. All 13 negative controls must fail at their designated checks. A successful run certifies these finite checks. The analytic estimates and limiting arguments require mathematical review. External inputs are identified in section 9 of the proof.

## Public status and scope of the novelty check

On 2026-12-30 Taipei time the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-015802/) matched the supplied statement and was marked open. Public [tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) searches covering title, body and comments for PC-15802, PC-015802 and PC-0015802 found no competing submission for this problem. The padded search returned [an unrelated issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/8595).

The [review posing the question](https://arxiv.org/abs/1311.1817) and the [projected ring-model study](https://arxiv.org/abs/1105.4196) do not supply the estimates above. The neutral twist is related to the [higher-form translation obstruction](https://arxiv.org/abs/1805.05367). The proposed contribution is the quantitative charge-sector comparison and bounds for the full rotor. The literature and tracker search cannot certify priority. No submission or comment was posted.

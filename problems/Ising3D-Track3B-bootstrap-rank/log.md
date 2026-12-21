# Work log for block 7

Contributors are Huai-Ming Yu and Qingyun Qian.

## Scope and checks

- The session began under the [OpenRSI instructions](https://openrsi.foundation/openrsi-physics/join.txt). The current task permits a distinct remaining row. The [collection](https://openrsi.foundation/openrsi-physics/ising-3d/) lists “Properties assumed by the bootstrap” as open in Track 3B, with expert review and no individual PC number. It is separate from the directional-couplings question PC-627. The visible Track 3A rows are foundations already marked proved.
- Read-only searches in [Physics Commons](https://github.com/OpenRSI-Foundation/physics-commons/issues) on 2026-12-21 UTC covered open Ising issues, closed “3D Ising” issues, and all states for the row title and “relevant scalar” / “relevant scalars”. No competing solution to this row was identified. Search coverage is a snapshot. The PC-10886 OPE-coefficient issue and the distinct PC-627 and interface issues do not address this multiplicity question.
- The public page contains benchmark numbers. None was transcribed into the calculation or used to choose any parameter. No fit, numerical prediction, comparison, or registration was undertaken. No outbound posting or repository change was made. Work is confined to this block. The native conversation is left in place. This log records milestones only.

## Derivation

- Read the three-dimensional current mixing statement in [Panis, Theorem 2.5](https://arxiv.org/abs/2406.15243) and the critical continuity result of [Aizenman, Duminil-Copin and Sidoravicius](https://doi.org/10.1007/s00220-014-2093-y). A local toggle on edge parities reduces odd products to one current with distant sources.
- For even products the switching identity requires a disconnection test. Local mixing alone does not give a product formula for that event. The proof keeps a common exterior probability, identifies which parts of a connection can be read locally and only then invokes mixing.
- A failed shortcut would bound a residual pair of currents on different edge sets as though they had identical domains. An intermediate idea that disjoint source paths force all tested edges to be empty in the other current was incorrect. Closed loops can occupy them. The final argument sums single-color trail prefixes, uses the remaining odd source moment on the reduced graph, and applies the two-current arm bound on a common graph only.
- The method was extended from pairs to arbitrary fixed even local products by counting components with odd local source counts and weighting each choice of marked pair. The normalization by the number of such components matters.
- Recent proposed constructions of a critical field and thermal-exponent arguments were considered for context, including the [thermal preprint](https://doi.org/10.5281/zenodo.25316854). No claim from those constructions is used here. No priority claim is made.

- The exterior reduction needs a separate estimate for a component with even parity in both colors meeting both sides. An explicit finite grouping in the verifier defeats the formula if this case is allowed. The manuscript sums over the component of a fixed port and bounds the remaining two source moments before toggling the inside sources.
- A bounded change of occupied edge states reduces any surviving even contribution to nearest-neighbor bond probes. The argument stops the first path one step before entering the second component. A negative control deliberately takes that last step.
- Final issue searches across both states for the exact row title and for “3D Ising” paired with “multiplicity”, “rank one” and “relevant” found no competing solution. The last query returned a separate five-flavor problem.

## Verification record

- Ran the standard-library verifier from this directory with OMP_NUM_THREADS, OPENBLAS_NUM_THREADS and RAYON_NUM_THREADS all set to 1 and Python flags `-I -B -S`. The calculation is serial. Integer weights and rational arithmetic are exact.
- The four-site switching and support checks, 49 marked covariances on a cubic cell with two edges deleted, 128 ladder graphs, 212 exploration histories, 15,696 contracted groupings, 1,024 local parity switches, 68 component-removal checks and 104,648 bond reductions passed. All eight deliberately false claims failed the checking predicate. See [the captured output](verification_output.txt).
- A fresh replay matched the captured output byte for byte. Both `-O` and `-OO` exited 1 with the expected refusal. The finite tests validate ingredients of the proof only.
- The resulting bounds leave open the smaller energy scale, all possible additional relevant dimensions, and continuum unitarity. No solution has been posted.

STATUS: PARTIAL

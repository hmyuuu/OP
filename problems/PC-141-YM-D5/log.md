# [PC-141] Work log for lattice Ward contacts and spin-two detection (Yang–Mills Track D, Block YM-D5)

**Contributor** · Huai-Ming Yu

### Problem

PC-141 · Yang–Mills Track D · Block YM-D5

## 2026-12-21 16:20:52 UTC

Refreshed the [collection data](https://openrsi.foundation/openrsi-physics/data/yangmills.json) by compressed read-only HTTPS after the browser failed and the first direct attempt timed out. Data dated 19 December 2026. Selected YM-D5. The title search for PC-141 found 27 open and 3 closed matches including an incidental title hit. Both states separately returned zero for "YM-D5", "YM3" with "stress", and "translation Ward" with "SU(2)". "spin-two" with "Yang-Mills" led to the earlier four-dimensional [criterion in #693](https://github.com/OpenRSI-Foundation/physics-commons/issues/693) and [review #2714](https://github.com/OpenRSI-Foundation/physics-commons/issues/2714). No competing D5 solution identified. Reviewed the [pinned continuum argument](https://github.com/JHollenb/physics-commons-results/blob/1ea97df7f0575841cb8b8a5344927349856627cc/PC-141/continuum-criterion.md). Its spin filter and first moment motivate the three-dimensional calculation. The native session remains in place.

Approach. Work on the lattice with the stress and two scalar insertions. Use finite differences for the dual curl, then look at what prevents a symmetric distributional Ward extension across a collision. The order-zero force and skew first moment are the natural obstructions. In three dimensions an orthogonal symmetry fixing two scalar points precludes an axial torque. A simple shell flux alone would not determine higher contact terms. Investigate the exact amount of remaining freedom.

## 2026-12-21 16:26:15 UTC

The repository-wide source index timed out. The narrower public YM3 index identified the LaTeX sources. A first download of YM3 II returned partial text. Range requests for the introduction and Theorem statements supplied the needed definitions in [the pinned source](https://github.com/ethanwsussman/Yang--Mills-LLM-experiment/blob/3932084a9b82fc79466b4a2faad9ec032b637445/YM3/YM3_II.tex). Lines 145–159, 203, 213 and 241–257 use plaquette midpoints, Wilson weight exp(−β sum a_p), scalar normalization 1/a and bounded first-passage aβ. Lines 403–423 state a separated conservation result. I have not verified the tentative manuscript.

A one-link attempt to generate a derivative of one plaquette also changes three other faces. A sparse grid would dodge this but discard the specified test. Instead use all six rays from a vertex. Their twelve face gradients give a random incidence matrix for the octahedron. Each row is an imaginary quaternion times one edge incidence. A least singular value bound is needed for the divergence. A maximum-tree estimate alone loses integrability when all twelve coefficients are comparable. Two disjoint spanning trees and the L^p density for p just below two fix exactly that case. The two exponents meet at 29/14. This gives an exact operator on all plaquettes and a uniform integrability margin above L^1.

Independently, a shifted linear weight in the curl identity cancels the otherwise spurious lattice displacement. For contact extension use a quadratic displacement with prescribed symmetric-gradient jet. A torque condition is necessary. Plan to separate the exact lattice score, which supplies a Ward right side, from identification with the stress divergence.

## 2026-12-21 16:33:59 UTC

Refined the rank calculation. For the first ten edges every omitted pair permits a split into two spanning trees. Young's inequality with p=27/14 for the two densities gives 13/9 per edge. A single greedy tree gives 5/2 from a boundary cap. Taking powers 1/3 and 2/3 respectively gives saving 58/27 even after the directional net, improving the preliminary exponent estimate. The singular cutoff can now be removed in L^1, with product inverse moments through 17/8. A crude single-tree estimate at a dense net would have saved only 3/2. Wilson exponential moments follow by three trace replications, a forest upper bound and a tree lower bound. Splitting into a logarithmic-radius ball and its complement eliminates the temperature loss in the conditional density.

The first large text write encountered an interpolation error before creating the document. Reissued in smaller pieces and checked the result. Drafted the contact extension and spin implication in sections 6–7. Replaced an initial forward-shift version by a central difference and retained its averaging correction. A local curl potential permits working on a shell. The reflected Cauchy–Schwarz step uses an off-line point and a separating plane, with the pseudotensor reflection sign. Compared [Brunetti–Fredenhagen](https://arxiv.org/abs/math-ph/9903028) on extension and [Karateev](https://arxiv.org/abs/2012.08538) on spectral structure. The source hypotheses remain separate from Theorem 1.

## 2026-12-21 16:37:50 UTC

The exact graph census returned ranks 1,2,2,3,3,4,4,4,5,5,5,5. Every ten-edge choice splits into two trees. Of 66 omitted pairs, 36 have 28 unordered splits, 24 have 34 and six have 36. All 144 entries of the SU(2) directional response agreed with the identity matrix. Homogeneous stress jets of orders 0,1,2 gave divergence ranks 6,18,30. The compact shell example gave (251,805,−697)/26. The preliminary checker rejected 14 mutations.

A further test of the physical interpretation changed the scope. An exact periodic divergence sums to zero. To test the scalar rule I chose three parallel faces, a cutoff around zero energy on the central one, and an odd bounded function of the difference of the two neighbors. Comparing conditional Haar volumes gives a negative first term of order at least sqrt(delta), while the competing term is bounded by a constant times delta^(3/4). Section 8 gives a uniform obstruction at finite spacing for this particular contact rule. This does not test fixed separated continuum smearings. Added 243 rational checks of the three-face derivative and two more targeted mutations. The coefficient 9/146 is attained at d=3/8 in the relevant event factor.

Final checks of "YM-D5" and "plaquette" with "stress tensor" gave zero hits in each state. The broader "Yang-Mills" with "Ward" query returned four open and two closed hits, including unrelated results, roadmap discussions and the previously reviewed four-dimensional criterion. No competing D5 solution was found. Concurrent private work cannot be ruled out. Nothing posted externally.

Reproduction used OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 in block8.

```sh
python3 -I -B -S verify_all.py > verification_output.txt
python3 -I -B -S verify_all.py | cmp - verification_output.txt
python3 -I -B -S -O verify_all.py
python3 -I -B -S -OO verify_all.py
```

Both normal commands exited 0 with byte-identical replay. Both optimized commands exited 1 with explicit refusal. All 16 altered calculations were rejected at the intended checks. The document audit flagged a multiline inline formula, which was joined onto one line. Confirmed five regular files, identical Roadmap Target tables with source prompt and criterion, contributor, title, problem label, local links and equation tags 1–29. All earlier deliverables remain untouched. The native session was retained. The continuum stress construction and its physical normalization remain open.

STATUS: PARTIAL


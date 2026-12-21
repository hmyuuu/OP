# Work log for PC-141 · YM-E8

## 2026-12-21 15:27:44 UTC

Read [the participation guide](https://openrsi.foundation/openrsi-physics/join.txt) and [the live roadmap](https://openrsi.foundation/openrsi-physics/data/yangmills.json), dated 19 December 2026. Of 83 nodes the only open B node is YM-B18. [Open issue 4338](https://github.com/OpenRSI-Foundation/physics-commons/issues/4338) claims the Lean verification there. Searched open and closed issues separately in OpenRSI-Foundation/physics-commons. "YM-B18" gave 2 and 0, "PC-141" 24 and 4, "YM-E8" 1 and 0. The only direct E8 hit was [roadmap discussion 4220](https://github.com/OpenRSI-Foundation/physics-commons/issues/4220), which proposes no change to E8. "Fedotkin" returned 0 and 0. Inspected the broader periodic-time trace titles as well. No competing E8 solution identified. Visible Fable metadata gave no new block number. Avoided the reserved continuum RG route and previous blocks.

Selected E8 for a discrete transfer argument. The roadmap bounds the thermal vacuum weight by purity, with an insertion problem left over. First idea was an operator norm estimate, but the norms of renormalized lattice words may diverge. Instead cut a second, reflected copy out of the *same* periodic extent and use the diagonal part of a positive double sum. Track the centering by subtracting empty propagation through the entire word window.

## 2026-12-21 15:33:41 UTC

The accepted-contributions download timed out on the first attempt. A longer compressed read of [the index](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) gave exact PC-141 entries 693 and 1760, neither for E8. The [Fedotkin abstract](https://doi.org/10.5281/zenodo.25166286) describes a sparse-plane comparison and conditional pressure criterion. The PDF viewer failed, so no reliance on details of that proof. Found the exact covariance inequality with coefficient Z−1 by centering the thermal diagonal and keeping its vacuum component, and a polynomial in the energy ratio using different separations. This still requires a pressure or covariance input.

Pursued a direct comparison for an actual Wilson subfamily. [Chatterjee](https://arxiv.org/abs/1602.01222) uses small boxes for free energy. A free energy estimate alone would only control a bulk derivative. Instead tilt by the spatial and temporal translates of the entire observable. Tree gauge in each box, a boundary tree with tiny ungauged boundary links for a lower bound, and Gaussian concentration for the tilted free box reference look sufficient. A first idea of proving a Maxwell integration-by-parts limit risked a random harmonic mode. Using orthogonal projection of the finite curl range avoids this. Periodic copies and one long cylinder have curl matrices differing at a small number of seams. Their projected standard Gaussians can be coupled. Translation averaging should control even arbitrarily separated probe sites. A one-plaquette Hölder dissemination will be needed for unbounded moments.

## 2026-12-21 15:35:50 UTC

Chose L=floor(b^(1/28)). With diameter-O(L) boundary tree and an interior forest, every fundamental cycle fills with O(L²) faces. On max scaled chord ≤ L³, scaled links are O(L⁵) and the Taylor error in a scaled curl is O(L⁻⁴), costing O(1/L) in the exponent per site. Pin only boundary chords and crossing links. The Gaussian restriction on boundary coordinates costs O(L³ log L) per box. A bounded Lipschitz tilt loses O(sqrt(log L/L)) after optimizing. The same L works for b/2, so one-plaquette trace Hölder replication bounds an exponential moment. A cut-and-repeat comparison of projections avoids long-cylinder Fourier convergence.

Computed a test at diverging lattice separation. The Maxwell covariance for two parallel spatial 12 faces separated in direction 4 is asymptotic to 1/(π² t⁴) per color. Wick gives dim(G)/(2π⁴ t⁸) for the scaled action covariance. Truncated fourth-degree error permits t ≤ b^(1/500), which is still shrinking physical distance. Repeated the open and closed E8 search, checked "plaquette" with "Gaussian" and "ground-state" with "Wilson". No solution overlap found.

## 2026-12-21 15:40:54 UTC

Drafted proof.md, including the identical-header text to use for README.md. Checked the order of limits carefully. The long-time limit is first a representation identity at fixed regulator. The comparison constants are uniform in the length multiplier, giving a zero comparison error at each fixed physical volume as the mesh shrinks whenever the arc fits. The general periodic covariance test uses a polynomial nonnegative on positive eigenvalue ratios and has sharp constant Z_m−1. Its hypotheses are separate from the direct proof.

## 2026-12-21 15:46:42 UTC

The first checker run exercised 265 fundamental loops and 6,258 crossing faces. The two exact squared projection differences were 79/2 and 14. An independent 2^3 finite-group example enumerated 131,072 gauge-fixed states and 32 slice orbits. The preliminary 16 controls passed.

Extended the result after noticing that every fixed power of s = exp(sqrt(log b)) fits inside the polynomial comparison. This permits one common scale for all fixed Wick words. To handle arbitrary separated points, choose an axis with nonzero rescaled displacement and integrate its Fourier coefficient by a Laurent shift. A negative displacement reverses the shift. A sign mistake here would be invisible in the parallel-face scalar example. Added 288 rational mixed-orientation and derivative tests, 125 Wick subtraction identities and two-direction Laurent checks, for a total of 19 failing controls. The finite checker cannot settle the analytic bounds.

Reviewed the accepted issue summaries and linked readmes for [693](https://github.com/OpenRSI-Foundation/physics-commons/issues/693) and [1760](https://github.com/OpenRSI-Foundation/physics-commons/issues/1760). Neither supplies this weak-coupling correspondence. Final "YM-E8" search again yielded only 4220 open and no closed hits. The [Borgs–Seiler publisher record](https://doi.org/10.1007/BF01208780) was accessible in preview and [Osterwalder–Seiler](https://doi.org/10.1016/0003-4916(78)90039-8) via its abstract. The proof derives its required transfer facts. Consulted [Chatterjee's article](https://arxiv.org/abs/1602.01222) for free-energy context. The roadmap JSON supplies the exact prompt in both files.

## 2026-12-21 15:47:00 UTC

Final reproduction in this directory, single-threaded with OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1.

```sh
python3 -I -B -S verify_all.py > verification_output.txt
python3 -I -B -S verify_all.py | cmp - verification_output.txt
python3 -I -B -S -O verify_all.py
python3 -I -B -S -OO verify_all.py
```

First two commands exited 0 with byte-identical replay. The last two refused optimization, each exiting 1. All 19 mutations were rejected at the designated checks. The file audit confirmed five regular deliverables, matching roadmap headers and exact source wording, local links and consecutive proof tags 1–27. Work was confined to block6. Native session retained. Nothing posted. The complete physical-scale generating hierarchy remains open.

STATUS: PARTIAL


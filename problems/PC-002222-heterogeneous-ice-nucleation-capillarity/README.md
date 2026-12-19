# PC-2222 — Capillarity failure conditions for localized active sites and reanalysis of kaolinite ice nucleation

- **Physics Commons entry:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-2222
- **Field:** Condensed matter physics / chemical physics / nucleation
- **Claim:** Partial result (proves sharp size thresholds and exact barrier shifts for localized active sites inside a capillarity model—showing that contact-angle scaling fails even on a flat surface—derives an accuracy bound for finely patterned surfaces, and reanalyzes published hydroxylated kaolinite FFS simulations (`arXiv:1611.06266`) showing incompatible geometric angle proxies and a filled-cap asphericity obstruction; the actual reversible barrier ratio on kaolinite remains open)

## Main result

1. **Sharp localized-activity failure in capillarity:** On a perfectly flat substrate, an arbitrary arrangement of favorable sites inside a disk of radius below a sharp threshold ($b^2 = 59/75$ for neutral background and contrast $4/5$) lowers the reversible nucleation barrier without changing the contact angle, cap shape, or critical volume (e.g., at $b^2 = 1/4$: $f(\theta) = 1/2$ vs. true barrier `7/20`, or `17/40` for half-area active; pinned $`c^* = -3/5`$ gives $f(\theta) = 112/125$ vs. `64/125`). Verified across 3,420 exact direct-cap-branch vs. scalar-maximum test cases.
2. **Finely patterned surfaces:** Proves an explicit accuracy bound (`0.49366 < F < 0.50054` in the dense-cell check) when small cells share the same average ice preference.
3. **Conditional reanalysis of hydroxylated kaolinite (001) at 230 K (`arXiv:1611.06266`):** Independent geometric proxies from the PDF vector paths and rendered critical nucleus disagree sharply (`f = 0.3370` from mean height + periodic-image gap, `0.3070` from Fig. 1b side-view spans, vs. `0.6413` from mean height + 225-molecule bulk volume, with common-angle lower bound `> 0.56083` exceeding the equal-prefactor FFS box ceiling `0.5282` by `0.0326`). Furthermore, the reported mean asphericity $\alpha \ge 0.388$ exceeds the maximum for any mixture of uniformly filled spherical caps (forcing a non-cap fraction $\ge 0.184$).

## Verification

```bash
python3 -B -IS -W error verify_all.py
```

Standalone Python 3 standard-library verifier (exact rational arithmetic, rejects `-O`): verifies all kaolinite digitization and geometric proxies, FFS box incompatibilities, cap-moment and cubic-secant identities, dense-cell bounds, 3,420 exact localized-patch barrier comparisons, and rejects 3 negative controls (uncorrected 90° prediction; arbitrary mixture of filled caps at $\alpha = 0.388$; outer formula above threshold).

## Contents

- [proof.md](proof.md) — Self-contained capillarity proofs and kaolinite reanalysis
- [verify_all.py](verify_all.py) — Standalone exact-rational verifier with 3 negative controls
- [verification_output.txt](verification_output.txt) — Verbatim captured stdout from `verify_all.py`
- [sources.md](sources.md) — Primary literature references
- [log.md](log.md) — Workflow and verification log
- [trace/trace.jsonl](trace/trace.jsonl) — Sanitized reasoning trace ([trace/README.md](trace/README.md))
- [SHA256SUMS](SHA256SUMS) — SHA-256 digests of all entry files

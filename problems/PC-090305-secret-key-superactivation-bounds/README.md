# PC-90305 — Refutation of the Prettico–Acín Superactivation Pair, Werner Zero-Key Extension, and Higher-Rank Nonactivation Bounds

**Partial result** for [PC-90305](https://github.com/OpenRSI-Foundation/physics-commons/issues/2941) (Physics Commons).

## Headline result

The general question of whether two zero-key bipartite classical sources can superactivate secret key remains open. We prove three sharp partial results:

1. **Refutation of the Prettico–Acín $q = 1/5$ activation candidate:** Documenting a two-cell swap inconsistency in the published appendix of Prettico–Acín (`doi:10.26421/QIC13.3-4-6`) and reconstructing the exact probabilities from the original state and protocol tables, we prove that the symmetric source alone already yields positive secret key for every $`q > (15 - \sqrt{217})/2 \approx 0.1345400686`$ — with an explicit four-round protocol certifying $`> 0.0014088`$ secret bits per original sample at $q = 1/5$ — ruling out the proposed $q = 1/5$ pair for every Werner parameter. Moreover, replacing the Werner factor by *any* zero-key source still prevents activation under the matching step whenever the symmetric factor can have zero key.
2. **Extended Werner zero-key region:** Certifies zero secret key for the Werner source through $p \approx 0.5803626692$ (separating the exact degradation boundary $p_{\mathrm{deg}} \approx 0.5707202981$ from the exact less-noisy boundary $p_{\mathrm{ln}} \approx 0.5803626692$, and covering the low- $p$ range by direct degradation).
3. **Higher-rank nonactivation theorem:** Extends rank-2 nonactivation to higher rank, proving that in any superactivating pair Eve must have strictly more distinct posterior laws than the rank of the honest joint matrix (with a stricter restriction in the borderline $+1$ case), and at least one factor must fail a linear-independence test under every positive local filter.

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, refuses `-O`, verifies rank-3 signed-separator/PSD tests, exact rational intervals for all four thresholds ($`q_-, q_+, p_{\mathrm{deg}}, p_{\mathrm{ln}}`$) to 10 decimals, the $`> 14088111/10^{10}`$ bit/sample rate bound, and rejects 2 negative controls.

## Files

- [`proof.md`](proof.md) — self-contained proof
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`241` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes

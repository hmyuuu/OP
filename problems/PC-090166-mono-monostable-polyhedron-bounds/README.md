# PC-90166 — Eight New Homogeneous Mono-Monostable Polyhedra (Complexity 522, Vertices 141) and Certified Single-Face Deletion Exclusions for Granaria-112 & Mikkola-112

**Partial result** for [PC-90166](https://github.com/OpenRSI-Foundation/physics-commons/issues/1780) (Physics Commons).

## Headline result

Whether a homogeneous mono-monostable convex polyhedron with $F \le 111$ faces exists remains open. We prove two exact, independently certified results:

1. **Eight new homogeneous mono-monostable convex polyhedra (`witnesses.json`, `polyhedron.json`):** All eight have exact equilibrium counts $(S, H, U) = (1, 0, 1)$ (stable face `0`, volume in `(16.994, 16.995)`, centroid coordinates $`< 10^{-10}`$), cutting the mechanical complexity $C$ down to **`522`** at $(F, E, V) = (118, 261, 145)$ (and achieving $V = 141$ at $(128, 267, 141)$, plus $(113, 263, 152)$ with $C = 526$).
2. **Certified exclusion of all 112 single-face deletions for Granaria-112 and Mikkola-112 (`affine_certificates.json`):** For both the Granaria-112 and Mikkola-112 baselines (`(F, E, V) = (112, 330, 220)`, `(S, H, U) = (1, 0, 1)`), every one of the 112 single-face deletions is certified impossible at stretch ratio $\le \sqrt{2}$ with direction tolerance $1/2000$ (`92` excluded by faces and `20` by vertices in each case, using `2,064` linear certificates for Granaria-112 and `1,956` for Mikkola-112).

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, verifies all eight witnesses in `witnesses.json` / `polyhedron.json`, both 112-face baselines, all `2,064 + 1,956` linear deletion-exclusion certificates in `affine_certificates.json`, and rejects 2 negative controls.

## Files

- [`proof.md`](proof.md) — self-contained proof and certificate specification
- [`polyhedron.json`](polyhedron.json) — explicit primary polyhedron data
- [`witnesses.json`](witnesses.json) — exact coordinates for all eight `(1, 0, 1)` witnesses
- [`affine_certificates.json`](affine_certificates.json) — exact linear exclusion certificates (`2,064 + 1,956`)
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`344` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes

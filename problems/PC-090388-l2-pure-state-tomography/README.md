# PC-90388 · Sharp five-setting theorem under Gaussian hypotheses and n^(-1/3) rate for four Haar bases

- **Author:** Huai-Ming Yu · Independent researcher · [hmyuuu](https://github.com/hmyuuu)
- **Problem:** [PC-90388](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90388) ([proposal #3386](https://github.com/OpenRSI-Foundation/physics-commons/issues/3386)) — *Is the minimum number of unitary settings for stable pure-state tomography on L²(R) three, four or five?*
- **Status:** Partial result (proves a sharp five-setting necessary-and-sufficient theorem under explicit asymptotic Gaussian and compact-overlap hypotheses, and strengthens `#3386`'s four-Haar instability to $D_n = O(n^{-1/3})$ a.s. with $\exp(-cn^2)$ tail probability; the unrestricted minimum in $`\{3, 4, 5\}`$ remains open)
- **Scope:** Deterministic surjective systems satisfying the stated asymptotic Gaussian and compact-overlap hypotheses, plus finite-dimensional four-Haar ensembles. Does not rule out arbitrary unrestricted triples or quartets.

## Headline results

1. **Sharp five-setting theorem (deterministic Gaussian class):** Under explicit asymptotic standard-complex-Gaussian and pairwise compact-overlap hypotheses on exceptional input subspaces, **five** surjective unitary settings are both necessary and sufficient for uniform pure-state stability on $L^2(\mathbb R)$ (matching lower and upper bounds, including the case where exceptional subspaces exhaust the input space).
2. **Quantitative four-Haar instability rate:** Four independent Haar bases satisfy $D_n = O(n^{-1/3})$ almost surely (improving the tapered-round error from $1/\sqrt R$ to $1/R$), with exponentially small probability $\le \exp(-c n^2)$ of maintaining any fixed positive stability threshold, plus a packing of mutually orthogonal witness pairs and sharpness of the $2/3$ scalar correction norm.

## Reproducing

Python 3.10+ standard library only (single-threaded, offline, exact auxiliary arithmetic):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 -B -IS -W error verify_all.py > verification_output.txt
```

Output matches [verification_output.txt](verification_output.txt) byte for byte and rejects all **3** negative controls.

## Files

- [proof.md](proof.md) — full proof of Theorem 1 (five-setting characterization), the $O(n^{-1/3})$ / $\exp(-c n^2)$ four-Haar theorem, witness packing, and scalar correction sharpness
- [verify_all.py](verify_all.py) — standalone stdlib exact auxiliary verifier with 3 negative controls
- [verification_output.txt](verification_output.txt) — verbatim replay output
- [sources.md](sources.md) — opened primary sources
- [log.md](log.md) — chronological UTC work log
- [trace/](trace/) — sanitized timestamped AI research trajectory
- [SHA256SUMS](SHA256SUMS) — file checksums

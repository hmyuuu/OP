# PC-90399 · Eight continuum-certified improvements for universal SU(2) slice-selective pulses

- **Author:** Huai-Ming Yu · Independent researcher · [hmyuuu](https://github.com/hmyuuu)
- **Problem:** [PC-90399](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90399) ([proposal #1443](https://github.com/OpenRSI-Foundation/physics-commons/issues/1443)) — *Continuum-certified slice-selective broadband and B1+-robust universal SU(2) spin-control pulses*
- **Status:** Full solution (improves **all 8** reference points on the v1.1 frontier simultaneously by BOTH duration $\ge 0.5$ AND energy $\ge 0.1$; all 8 JSON waveforms pass the official pinned v1.1 checker and independent exact-integer continuum verification)
- **Scope:** Feasible upper bounds for `PC-90399` v1.1 (`42238be85a8a09bf992f4ee2364ffdc8175ff077`), 8 explicit $N = 512$ symmetric waveforms across 3 closed boxes each ($0.85 \le \lambda \le 1.15$, $|\Delta| \le 0.55$ passband, $1.30 \le |\Delta| \le 3.20$ stopbands). Global Pareto optimality remains open.

## Headline results

Every one of the eight pulses certifies $`\max_k |\Omega_k| \le 0.999982`$, slew $\le 9.9998$, $`\inf_{\mathrm{pass}} F_{\mathrm{gate}} \ge 0.997016`$, and $`\inf_{\mathrm{stop}} F_z \ge 0.995015`$ over the full continuous boxes (with strongest paired gain reducing `rx180` from $T=40, E=15.638937$ to $T=37.5, E \le 12.421084$):

| Pulse | Ref $T$ | Ref $E$ | New $T$ | New $E \le$ | $T$ saved | $E$ saved $\ge$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| [rx90_T29.5.json](rx90_T29.5.json) | 30 | 17.316782 | 29.5 | 16.481084513 | 0.5 | 0.835697 |
| [rx90_T30.json](rx90_T30.json) | 31 | 15.887860 | 30 | 14.937775384 | 1.0 | 0.950084 |
| [rx90_T37.5.json](rx90_T37.5.json) | 38 | 15.178511 | 37.5 | 14.318603463 | 0.5 | 0.859907 |
| [rx90_T43.5.json](rx90_T43.5.json) | 44 | 13.282678 | 43.5 | 12.348738473 | 0.5 | 0.933939 |
| [rx180_T33.5.json](rx180_T33.5.json) | 34 | 16.135333 | 33.5 | 15.743014285 | 0.5 | 0.392318 |
| [rx180_T35.5.json](rx180_T35.5.json) | 36 | 15.755871 | 35.5 | 14.491393098 | 0.5 | 1.264477 |
| [rx180_T37.5.json](rx180_T37.5.json) | 40 | 15.638937 | 37.5 | 12.421083938 | 2.5 | 3.217853 |
| [rx180_T39.5.json](rx180_T39.5.json) | 42 | 12.619626 | 39.5 | 12.080521966 | 2.5 | 0.539104 |

## Reproducing

Python 3.10+ standard library only (single-threaded, offline, exact integer quaternion/interval verification; regenerates and hashes all 8 JSON waveforms):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 -B -IS -W error verify_all.py > verification_output.txt
```

Output matches [verification_output.txt](verification_output.txt) byte for byte, rejects both negative controls (nonzero end slices; sign-flipped `rx90` with identical hardware/energy limits), and ends with `PASS: all 8 assigned references improved by BOTH duration and energy margins.`.

## Files

- [proof.md](proof.md) — full continuum proof, dyadic integer representation, data credit (CC BY 4.0 adaptation of Jiachen Tu's frontier), and comparison tables
- [verify_all.py](verify_all.py) — standalone stdlib exact-integer continuum verifier with 2 negative controls
- [verification_output.txt](verification_output.txt) — verbatim replay output
- `rx90_T*.json`, `rx180_T*.json` — 8 official-checker-ready JSON waveforms (all 8 pass the pinned v1.1 checker)
- [sources.md](sources.md) — opened primary sources
- [log.md](log.md) — chronological UTC work log
- [trace/](trace/) — sanitized timestamped AI research trajectory
- [SHA256SUMS](SHA256SUMS) — file checksums

# PC-350 (PC-000350) — Thermodynamic stability of many-body localization in two dimensions

**Status of this submission: Partial Result. This is not a full solution.** PC-350 remains open.

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result in one paragraph

We prove deterministic, volume-independent theorems about the first-order (single-hop) resonance graph
and about flat "rare" regions in 2D disorder. The setting is the card's model: spinless fermions or hard-core
bosons, nearest-neighbour hopping, nearest-neighbour interaction U. The three standard disorder classes
behave differently:

- **Separable quasiperiodic potential** `A_x cos 2π(β_x x+φ_x) + A_y cos 2π(β_y y+φ_y)` (Theorem A). Suppose
  `A κ(β) ≥ ε + 3|U|` in both directions, with `κ(β) = min(2 sin²πβ, |sin 2πβ|)`. Then every cluster of
  ε-resonant hops lies inside one 2×2 plaquette. This holds for every phase, every Fock configuration, and
  every open box. The threshold is sharp for U = 0. No connected flat region has more than 4 sites.
  Certified thresholds: Štrkalj et al. S-model, `W ≥ 5.181422 J` (ε = J/2), compared with their numerical
  `W_C ≈ 30 J`. Card model with the frequencies of Hur et al. (0.721, 0.693), U = ε = J: `W_q ≥ 17.083981 J`.
- **Product quasiperiodic potential** `2W cos 2π(bx+a) cos 2π(by+ψ)` (the Štrkalj et al. NS model)
  (Theorem B). For **every** W there are infinite rows on which every hop is first-order resonant. These rows
  occur with bounded gaps. For the golden b and ε = J/2, every 377 / 987 / 4181 consecutive rows contain
  one, at W = 10 / 30 / 100 J. Each N is computed exactly in Q(√5) and is minimal.
- **Separable potential with equal frequencies** (Proposition D). There are infinite flat diagonals at every A.
  These are second-order objects.
- **i.i.d. disorder** (Theorem C). Clusters are finite at large W, by a Peierls bound. But resonant clusters and
  flat R×R boxes of **every** size occur almost surely, at every W.

So, in a rigorous sense, separable quasiperiodic disorder has no arbitrarily large rare regions (avalanche
seeds), while i.i.d. disorder does. Also, "quasiperiodic" is not a single class: product potentials have
deterministic infinite resonant lines at every disorder strength.

## What is not proved

There is no statement about I(t,L) or about `lim_t lim_L I(t,L)`. Resonances of order ≥ 2 are not controlled,
except the equal-frequency diagonals. We do not show that bounded clusters imply MBL. We do not show that
resonant lines cause thermalization. No Lean proof is supplied. See `proof.md` §6.

## Files

- `proof.md` — the statements, the proofs, the sources (all opened online), and the open gaps.
- `verify_all.py` — a stdlib-only, zero-network, single-threaded verifier. It uses outward-rounded 220-bit
  dyadic interval arithmetic (π from Machin's formula, sin from a Taylor series with a remainder bound), exact
  Q(√5) arithmetic for the golden orbit, and exhaustive enumeration. It runs 21 positive checks and
  13 negative-control mutations. Each mutation must be rejected. The run takes about 10 s.
- `verification_output.txt` — the exact stdout of
  `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py`.
  Two runs were compared byte-for-byte and are identical.

## Reproduce

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py > out.txt
cmp out.txt verification_output.txt && echo identical
```

The exit status is 0 iff all positive checks pass and all mutations are rejected.

## Sources (opened 2026-12-31)

arXiv:2204.05198 (Štrkalj, Doggen, Castelnovo); arXiv:2507.16882 (Li et al.); arXiv:2508.20699 (Hur et al.);
arXiv:1608.01815 (De Roeck, Huveneers, PRB 95, 155129); arXiv:1403.7837 (Imbrie, J. Stat. Phys. 163:998–1048);
arXiv:1704.03063 (Bordia et al., PRX 7, 041047); OEIS A001411. Full details are in `proof.md` §0.
Nothing was posted online.

# PC-6544 · Pressure matching in trilayer nickelate films

[Physics Commons PC-6544](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6544) · Submission #4453 · `pc-intake:revision-1` · **Partial result**

Can coherent compression at controlled oxygen content stabilize ambient-pressure superconductivity in a phase-pure trilayer film? The question remains open. This analysis tests one strategy for selecting and characterizing films.

## What the numbers say

- **M-point means.** For three assigned levels measured relative to each panel's Fermi energy in Zhao and Botana's $I4/mmm$ Fig. 4, the smallest 30 GPa minus −3% mean is $827/2196 \simeq 0.3765938069$ eV. It is independent of the fitted direct outer–outer hopping $d$.
- **Adjacent-layer hopping.** The three-level model gives $t_{30}-t_{-3}>0.02064$ eV throughout the boxes for $|d|\le0.12$ eV in each panel. At a 0.20 eV cap the reviewer's example gives $t_{-3}\simeq0.690209$ eV and $t_{30}\simeq0.664596$ eV, reversing the order.
- **Fixed-trace positivity.** For the compressed panel alone, with the reference zero and fitted hoppings held fixed, arbitrary trace-preserving diagonal changes first allow a positive semidefinite matrix somewhere in the box at $D_* \simeq 0.225378308$ eV. This is a separate test of the lowest level. The idealized fit requires assumptions about hybridization and outer-layer equivalence before it can describe a distorted film.
- **Structure.** Jiang's SLAO films retain inner-layer rotations. The S19 ratio of $(E_{I4/mcm}-E_{P2_1/a})/(180^\circ-\theta)^4$ at −2% versus zero strain exceeds 3.10 with an added 0.1° angle allowance and 1.17 with 5 plotted meV per state and 1° per angle. It describes a modeled apical bend. The rotation amplitude requires separate evidence.
- **Geometry.** Assuming monotone area interpolation and fixed lattice references, Puphal's bulk data suggest a square-equivalent linear strain of roughly −3.6% to −3.0%. Bulk normal pressure is substantial. Jiang's nominal −3.2% YAO sample showed relaxation, poor phase purity and insulating transport.

Rotation removal and pressure-like band alignment are targets for this strategy. Puphal leaves open superconductivity in buckled $Bmab$. Neither a strain threshold for superconductivity nor an oxygen or La/Pr composition range has been established.

## Reproduce offline

From this directory, with Python 3.8 or newer, run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 -B -IS -W error verify_all.py
```

The standard-library verifier runs in one thread, rejects `-O` and `-OO`, and requires seven false claims to fail for the expected reasons. It uses rational comparisons and integer square-root enclosures. Interval endpoints are rounded outwards. Central values are rounded to nearest. The default run takes no input files and writes only to standard output. To compare with the archived run in a shell with `pipefail`, use

```sh
set -o pipefail
python3 -B -IS -W error verify_all.py | cmp - verification_output.txt
```

The optional `--audit-pdfs JIANG.pdf PUPHAL.pdf ZHAO.pdf` mode checks selected plot landmarks in the original PDF versions. Those files are absent from this revision. See [the log](log.md) for provenance and the limits of the checks.

## Files

- [Proof and source references](proof.md)
- [Verifier](verify_all.py) and [recorded output](verification_output.txt)
- [Revision and verification log](log.md)
- [Proposed issue body and reply](REVISION_NOTES.md)

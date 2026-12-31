# PC-4007 (PC-004007): what makes the phase-independent Ar²⁺ offset in QTS argon?

**Status: Partial Result.** This is not a proposed full solution. See `proof.md` §12 for the open gaps.

**Sole contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Card:** https://openrsi.foundation/openrsi-physics/commons/p/PC-004007/. Its source is the *Roadmap on Attosecond Science*, arXiv:2604.15085, §37. On 2026-12-31 the live card showed status "open", with no listed solution. A search of the public issue tracker found no issue for PC-4007 / PC-04007 / PC-004007.

## Question

In quantum-trajectory-selector (QTS) experiments on argon, an XUV attosecond pulse train launches electrons at set phases of a 1.77 µm or 2.4 µm field. The Ar²⁺ yield oscillates at 2ω on top of a phase-independent offset (≈ 20 % at 2.4 µm). The roadmap assigns the offset to "a sequential process". The question is which channels make the offset, and whether their yields match its size and its wavelength dependence.

## Main findings (each checked by `verify_all.py`)

| # | Finding | Claim |
|---|---|---|
| 1 | Exact thresholds. The 3s hole Ar⁺(3s3p⁶ ²S) is at 29.2394 eV. The lowest bright Ar⁺* is at 32.1661 eV. Ar²⁺ is at 43.3893 eV. No Ar II level lies between 13.48 and 16.41 eV. | C1 |
| 2 | The 2S doorway is dark. Its smallest one-electron Ip is 15.887 eV (to Ar²⁺ 3p⁴ ¹D, through configuration-interaction mixing), not 14.15 eV. | C1 |
| 3 | At 2.4 µm no detected harmonic (highest H56 = 28.93 eV) reaches any excited Ar⁺ state (q ≥ 58 needed). At 1.77 µm only H43 and H45 reach the dark 3s hole. | C2 |
| 4 | U_p and 3.17U_p match the published values. RESI excitation is open; direct ionization of Ar⁺ by recollision is closed at 2.4 µm, 13 TW/cm². | C3 |
| 5 | Over-the-barrier map of Ar⁺ levels for LP and CP. Ground Ar⁺ and the 2S doorway are never over the barrier. | C4 |
| 6 | NIR ionization of XUV-made ground-state Ar⁺: P ≤ 6×10⁻¹⁴. This channel is excluded. | C5 |
| 7 | 3s-hole doorway at 1.77 µm, 24 TW/cm²: ≤ 14 % of the offset, with a very generous σ_3s = 10 Mb. | C6 |
| 8 | Bright doorways and XUV-only double ionization need flux above 32 eV that is ≥ 3.2× (worst case) or ≈ 15× (central values) the extrapolated cutoff. This exclusion is conditional. | C7 |
| 9 | At 2.4 µm, ≥ 73 % of the offset depends on polarization, and no CP-sensitive sequential channel is open. So that part is recollision-type. | C8 |
| 10 | At 1.77 µm, channels with a fixed yield per ion carry ≤ 47 % of the offset at 34 TW/cm². Fig. 4.11 of the thesis (CP ≈ LP) is in tension with this. | C9 |
| 11 | **New:** the published model uses an APT measured in Xe. Its launch profile has min/max ≤ 0.0025 (1.77 µm). The argon-ionizing part of the same APT has min/max ≥ 0.156 (1.77 µm) and ≥ 0.36 (2.4 µm). Because the model is a convolution, this ratio is a lower bound on its dc fraction. The launch-profile mismatch alone is the size of the observed offset. | C10 |
| 12 | The high-energy XUV content differs ≥ 36× between the two wavelengths. The offset fraction differs ≤ 5.2×. This does not fit a leakage-driven offset. | C11 |
| 13 | Doorways that live ≥ 1 ps carry ≤ 66 % (conservative) or ≤ 34 % (nominal) of the 31 TW/cm² offset (Fig. 4.10 persistence test). | C12 |
| 14 | At 1.77 µm the offset grows ≥ 6.4× from 13.5 to 34 TW/cm². Its ratio to the 2ω modulation stays at 0.36–0.49 (central values). The offset tracks recollision. | C13 |

**Conclusion.** Under the measured conditions, sequential ionization through excited Ar⁺ states cannot explain the offset:

* At 2.4 µm it is excluded, unless there is undetected XUV flux at ≥ H58.
* At 1.77 µm it is limited to a minority share.

The offset is mostly recollision-type: it is CP-sensitive and tracks the RESI amplitude. The most concrete candidate is the gap between the Xe-measured APT and the argon launch profile. This candidate is the right size, but it does not yet reproduce both wavelengths. See `proof.md` §10.3.

## Files

* `proof.md`: full argument, data sources, digitization, error bars, open gaps, and proposed experimental tests.
* `verify_all.py`: standalone verifier. It uses only the Python standard library, has no network access, and runs on one thread. It uses exact `Fraction` arithmetic and outward-rounded rational intervals (2⁻²⁰⁰) for √, exp, log, asinh, cos, sin and π. It checks 13 claims and runs 11 negative-control mutations, and each mutation must make its target claim fail. One clearly labelled block is a non-certified Monte-Carlo sensitivity test.
* `verification_output.txt`: exact stdout of the command below.
* `_sources/`: local copies of the public sources used (roadmap, PRL accepted manuscript, Liu thesis, BNL slides, NIST ASD tables) and rendered figure pages. They are kept for traceability; the verifier does not read them.

## Reproduce

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py > verification_output.txt
```

The expected last lines are:

```
CLAIMS: 13/13 verified
NEGATIVE CONTROLS: 11/11 failed as expected
OVERALL: ALL CLAIMS VERIFIED; ALL NEGATIVE CONTROLS FAILED AS EXPECTED
```

## Honest status

This is a **Partial Result**. The main dependencies are:

* digitized figure data with our own error bars
* ADK/PPT model bounds with a safety factor
* literature cross-section envelopes
* the unmeasured XUV spectrum above 33 eV

The launch-profile mechanism (C10) is certified only inside the published convolution model and for two limiting launch profiles. The real argon launch profile still needs an SFA or TDSE calculation.

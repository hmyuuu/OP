# PC-4007 (PC-004007): what makes the phase-independent Ar²⁺ offset in QTS argon?

**Status: Partial Result.** This is not a proposed full solution. See `proof.md` §12 for the open gaps.

**Sole contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Card:** https://openrsi.foundation/openrsi-physics/commons/p/PC-004007/. Its source is the *Roadmap on Attosecond Science*, arXiv:2604.15085, §37.

**Revision.** This version answers the review of [Issue #15889](https://github.com/OpenRSI-Foundation/physics-commons/issues/15889):

1. The claim that the 1.77 µm offset is recollision-type is **withdrawn**.
2. Infrared-assisted XUV ionization and sequential XUV–XUV ionization are now included. The first one is **not excluded** at 1.77 µm.
3. The claim that the launch-profile floor matches the measured offset is **corrected**. It does not match at either wavelength.

## Question

In quantum-trajectory-selector (QTS) experiments on argon, an XUV attosecond pulse train launches electrons at set phases of a 1.77 µm or 2.4 µm field. The Ar²⁺ yield oscillates at 2ω on top of a phase-independent offset (≈ 20 % at 2.4 µm). The roadmap assigns the offset to "a sequential process". The question is which channels make the offset, and whether their yields match its size and its wavelength dependence.

## Main findings (each checked by `verify_all.py`)

| # | Finding | Claim |
|---|---|---|
| 1 | Exact thresholds. The 3s hole Ar⁺(3s3p⁶ ²S) is at 29.2394 eV. The lowest bright Ar⁺\* is at 32.1661 eV. Ar²⁺ is at 43.3893 eV. No Ar II level lies between 13.48 and 16.41 eV. | C1 |
| 2 | The 2S doorway is dark. Its smallest one-electron Ip is 15.887 eV (to Ar²⁺ 3p⁴ ¹D, through configuration-interaction mixing), not 14.15 eV. | C1 |
| 3 | **Without NIR photons**, no detected 2.4 µm harmonic (highest H56 = 28.93 eV) reaches an excited Ar⁺ state. At 1.77 µm only H43 and H45 reach the dark 3s hole. | C2 |
| 4 | U_p and 3.17U_p match the published values. RESI excitation is open; direct ionization of Ar⁺ by recollision is closed at 2.4 µm, 13 TW/cm². | C3 |
| 5 | Over-the-barrier map of Ar⁺ levels for LP and CP. Ground Ar⁺ and the 2S doorway are never over the barrier. | C4 |
| 6 | NIR tunnelling of XUV-made ground-state Ar⁺: P ≤ 6×10⁻¹⁴. This channel is excluded. | C5 |
| 7 | 3s-hole doorway at 1.77 µm, 24 TW/cm²: ≤ 14 % of the offset from H39–H45 (10 Mb). With IR-assisted creation from H ≥ 31: ≤ 35 % (10 Mb), or ≤ 7 % (2 Mb, twice the largest measured value). | C6 |
| 8 | Without NIR photons, bright doorways need flux above 32 eV that is ≥ 3.2× the extrapolated cutoff. This does **not** exclude IR-assisted production (finding 15). | C7 |
| 9 | At 2.4 µm, ≥ 73 % of the offset disappears with CP. That part is recollision-type. | C8 |
| 10 | At 1.77 µm, channels with a fixed yield per ion carry ≤ 50 % of the offset at 24 TW/cm² and ≤ 47 % at 34 TW/cm². | C9 |
| 11 | **Corrected:** the launch-profile floor does not match the data. At 2.4 µm the argon-ionizing limit gives ≥ 0.361, which is **above** the measured 0.14–0.20, so the data rule it out. At 1.77 µm it gives 0.156, which is **less than half** of the central values 0.36–0.49. The full Xe-measured comb gives ≤ 3.7×10⁻⁵ and ≤ 0.0025, far below the data. | C10, C18 |
| 12 | The high-energy XUV content is ≥ 36× larger at 1.77 µm. The polarization-independent offset fraction is also larger there (≥ 0.20 vs ≤ 0.054). This fits two different origins, not one. | C11 |
| 13 | Doorways that live ≥ 1 ps and are made by the XUV alone carry ≤ 66 % (conservative) or ≤ 34 % (nominal) of the 31 TW/cm² offset. | C12 |
| 14 | At 1.77 µm the offset grows ≥ 6.4× from 13.5 to 34 TW/cm². Its ratio to the 2ω modulation has central values 0.36–0.49. This is a scaling fact. It does not show recollision. | C13 |
| 15 | **New:** at 1.77 µm the CP background is 0.89–1.13 of the LP minimum, while the 2ω modulation falls 7–8×. The recollision share of the offset is ≤ 15 % (≤ 27 % if the other channels are up to 1.13× stronger in CP). | C14 |
| 16 | **New:** H45 + 1 NIR photon = 32.222 eV exceeds the bright threshold. H45 alone gives ≤ 42 % of the offset at 4 Mb, but H43 + H45 have enough flux for all of it. With H ≥ 35 an effective cross section ≥ 0.094 Mb is enough (central 0.46 Mb). **Not excluded.** The same content is ≥ 62× smaller at 2.4 µm. | C15 |
| 17 | **New:** in the over-the-barrier model this channel is nearly polarization-independent (CP/LP 0.96–1.12 at 1.77 µm). It grows too slowly to give the whole offset (≤ 69 % at 24 TW/cm²). | C16 |
| 18 | **New:** XUV–XUV ionization of ground-state Ar⁺ is open (H41–H45 at 1.77 µm; H54, H56 at 2.4 µm). A NIR-independent yield carries ≤ 31 % at 24 TW/cm² and ≤ 16 % at 34 TW/cm². At 2.4 µm it is ≤ 27 %. | C17 |

## Conclusion

* **2.4 µm:** the offset is mostly recollision-type (≥ 73 % disappears with CP). One caveat remains: a multiphoton IR-assisted channel below the barrier could also be CP-sensitive.
* **1.77 µm:** the offset is mostly **not** recollision. A sequential or XUV-driven origin is compatible with the data. IR-assisted XUV production of excited Ar⁺ is the leading open candidate. XUV–XUV ionization and the 3s hole can add smaller parts. We do not identify the channel, and the budget does not close.
* The launch-profile floor does not explain the offset at either wavelength.

## Files

* `proof.md`: full argument, data sources, digitization, error bars, open gaps, and proposed experimental tests.
* `verify_all.py`: standalone verifier. It uses only the Python standard library, has no network access, and runs on one thread. It uses exact `Fraction` arithmetic and outward-rounded rational intervals (2⁻²⁰⁰) for √, exp, log, asinh, arccos, cos, sin and π. It checks 18 claims and runs 19 negative-control mutations, and each mutation must make its target claim fail. Controls N12–N19 test the three review points. One clearly labelled block is a non-certified Monte-Carlo sensitivity test.
* `verification_output.txt`: exact stdout of the command below.
* `REVISION_REPLY.md`: point-by-point reply to the review.

The public sources are listed with links or identifiers in `proof.md` §1. They are not copied here.

## Reproduce

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py > verification_output.txt
```

The run takes about 30 s. The expected last lines are:

```
NEGATIVE CONTROLS: 19/19 failed as expected
------------------------------------------------------------------------------
OVERALL: ALL CLAIMS VERIFIED; ALL NEGATIVE CONTROLS FAILED AS EXPECTED
```

## Honest status

This is a **Partial Result**. The verifier certifies the arithmetic from the stated inputs. It does not certify the inputs or the physical models. The main dependencies are:

* digitized figure data with our own error bars
* ADK/PPT model bounds with a safety factor
* cross-section envelopes (compared with measured values where we found them)
* simple models of the IR-assisted step (over-the-barrier and scalar n-photon)
* the unmeasured XUV spectrum above 33 eV and the unpublished XUV fluence on target

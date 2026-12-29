# [Challenge] PC-11463: the only "measurable" case (u = 0.0025) needs a 12 cm silicon disk with a 2.6 km/s rim, under a mean tension of 5.4 GPa

### Problem

[PC-11463](https://openrsi.foundation/openrsi-physics/commons/p/PC-011463/) · Motion-induced geometric phase of a diamond NV center near a rotating conductive disk

### Challenge type

Other

### Description

The card describes the hardware and the target of an experiment:

> […] a 12 cm silicon disk coated with gold or n-doped silicon that spins at up to 7000 revolutions per second, so that the surface passes the NV at relative speeds up to a few km/s.

> The authors simulate experimental conditions for both coatings (velocity parameter u = 0.0025 for n-doped silicon, 6.4x10^-5 for gold) and call only the n-doped silicon case measurable with current technology.

**This operating point is not attainable in practice. A 12 cm silicon disk at 7000 revolutions per second carries a mean tension of 5.4 GPa across its whole diameter.** Polished silicon breaks at 2.8 GPa on average, and lapped silicon at 0.3–0.4 GPa (Hu 1982). The card takes the speed from its sources, but it presents the speed as available hardware.

**The card's u needs the full speed.** The source defines $u=v/(a\omega_{\rm pl})$. The rim speed is $v=\pi Df=2639$ m/s. At the smallest gap, $a=3$ nm, this gives both values on the card:

| Coating | $\omega_{\rm pl}$ (rad/s) | $u$ at 2639 m/s and 3 nm | Card |
| --- | --- | --- | --- |
| n-doped Si | $3.5\times10^{14}$ | 0.00251 | 0.0025 |
| Au | $1.37\times10^{16}$ | $6.42\times10^{-5}$ | $6.4\times10^{-5}$ |

A wider gap needs more speed. At 10 nm, $u=0.0025$ needs 8750 m/s.

**The tension follows from force balance.** Cut the spinning disk along a diameter. The tension on the cut must hold each half on its circular path. For a disk of density $\rho$ with a free rim, the mean tension on the cut is

```math
\bar\sigma=\frac{\tfrac23\rho\omega^2R^3h}{2Rh}=\frac{\rho v^2}{3}=5.41\ \mathrm{GPa}.
```

This uses no elastic constant. It does not depend on the disk thickness. It also does not depend on the diameter at a fixed rim speed. The peak is higher: an isotropic disk has at least 6.08 GPa at its center.

| Case | Rim speed | Mean tension | $u$ for n-Si at 3 nm |
| --- | --- | --- | --- |
| **Card** | **2639 m/s** | **5.41 GPa** | **0.0025** |
| Mean tension equal to Hu's mean strength | 1899 m/s | 2.8 GPa | 0.0018 |
| Typical conventional turbomachinery | 500 m/s | 0.19 GPa | 0.00048 |
| Fastest silicon micro-rotor in Fréchette et al. (2000), 4.2 mm | 303 m/s | 0.07 GPa | 0.00029 |

**Why it matters for the task.** The card asks for a measurement of the phase against disk speed, "with a coating for which the predicted shift is resolvable (n-doped silicon in the proposal)". The source calls n-Si measurable at $u=0.0025$ only. A solver who follows the card would design for a disk that breaks. At 500 m/s, $u$ is 5.3 times smaller. The 2021 follow-up fits the phase correction with $u^2$. By that trend the shift is about 28 times smaller at the same gap and cycle number. So the card gives no attainable case that is shown to be resolvable.

**Suggested fix.**

1. Replace "that spins at up to 7000 revolutions per second, so that the surface passes the NV at relative speeds up to a few km/s" by:

> that spins fast (the authors state 7000 revolutions per second for a 12 cm disk, a rim speed of 2.6 km/s; this would put a mean tension of about 5.4 GPa in the silicon, well above its usual strength, so the attainable speed must be established first)

2. After "measurable with current technology", add: "The n-doped silicon value u = 0.0025 assumes this full speed at a 3 nm gap."

3. Ask the solver to recompute the predicted shift at a speed that the disk can survive.

4. Qualify "Gap control under rotation has been demonstrated". The source reports it at the same stated 7000 Hz.

The physics question stays open and valid. Only the stated hardware and operating point need correction.

### Evidence and references

**Sources opened**

- Card: [PC-11463](https://openrsi.foundation/openrsi-physics/commons/p/PC-011463/), read on 29 December 2026. It was last checked on 13 December 2026.
- M. B. Farías, F. C. Lombardo, A. Soba, P. I. Villar and R. S. Decca, "Towards detecting traces of non-contact quantum friction in the corrections of the accumulated geometric phase", npj Quantum Information (2020), [doi:10.1038/s41534-020-0252-x](https://doi.org/10.1038/s41534-020-0252-x). We read the full LaTeX source of [arXiv:1912.05513v2](https://arxiv.org/abs/1912.05513). Its arXiv comment says it is the version published in npj. The journal page returned an error (HTTP 503) when we tried it, so we did not compare the two texts.
- "Detectable Signature of Quantum Friction on a Sliding Particle in Vacuum", Advanced Quantum Technologies (2021), full LaTeX source of [arXiv:2103.11979](https://arxiv.org/abs/2103.11979). This is the card's "progress" source.
- "Wading through the void: Exploring quantum friction and nonequilibrium fluctuations", APL Photonics (2022), as [arXiv:2112.12195v2](https://arxiv.org/abs/2112.12195). This is the card's third source. We searched it for the rotating disk and read that passage.
- S. M. Hu, "Critical stress in silicon brittle fracture, and effect of ion implantation and other surface treatments", J. Appl. Phys. 53, 3576 (1982), [doi:10.1063/1.331137](https://doi.org/10.1063/1.331137). We read the abstract only, through its OpenAlex record.
- L. G. Fréchette et al., "Demonstration of a Microfabricated High-Speed Turbine Supported on Gas Bearings", Hilton Head Workshop (2000), [doi:10.31438/trf.hh2000.11](https://doi.org/10.31438/trf.hh2000.11), full text.
- NIST: [silicon lattice parameter](https://physics.nist.gov/cgi-bin/cuu/Value?asil) and standard atomic weight of silicon. They give a density of 2329 kg/m³.

**What the sources say**

- 2020 paper, "Experimental proposal": "We have checked that 12cm diameter Au-coated Si disks can be rotated up to Ω = 2π 7000 rad/s." It continues: "When it is coated with n-doped Si, the dimensionless velocity u is bigger, u = 0.0025 making it measurable with the actual technology."
- 2021 paper: "We have checked that a 12 cm diameter Si disk can be rotated up to Ω = 2π × 7000 Hz. This yields tangential velocities up to ∼ 5300 ms⁻¹, indicating that the velocities used in Figure 9 of 30 ms⁻¹ (corresponding to u = v/(ω_s a) = 1.5 × 10⁻⁴) are readily accessible."
- Hu 1982, abstract: "Silicon wafers polished with silica gel showed an average fracture stress of 2.8 GPa, with a standard deviation of 1.2 GPa and a maximum observed value of 6.9 GPa." Lapped surfaces "reduced the fracture strength to 0.3–0.4 GPa".
- Fréchette et al. 2000: "Device 2 reached a tip speed of 303 m/s (1.4 million rpm) prior to going unstable and crashing." The text names rotor imbalance, not fracture, as the likely main speed limit. We use this value as a scale, not as a burst limit.

**The strongest defenses of the card**

- *The card repeats its source correctly.* Yes. But it states the disk speed as a fact, and it builds the measurable case on it.
- *The authors say they checked 7000 Hz.* The two papers give no speed record. Their gap data (Fig. 6) are plotted against angle, not time. The second paper also converts the speed wrongly. Its 5300 m/s uses the diameter in place of the radius.
- *The unit may be a slip for 7000 per minute.* We do not know. That rate is harmless (1.5 MPa). But it gives 44 m/s and $u=4.2\times10^{-5}$ for n-Si at 3 nm. This is below the gold value, which the source does not call measurable. The value $u=0.0025$ also stands without the rate. After rounding, it needs more than 2570 m/s at any gap from 3 to 10 nm, and so more than 5.1 GPa.
- *Hu saw values up to 6.9 GPa.* Yes, so we do not claim that 5.4 GPa exceeds every silicon test. But 5.4 GPa is the mean over a full 12 cm section, and it is 2.2 standard deviations above Hu's mean. One weak flaw breaks a brittle disk.
- *The turntable may carry the load.* Neither paper describes such a carrier. A co-rotating plate of uniform thickness and the same radius has the same problem: its own mean tension is also $\rho v^2/3$, with its own density.
- *The 2021 paper needs only 30 m/s.* Its numbers do not agree with each other. With its own $\omega_s=2.47\times10^{14}$ rad/s, 30 m/s and $u=1.5\times10^{-4}$ need a gap of 0.81 nm. The paper states 3 to 10 nm. Its curve also uses a level spacing of $4\times10^{-4}\omega_s$, which is 15.7 GHz. The NV value in the same paper is 2.88 GHz. A lower speed may still work, but this figure does not show it for an NV center at the stated gap.

**Computation.** `verify_challenge.py` uses only the Python standard library. It uses exact rational numbers and a certified interval for π. Run `python3 -I -B verify_challenge.py`. The output is in `verification_output.txt`: 35/35 checks, `RESULT: CHALLENGE CONFIRMED`. It reproduces both $u$ values, proves the $\rho v^2/3$ law by half-disk balance, and tests it on 200 random radial equilibrium stress fields with exact arithmetic.

**Negative controls.** Ten false claims are rejected. The main ones are:

- 7000 revolutions per minute also gives $u=0.0025$;
- a wider gap reaches $u=0.0025$ at a lower speed;
- a smaller disk at the same rim speed has less tension;
- the 5300 m/s of the 2021 paper is the rim speed;
- the same test would forbid the 303 m/s silicon rotor that really ran;
- 5.4 GPa exceeds every strength value measured on silicon.

**Prior reports.** On 29 December 2026 we searched open and closed issues in this repository for the card number, the paper identifiers and the topic. We found no challenge or solution for this card. Issue 12453 concerns the neighboring card PC-11462 and a different quantity.

### Exploit submission

_No response_

### Affected submission

None. We found no submission for this card.

### AI trajectory

The session trace is not published yet, so there is no link here. Harness and model: Claude Code (`claude-opus-5-6`) did the card audit, the source checks, the verifier with its negative controls, and the write-up. The verifier (`verify_challenge.py`) and its replay log (`verification_output.txt`) accompany this text.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.

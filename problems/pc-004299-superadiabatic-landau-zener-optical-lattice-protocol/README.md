# PC-4299 (PC-004299): Reading out Berry's superadiabatic basis in an accelerated optical lattice

**Card:** Optical-lattice modulation protocol for time-resolved Landau–Zener dynamics in Berry's superadiabatic basis.
**Card type:** construction (needs data). **Card status after this work:** still open; see "Status".

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Status: Partial Result

This is a theoretical and numerical construction with rigorous computer-assisted verification. **It contains no experimental data.** The card asks for a measurement. This work gives the full protocol, exact pulse designs with lab numbers, a calibration scheme, an error budget, and rigorous predictions that the measurement can test. The measurement itself is still open.

**Revision 2 (reply to pc-intake:revision-1).** The depth-only no-go at the crossing (§2 item 4, Theorem 4(a)) now states its hypothesis: the reference sweep is halted at the zone edge. If the sweep keeps running, depth-only readout at the crossing is possible. The reviewer pointed out this route. Two certified running-sweep designs are added (Table 3b; checks `E3`, `G5`, `H4`; negative controls `N11`, `N12`).

| File | Content |
|---|---|
| `README.md` | This summary, the lab protocol, the design tables and the open gaps. |
| `proof.md` | Statements and proofs. Each claim is marked [T] theorem, [CA] computer-assisted, or [D] float design. |
| `verify_all.py` | Standalone verifier. Python standard library only, no network, single thread, exact rationals and interval arithmetic. 39 checks plus 12 negative controls. |
| `verification_output.txt` | Byte-for-byte stdout of the command below. |

The `scratch/` folder holds prototypes and run logs. It is not part of the deliverables.

### Run the verifier

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

It runs in about 25 s with Python 3.14 and needs only the standard library (`fractions`, `math`, `sys`). The last line is `ALL CHECKS PASSED` (39 / 39). The output is deterministic.

---

## 1. The problem

Tayebirad et al. (2010) measured Landau–Zener (LZ) tunnelling of a BEC in an accelerated optical lattice. They resolved it in time and showed that the measured history depends on the basis. The basis is set by the moment the lattice is switched off: suddenly (momentum basis) or adiabatically (band basis). Berry (1990) predicted that the history in the *optimal superadiabatic (SA) basis* is smooth and universal: an error function. The card asks for a lattice modulation that projects the atoms onto the SA basis, plus a calculation of the leakage into higher bands.

## 2. What is new here

1. **Exact SA series for LZ, with a structure theorem** (proof.md §1, checks `A1`–`A7`). The SA Bloch vector is a series $\sum_k g^{-2k}\mathbf f_k(\theta)$ with $u=g\tan\theta$. Odd orders lie along $y$ only. Even orders lie in the $x$–$z$ plane. Every $\mathbf f_k$ carries the factor $\cos^{2k+1}\theta$. The late terms grow with the Dingle law. The singulant is $\tau_i=\pi g^2/4$, so the optimal order is $n^*={\rm nint}(\pi g^2/4)$.
2. **Rigorous SA-basis histories from $u=-\infty$** (§2, `B`, `C`). They include a rigorous far-past bound, $3\times10^{-22}$. At the experimental value $g=3/2$, the optimal order $n^*=2$ is the best order, and it is still **measurably non-universal**. At $u=1/2$ the SA population is $0.678\,P_f$. Berry's error function gives $0.514\,P_f$. This difference is a falsifiable prediction.
3. **Exact readout theorem** (§3, `D1`). One zone-edge-resonant Bragg pulse maps the SA pair exactly onto the two momentum peaks $|\kappa\rangle$, $|\kappa-2\rangle$. Its lattice phase step $\chi$ and area $A$ come from the SA Bloch angles in closed form. Exact rational designs and lab numbers are given for 12 stop times.
4. **Depth-only readout: a no-go when the sweep is halted, and running-sweep designs** (Theorem 4, `E1`–`E3`, `G5`, `H4`).
   * *Halted sweep.* When the reference sweep is halted at the zone edge and only the depth is controlled, every readout at the crossing has crosstalk population at least 0.2789 at $n=2$ (`E1`). With a halted sweep, a phase step or a further detuning control is then needed. Away from the crossing, a halted-sweep two-segment depth-only design exists (`E2`).
   * *Running sweep (route pointed out by the reviewer).* If the force stays on, depth-only control does the readout at the crossing. Switch the lattice off for $\Delta u_1$, then set depth $V_2$ for $\Delta u_2$, then switch off and image. Design R1 uses the reviewer's depth $V_2=2.60\,E_{\rm rec}$ with $\Delta u_1=1.22606$ and $\Delta u_2=0.41064$. Design R2 uses $V_2=V_0$, so it only switches the lattice off and on. Both have rigorous two-level crosstalk amplitude below $10^{-14}$ (`E3`). In 10 plane waves, R2 is within $0.019\,P_f$ of $P_2(0)$ and R1 within $0.055\,P_f$ (`G5`). Both are at least twice as sensitive to quasimomentum spread as the plain Bragg pulse (`H4`).
5. **Higher bands at the zone edge** (§5, `F`). A reflection symmetry $j\to-1-j$ makes the light shifts of the two peaks equal to all orders. So the higher bands only rescale the pulse area and remove norm. Rigorous leakage after a π/2 pulse: $5.8\times10^{-4}$ ($V_p=1$), $2.3\times10^{-3}$ ($V_p=2$), $9.2\times10^{-3}$ ($V_p=4$).
6. **Rigorous full plane-wave enclosure of the whole protocol** (Theorem 5, `G`). The model uses 10 plane waves plus a Duhamel truncation bound. It covers the sweep from $\kappa=0$, the stop and the readout. The readout reproduces the two-level SA population to within $0.035\,P_f$ (computed maximum $0.025\,P_f$) at all 12 stop times.
7. **Composite readout that cancels the quasimomentum-spread bias** (§6, `D2`, `H`). A momentum offset $\delta\kappa$ equals a time shift. Two Bragg pulses with $d\eta/d\delta=0$ remove the first-order bias. At $\sigma_\kappa=0.0104$ the bias is $\le0.027\,P_f$, against up to $0.144\,P_f$ for the single pulse.
8. **Amplitude-level error law and transitionless calibration** (§4, `I`). Readout errors enter as $|\eta|\sqrt{1-P}$ in *amplitude*. A transitionless reference sweep (Berry 2009; Bason et al. 2012) measures the crosstalk directly. It gives a two-sided bound on $\sqrt{P_{\rm SA}}$.

## 3. Model and design point

* Two-plane-wave LZ model, $i\,\partial_u\psi=\tfrac12(g\sigma_x+u\sigma_z)\psi$ with $g=(V_0/4)\sqrt{\pi/F_0}$. The final tunnelling probability is $P_f=e^{-\pi g^2/2}$.
* **Design point:** $^{87}$Rb, $\lambda_L=842$ nm ($d=421$ nm), $E_{\rm rec}/h=3238.08$ Hz, $\hbar/E_{\rm rec}=49.151$ µs.
  * $V_0=1\,E_{\rm rec}$ and $F_0=\pi/36$. That is a force of $4.447\times10^{-25}$ N, or a lattice acceleration of 3.08 m/s².
  * Then $g=3/2$, $P_f=0.029179$, $\tau_i=1.767$ and $n^*=2$.
  * One unit of $u$ is 147.45 µs. The sweep from $\kappa=0$ to the zone edge takes 1769 µs.
* Readout depth $V_p=1\,E_{\rm rec}$, unless stated.

## 4. Lab protocol (one stop time $t_s$, one shot)

1. **Load** the BEC into the lattice at $\kappa=0$, depth $V_0=1\,E_{\rm rec}$, lowest band.
2. **Sweep:** accelerate the lattice with constant force $F_0=\pi/36$. The atoms reach the zone edge at $t=0$.
3. **Stop** at $t_s=3u_s\times49.151$ µs. Do these steps together, within about 1 µs:
   * Step the lattice frequency difference by the value in column "Δν" (Table 1). This freezes the sweep at the zone-edge resonance.
   * Step the lattice phase by $\chi$. That is a lattice translation $\Delta x=\chi\times67.0$ nm.
   * Set the depth to $V_p$.
4. **Pulse:** hold for $T_p$ (Table 1). For the composite readout, use Table 2 instead.
5. **Switch off** the lattice suddenly. Image after time of flight. The two pair peaks are $2\hbar k_L/m=10.9$ mm/s apart.
6. **Estimator:** $\hat P=N_{\rm peak}/(N_\kappa+N_{\kappa-2})$. "peak" is the column in the table. Record the side peaks ($\kappa+2$, $\kappa-4$). They measure the higher-band leakage directly.
7. **Baseline:** repeat with the transitionless reference sweep. Its field is $\mathbf B+\delta\mathbf B_2$, with $\max|\delta\mathbf B|/|\mathbf B|=0.22$. Use the same readout. This measures the crosstalk $P_{\rm base}=|\eta|^2$. Then use the bound $\sqrt{P_{\rm meas}}-\sqrt{P_{\rm base}}\le\sqrt{P_{\rm SA}}\le(\sqrt{P_{\rm meas}}+\sqrt{P_{\rm base}})/\sqrt{1-P_{\rm base}}$.
8. **Compare** with $P_2(u_s)$ and with Berry's error function. Smooth both with the measured quasimomentum distribution (proof.md §6).

### Table 1: single-pulse Bragg readout ($V_p=1$, $g=3/2$, $n=2$)

Δν is the two-beam frequency step. $\chi$ is the lattice phase step and $\Delta x$ the matching translation. The last column is the rigorous predicted readout.

| $u_s$ | $t_s$ (µs) | Δν (Hz) | $\chi$ (rad) | $\Delta x$ (nm) | $T_p$ (µs) | peak | $P_2/P_f$ |
|---:|---:|---:|---:|---:|---:|:---:|---:|
| −2.0 | −294.9 | 2158.7 | −1.7383 | −116.5 | 60.27 | κ−2 | 0.0025 |
| −1.5 | −221.2 | 1619.0 | −1.8094 | −121.2 | 71.25 | κ−2 | 0.0128 |
| −1.0 | −147.5 | 1079.4 | −1.9072 | −127.8 | 86.17 | κ−2 | 0.0449 |
| −0.5 | −73.7 | 539.7 | −1.9974 | −133.8 | 111.30 | κ−2 | 0.0623 |
| 0.0 | 0.0 | 0.0 | 1.1126 | 74.6 | 154.41 | κ | 0.2546 |
| 0.5 | 73.7 | −539.7 | 1.1442 | 76.7 | 111.30 | κ | 0.6779 |
| 1.0 | 147.5 | −1079.4 | 1.2344 | 82.7 | 86.17 | κ | 0.6560 |
| 1.5 | 221.2 | −1619.0 | 1.3322 | 89.3 | 71.25 | κ | 0.8210 |
| 2.0 | 294.9 | −2158.7 | 1.4033 | 94.0 | 60.27 | κ | 1.0192 |
| 2.5 | 368.6 | −2698.4 | 1.4498 | 97.1 | 51.63 | κ | 1.0420 |
| 3.0 | 442.4 | −3238.1 | 1.4804 | 99.2 | 44.80 | κ | 0.9983 |
| 4.0 | 589.8 | −4317.4 | 1.5156 | 101.6 | 35.03 | κ | 1.0031 |

The sign of Δν follows the convention $\Delta\nu=-4(\kappa_s-1)E_{\rm rec}/h$, which returns the atoms to $\kappa'=1$. The verifier converts each design to exact rationals and proves that the crosstalk is below $10^{-12}$ (`D1`).

### Table 2: composite two-pulse readout ($V_p=1$; first-order insensitive to the quasimomentum offset)

Use the same frequency step as in Table 1. Pulse A has phase $\chi_A$ and duration $T_A$. Then pulse B has phase $\chi_B$ and duration $T_B$. Both phases are relative to the sweep lattice.

| $u_s$ | $\chi_A$ | $T_A$ (µs) | $\chi_B$ | $T_B$ (µs) | total (µs) | peak |
|---:|---:|---:|---:|---:|---:|:---:|
| −2.0 | −1.4056 | 115.40 | 2.0686 | 60.30 | 175.7 | κ−2 |
| −1.5 | −1.4917 | 138.47 | 1.9642 | 72.17 | 210.6 | κ−2 |
| −1.0 | −1.5488 | 166.88 | 1.9486 | 87.03 | 253.9 | κ−2 |
| −0.5 | −1.4509 | 202.67 | 2.2576 | 104.97 | 307.6 | κ−2 |
| 0.0 | −1.2846 | 251.96 | 2.6900 | 113.73 | 365.7 | κ−2 |
| 0.5 | 0.5030 | 178.85 | 2.9021 | 91.30 | 270.2 | κ |
| 1.0 | 0.6724 | 127.49 | 3.0644 | 63.40 | 190.9 | κ |
| 1.5 | 0.8134 | 105.98 | −3.0320 | 52.38 | 158.4 | κ |
| 2.0 | 0.9137 | 94.39 | −2.8480 | 47.61 | 142.0 | κ |
| 2.5 | 0.9781 | 84.21 | −2.7263 | 43.38 | 127.6 | κ |
| 3.0 | 1.0208 | 75.04 | −2.6475 | 39.21 | 114.3 | κ |
| 4.0 | 1.0717 | 60.43 | −2.5565 | 32.05 | 92.5 | κ |

### Table 3: depth-only readout, sweep halted (no phase control; at $u_s=0$ only with a running sweep, Table 3b)

Halt the sweep at $u_s$ (end the acceleration; no frequency step). First turn the lattice off for $T_{\rm free}$. Then hold depth $2\,E_{\rm rec}$ for $T_{\rm depth}$.

| $u_s$ | $T_{\rm free}$ (µs) | $T_{\rm depth}$ (µs) | peak |
|---:|---:|---:|:---:|
| −1 | 258.1 | 43.3 | κ−2 |
| 1 | 158.9 | 43.3 | κ |
| 2 | 87.8 | 30.4 | κ |
| 3 | 61.3 | 22.6 | κ |

At $u_s=0$ no depth-only readout exists **when the reference sweep is halted at the zone edge**. The crosstalk population is then at least 0.2789 (`E1`). With the sweep running, depth-only readout at $u_s=0$ exists; see Table 3b.

### Table 3b: depth-only readout at the crossing $u_s=0$, sweep running (route pointed out by the reviewer)

Do **not** stop the sweep: keep the force $F_0=\pi/36$ on, with no frequency step and no phase step. At $t_s=0$, switch the lattice off for the dark time. Then set the depth to $V_2$ for the time in the next column. Then switch the lattice off suddenly and image. The readout peak is $\kappa$, where $\kappa$ is the quasimomentum at switch-off. The durations are exact rationals in the verifier; give them to at least 0.1 µs.

| design | $V_2$ ($E_{\rm rec}$) | dark time (µs) | time at $V_2$ (µs) | total (µs) | $\kappa$ at switch-off | peak | 2-level crosstalk $\lvert\eta\rvert$ | 10-plane-wave $\lvert P_{\rm meas}-P_2\rvert/P_f$ |
|---|---:|---:|---:|---:|---:|:---:|---:|---:|
| R1 (reviewer's depth) | 2.60 | 180.79 | 60.55 | 241.34 | 1.1364 | κ | ≤ 8.7e-15 | 0.0554 |
| R2 (on/off, $V_2=V_0$) | 1 | 99.16 | 178.72 | 277.89 | 1.1570 | κ | ≤ 7.4e-15 | 0.0191 |

In $u$-units the durations are $\Delta u_1=1.2260634873$, $\Delta u_2=0.4106387175$ (R1) and $\Delta u_1=0.6725110076$, $\Delta u_2=1.2120788161$ (R2). The reviewer's rounded values $(1.226,\,0.41)$ give a rigorous crosstalk population of $1.6\times10^{-6}$ ($|\eta|=1.26\times10^{-3}$), which is about $0.0075\,P_f$ by Lemma 4.1. R2 is the better choice in the 10-plane-wave model. Both running designs have a larger quasimomentum-spread bias than the plain Bragg pulse (`H4`; §5). So the phase-controlled readouts (Tables 1 and 2) stay the recommended ones.

## 5. Predictions and error budget (all values in units of $P_f$, $g=3/2$)

**SA history against Berry's universal law** (rigorous, `C`):

| $u$ | −1 | −0.5 | 0 | 0.5 | 1 | 1.5 | 2 | 2.5 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $P_2/P_f$ (SA, $n^*=2$) | 0.045 | 0.062 | 0.255 | 0.678 | 0.656 | 0.821 | 1.019 | 1.042 |
| Berry erf | 0.013 | 0.080 | 0.250 | 0.514 | 0.786 | 0.949 | 0.995 | 1.000 |

* The largest amplitude deviation is $\sup_u|\sqrt{P_2}-\sqrt{P_B}|/\sqrt{P_f}=0.108$. Order 1 gives 0.207. Order 3 gives 0.256. Order $n^*$ is the best (`C1`).
* For $g=2$, $n^*=3$ gives 0.094 (`C3`).

**Error sources** (bias on $P/P_f$):

| Source | Size | Check |
|---|---|---|
| Two-level readout design | below $10^{-9}$ | `D1`, `D2` |
| Higher bands, whole protocol (plain / composite) | ≤ 0.025 / 0.025 (all 12 stops) | `G3`, `G4` |
| Quasimomentum spread $\sigma_\kappa=0.0052$, plain / composite | 0.021–0.037 / ≤ 0.006 | `H1`, `H2` |
| Quasimomentum spread $\sigma_\kappa=0.0104$, plain / composite | 0.083–0.144 / ≤ 0.027 | `H1`, `H2` |
| Depth miscalibration ±1 % | ≤ 0.017 | `J1` |
| Running-sweep depth-only readout at $u_s=0$ (Table 3b), higher bands, R2 / R1 | 0.019 / 0.055 | `G5` |
| Running-sweep depth-only readout at $u_s=0$, $\sigma_\kappa=0.0052$, R2 / R1 (plain Bragg 0.036) | 0.083 / 0.103 | `H4` |
| Running-sweep depth-only readout at $u_s=0$, $\sigma_\kappa=0.0104$, R2 / R1 (plain Bragg 0.143) | 0.329 / 0.409 | `H4` |
| Leakage into side peaks after readout (fraction of atoms) | ≤ 0.005 plain, ≤ 0.013 composite | `G` |

The signal to resolve is the SA-minus-Berry difference at $u_s=1/2$. It is $0.14$–$0.16\,P_f$ after smoothing ($\ge0.12\,P_f$ rigorously, `H3`), about $4\times10^{-3}$ in absolute population. If all biases of the composite readout are added linearly, the worst case is $0.025+0.027+0.017\approx0.07\,P_f$. That is half the signal. The TD baseline (step 7) measures part of it directly. With a per-shot noise of $3\times10^{-3}$, about 7 shots per stop time give 3σ. Twelve stop times, each with a signal run and a baseline run, need about 170 shots in total.

**Time resolution.** The stop is sudden. The resolution is therefore set by the switching time (below 1 µs) and by the quasimomentum width: $\sigma_t=1769\,\mu{\rm s}\times\sigma_\kappa$. For example, $\sigma_\kappa=0.0052$ gives 9.2 µs. Both are much shorter than the 147 µs per unit of $u$.

## 6. What is rigorous and what is not

* **Rigorous:** all statements labelled [T] or [CA] in proof.md.
  * The series algebra uses exact rationals.
  * The dynamics use interval Taylor integration on a $2^{-128}$ fixed-point grid with a geometric tail bound. The enclosure ball is transported by unitarity.
  * The far past ($u<-24$) is covered by a proved bound.
  * Plane-wave truncation is covered by a Duhamel bound.
  * Special functions (π, exp, log, asinh, erf) are evaluated with rigorous interval series.
* **Not rigorous, but used only to *find* designs:** floating-point Newton solves. Each design is converted to exact rationals: $\tan(\chi/2)\in\mathbb Q$ gives an exact unit phase. The claimed property is then proved for the rational design.
* **Numerical observations, not theorems:**
  * the late-term law (`A7`, $k\le40$);
  * the power windows for $k\le40$;
  * the $0.18/\sqrt{\tau_i}$ scaling of the deviation from Berry's law;
  * the $V_0^2$ scaling of the multi-band shift.
* **Negative controls:** 12 mutations of the claims must each fail, and all 12 do (`N1`–`N12`). Examples: a flipped cross product, a wrong normalisation coefficient, a wrong Berry width, a wrong LZ exponent, $\chi\to-\chi$, a halved pulse, the adiabatic-basis design, an off-edge symmetry, a depth-only readout at the crossing with the sweep halted, $n=1$ in place of $n^*$, the running-sweep schedule R1 applied with the sweep halted (`N11`), and the schedule R2 with the sweep direction reversed (`N12`).

## 7. Open gaps (stated plainly)

1. **No data.** The card's measurement is still to be done.
2. **Interactions are not modelled.** The BEC mean field changes LZ rates in lattices. A dilute cloud is advised, but the effect is not quantified here.
3. The SA basis is defined for the **two-plane-wave LZ model**. The full-lattice protocol reproduces it to $0.025\,P_f$ at $V_0=1$, but no multi-band SA basis is constructed.
4. The composite readout was checked against quasimomentum spread only in the two-level model. It was checked against higher bands separately. The joint effect is not computed.
5. The SA basis used is the projector series (Nenciu; Betz–Teufel). Berry's original iterative basis agrees to order $n$. At finite $\tau_i$ its history can differ at order $n+1$. The readout works for any chosen basis, because only the target Bloch vector changes.
6. Not modelled: transverse motion, depth noise, AOM transients, imaging resolution.
7. The running-sweep depth-only readout is designed only at $u_s=0$. No running-sweep design that cancels the first-order quasimomentum bias was made.

## 8. Competing work

The public card listed no solutions at the time of writing. A read-only search of the public repository for the card identifiers found no submissions.

## References

* M. V. Berry, "Histories of adiabatic quantum transitions," Proc. R. Soc. Lond. A **429**, 61 (1990).
* R. Lim and M. V. Berry, "Superadiabatic tracking of quantum evolution," J. Phys. A **24**, 3255 (1991).
* M. V. Berry, "Uniform asymptotic smoothing of Stokes's discontinuities," Proc. R. Soc. Lond. A **422**, 7 (1989).
* M. V. Berry, "Transitionless quantum driving," J. Phys. A **42**, 365303 (2009).
* M. Demirplak and S. A. Rice, "Adiabatic population transfer with control fields," J. Phys. Chem. A **107**, 9937 (2003).
* G. Nenciu, "Linear adiabatic theory. Exponential estimates," Commun. Math. Phys. **152**, 479 (1993).
* V. Betz and S. Teufel, "Precise coupling terms in adiabatic quantum evolution," Ann. Henri Poincaré **6**, 217 (2005).
* R. B. Dingle, *Asymptotic Expansions: Their Derivation and Interpretation* (Academic Press, 1973).
* A. Zenesini et al., "Time-resolved measurement of Landau-Zener tunneling in periodic potentials," Phys. Rev. Lett. **103**, 090403 (2009).
* G. Tayebirad et al., "Time-resolved measurement of Landau-Zener tunneling in different bases," Phys. Rev. A **82**, 013633 (2010), arXiv:1007.1326. (The card's source.)
* M. G. Bason et al., "High-fidelity quantum driving," Nat. Phys. **8**, 147 (2012), arXiv:1111.1579.
* N. Malossi et al., arXiv:1211.1586.

# Revision 2 — PC-4299 (PC-004299) · Issue #15842

**Sole contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Reviewer comment addressed:** `pc-intake:revision-1`, point 1 (the depth-only no-go at the crossing needs the hypothesis that the sweep is halted at the zone edge; with a running sweep, depth-only readout works).

Nothing was posted online. This file holds the paste-ready text only.

---

## 0. Verification status

Command (run twice in the chat workspace root):

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py > verification_output.txt
```

| item | value |
|---|---|
| exit code, run 1 / run 2 | 0 / 0 |
| byte-for-byte match of run 1 and run 2 | yes (`cmp` reports no difference) |
| SHA-256 of `verification_output.txt` | `25c9944822ca0b9eb69651d70ccca6c50e34825e8451ca2598b97d177596dbc2` |
| size of `verification_output.txt` | 21563 bytes (was 18106) |
| SHA-256 of `verify_all.py` | `46c21e89f7abc553a175f0f935cf8463c030da1a5624462184e89ee4b1d0e7b0` |
| checks | `39 / 39` passed (was 36 / 36) |
| negative controls | 12 / 12 fail as required (was 10 / 10) |
| run time | about 20–25 s, Python 3.14.7, standard library only |

Every number that was in the Revision 1 output is unchanged. A diff against the old output shows changes only in four label strings (the E header, the E1 and E2 labels, and the N9 label) and in the totals. All other changes are added lines.

No new literature is cited in this revision, so no primary-source wording had to be checked.

---

## 1. Exact edits per file

### 1.1 `verify_all.py`

1. **Module docstring.** Added a "Revision 2" paragraph. It says that E1 holds only when the reference sweep is halted at the zone edge, and it lists the new checks E3, G5, H4 and the new negative controls N11, N12.
2. **Section E header.** It now reads "Depth-only readout: no-go at the crossing only if the sweep is halted at the zone edge; running-sweep design at the crossing; halted-sweep design elsewhere". A printed line "sweep HALTED at the zone edge (delta = 0)" now comes before the E1 table.
3. **E1 label.** It now starts with "HYPOTHESIS: the reference sweep is halted at the zone edge (delta = 0, no ramp)" and ends with "(not valid for a running sweep: see E3)". The asserted condition is unchanged.
4. **E2 label.** "sweep frozen" → "sweep halted at delta_s = u_s/3". The condition is unchanged.
5. **New helpers in section E:**
   * `H_run(g_, sgn)`: the two-level running-sweep Hamiltonian in $u$-units, $H=\tfrac12(g\sigma_x+\text{sgn}\cdot u\,\sigma_z)$, with the exact slope term for the Taylor integrator.
   * `run_readout(...)`: lattice off ($g=0$) for $\Delta u_1$, then $g=3V_2/2$ for $\Delta u_2$. It uses the existing fixed-point interval Taylor integrator `evolve` (scale $2^{-128}$, tail bound, unitary ball transport).
   * `run_eta_f(...)`: the float design model. It uses the exact $z$-phase for the dark segment and RK4 with 2000 steps for the depth segment.
   * `run_design(V2, seed)`: a float Newton solve of $\eta(\Delta u_1,\Delta u_2)=0$, then conversion to exact rationals (`ratapprox`).
   * `run_amps(...)`: rigorous $|\langle\kappa|U\phi_\mp\rangle|$.
6. **Two designs, `RUN`:**
   * **R1:** $V_2=13/5$. The Newton seed is the reviewer's $(1.226,\,0.41)$. Result: $\Delta u_1=1.2260634873$, $\Delta u_2=0.4106387175$.
   * **R2:** $V_2=V_0=1$ (lattice on/off only). Result: $\Delta u_1=0.6725110076$, $\Delta u_2=1.2120788161$.
7. **New check `E3`:** for R1 and R2 at $u_s=0$, $g=3/2$, $n=2$, the rigorous crosstalk $|\langle\kappa|U\phi_-\rangle|<10^{-12}$ and $|\langle\kappa|U\phi_+\rangle|>1-10^{-12}$. Also, the readout of the true LZ state equals $P_2(0)$ to within $10^{-9}$. Computed values: $8.7\times10^{-15}$ (R1) and $7.4\times10^{-15}$ (R2).
   * Printed for information: the rigorous crosstalk population of the reviewer's rounded values $(1.226,\,0.41)$ is $1.595\times10^{-6}$.
   * Printed float sensitivities: $|\partial\eta/\partial\Delta u_1|$, $|\partial\eta/\partial\Delta u_2|$ and $|\partial\eta/\partial V_2|$.
   * Printed quasimomentum-spread bias at $u_s=0$ for the exact binomial kernels B(4) and B(16).
8. **New check `G5` (section G, 10 plane waves $j=-5..4$, Duhamel truncation bound).** It starts from the rigorous multi-band sweep state at $t=0$. The force stays on, so $\kappa=1+t/36$. It applies the R1 and R2 schedules and measures the pair-normalised readout. It asserts:
   * R2: $|P_{\rm meas}-P_2(0)|\le0.035\,P_f$ (the same tolerance as G3), and side peaks $\le10^{-2}$.
   * R1: $0.05\,P_f\le|P_{\rm meas}-P_2(0)|\le0.06\,P_f$, and side peaks $\le3\times10^{-2}$.
   * Computed values: R2 0.0191 and $6.8\times10^{-3}$; R1 0.0554 and $2.84\times10^{-2}$. The plain Bragg pulse at $u_s=0$ gives 0.0116.
9. **New check `H4` (section H).** The running readouts R1 and R2 are *more* sensitive to quasimomentum spread than the plain Bragg pulse at $u_s=0$. The bias is $\ge0.08\,P_f$ ($\sigma_\kappa=0.0052$), $\ge0.3\,P_f$ ($\sigma_\kappa=0.0104$), and $\ge2\times$ the plain bias. A comparison line is printed (plain / composite / R1 / R2).
10. **New negative controls:**
    * `N11`: the R1 schedule with the sweep **halted** at the zone edge must reach crosstalk population $<0.25$. It fails as required: the float value is 0.279, the Theorem 4(a) bound.
    * `N12`: the R2 schedule with the sweep direction **reversed** ($B_z=-u$) must reach crosstalk $<10^{-12}$. It fails as required: the float population is 0.80.
11. **N9 label.** It now says "…at the crossing, sweep halted, …".

### 1.2 `proof.md`

1. **After the list of statement types.** Added a "Revision 2 (reply to pc-intake:revision-1)" paragraph.
2. **Theorem 4, restated as "[T + CA `E1`–`E3`, `G5`, `H4`]".** It first defines "depth-only": only $V(t)\ge0$ is controlled, with no phase step and no frequency step.
   * **(a)** is now titled "No-go at the crossing, when the reference sweep is halted at the zone edge". The hypothesis is explicit: $\delta_s=0$ and $\dot\delta=0$ during the readout. The conclusion now reads: "So, **when the reference sweep is halted at the zone edge**, depth control alone cannot do the readout at the crossing; a phase step or a further detuning control is then needed." Added: "The bound uses the hypothesis. It is false for a running sweep; see (c)." The old unconditional "So phase or frequency control **is required** at the crossing" is removed.
   * **(b)** is retitled "Away from the crossing, sweep halted". "Frozen" → "halted". The numbers are unchanged.
   * **(c), new:** "At the crossing, sweep running (depth-only readout exists)". It credits the reviewer (pc-intake:revision-1) for the route. It includes:
     * a table of designs R1 and R2: $V_2$, $\Delta u_1$, $\Delta u_2$, µs durations, and $\kappa$ at switch-off;
     * the `E3`, `G5` and `H4` results, the rounded-value crosstalk, and the timing tolerance;
     * an interpretation, marked "not proved": the Lemma 5.1 symmetry is lost off the zone edge;
     * a float $V_2$ scan: $0.019,\,0.025,\,0.030,\,0.055\,P_f$ at $V_2=1,\,1.5,\,2,\,2.6$.
   * **"Why (c) escapes (a)", new paragraph.** The dark segment of a running sweep is a $z$-rotation by $((u_s+\Delta u_1)^2-u_s^2)/2\ne0$, so $m_x$ is not conserved. It also describes N11 and N12.
3. **Theorem 5:** the tag is now `G1`–`G5`. Added a bullet for `G5`.
4. **Lemma 6.1:** "During the frozen readout" → "During the zone-edge (halted-sweep) readout". Added a sentence on the running-sweep readout: the offset shifts the whole readout in $u$.
5. **Theorem 6:** the tag is now `H1`–`H4`. Added an `H4` bullet. The closing sentence now ends "…with the phase-controlled readouts."
6. **§8 Open gaps:** added item 8. The running-sweep design is made only at $u_s=0$. No running design with $\partial\eta/\partial\delta=0$ was made. The cause of the larger R1 higher-band error is interpreted, not proved.

### 1.3 `README.md`

1. **File table:** "36 checks plus 10 negative controls" → "39 checks plus 12 negative controls". **Run section:** "(36 / 36)" → "(39 / 39)".
2. **Status:** added a "Revision 2 (reply to pc-intake:revision-1)" paragraph.
3. **§2 item 4,** rewritten as "Depth-only readout: a no-go when the sweep is halted, and running-sweep designs":
   * *Halted sweep:* the 0.2789 bound holds "when the reference sweep is halted at the zone edge". The halted-sweep design away from the crossing (`E2`) is kept.
   * *Running sweep (route pointed out by the reviewer):* designs R1 and R2, with the `E3`, `G5` and `H4` results.
   * The old unconditional "Phase or frequency control is therefore necessary" is removed.
4. **§4 Table 3:**
   * The header "(no phase control; sweep frozen; not possible at $u_s=0$)" → "depth-only readout, sweep halted (no phase control; at $u_s=0$ only with a running sweep, Table 3b)". Added "Halt the sweep at $u_s$ (end the acceleration; no frequency step)."
   * "At $u_s=0$ no depth-only readout exists." → "…exists **when the reference sweep is halted at the zone edge**…; with the sweep running, depth-only readout at $u_s=0$ exists; see Table 3b."
5. **§4 Table 3b, new:** the running-sweep depth-only readout at $u_s=0$. It gives the lab steps, µs durations, $\kappa$ at switch-off, the peak, the two-level crosstalk and the 10-plane-wave error for R1 and R2, the exact $u$-durations, the effect of the reviewer's rounding, and the recommendation. The recommendation is to keep the phase-controlled readouts for the $u_s=1/2$ test, because of `H4`.
6. **§5 error budget:** three new rows. They give the running readout's higher-band error (`G5`) and its quasimomentum bias at $\sigma_\kappa=0.0052$ and $0.0104$ (`H4`), next to the plain Bragg values.
7. **§6 negative controls:** "10 mutations … `N1`–`N10`" → "12 mutations … `N1`–`N12`". The N9 description now says "with the sweep halted". Added N11 and N12.
8. **§7 open gaps:** new item 7. The running-sweep readout is designed only at $u_s=0$. No running design that cancels the first-order quasimomentum bias was made.

### 1.4 `verification_output.txt`

Regenerated with the command above: two identical runs, exit 0.

---

## 2. Suggested updated issue title

> [PC-4299] Solution: Certified superadiabatic Landau-Zener history, exact phase-stepped Bragg readout protocol, halted-sweep depth-only obstruction with running-sweep depth-only readout, and 10-plane-wave higher-band bounds (Partial Result)

The old title says "depth-only obstruction" with no condition. That is the claim the reviewer corrected, so a title change is advised.

Optional matching change to `### Which open part does this address?`: replace "depth-only readout obstruction theorem" with "depth-only readout obstruction theorem (sweep halted at the zone edge) and certified running-sweep depth-only readout designs".

---

## 3. Paste-ready revised `### Result` for #15842

```markdown
### Result

Develops and rigorously certifies an optical-lattice Landau–Zener superadiabatic (SA) readout protocol at design point $^{87}\mathrm{Rb}$, $842\text{ nm}$ lattice, depth $1\,E_{\rm rec}$, force $\pi/36$ ($g = 3/2$, final tunneling probability $P_f = 0.0292$):

1. **Exact structure of Berry's superadiabatic series:** Odd orders point strictly along $y$, even orders lie in the $x\text{–}z$ plane, and every term carries $\cos^{2k+1}\theta$; the optimal truncation order is $n^* = \operatorname{nint}(\pi g^2/4) = 2$ here.
2. **Certified testable deviation from Berry's universal erf curve:** Fixed-point integer interval integration (total enclosure radius $\le 4.2\times10^{-22}$, including a proved far-past bound) proves that at $g = 3/2, u = 1/2$, the SA population is **$0.678\,P_f$** vs **$0.514\,P_f$** for Berry's universal error-function curve — a testable discrepancy that remains $\ge 0.12\,P_f$ even after smoothing over a realistic quasimomentum spread.
3. **Exact single-pulse & composite two-pulse Bragg readout protocols:** One resonant zone-edge Bragg pulse with a lattice phase step maps the SA eigenbasis exactly onto the two momentum peaks (`README.md` gives exact tables for 12 stop times: frequency step in Hz, phase step in rad and nm, and pulse duration in $\mu\text{s}$). A two-pulse composite readout cancels first-order quasimomentum-spread error, reducing error at $\sigma_\kappa = 0.0104$ to $\le 0.027\,P_f$ (vs up to $0.144\,P_f$ for a single pulse), and a transitionless reference sweep calibrates readout error directly into two-sided bounds on the true SA population.
4. **Depth-only readout (revised after review):**
   - *Sweep halted at the zone edge:* when the reference sweep is halted at the zone edge, lattice-depth modulation alone cannot perform the SA readout at the crossing (crosstalk population $\ge 0.279$ for $n=2$); away from the crossing a two-step depth-only sequence with the sweep halted succeeds.
   - *Sweep running (route pointed out by the reviewer):* if the force stays on, depth-only control does the readout at the crossing $u_s=0$. Lattice off for $\Delta u_1$, then depth $V_2$ for $\Delta u_2$, then sudden switch-off. Certified exact rational designs: R1 ($V_2 = 2.60\,E_{\rm rec}$, $\Delta u_1 = 1.22606$, $\Delta u_2 = 0.41064$; reviewer's design) and R2 ($V_2 = V_0$, lattice on/off only, $\Delta u_1 = 0.67251$, $\Delta u_2 = 1.21208$). Rigorous two-level crosstalk amplitude $\le 8.7\times10^{-15}$ for both. In the 10-plane-wave model, R2 reproduces $P_2(0)$ to $0.019\,P_f$ and R1 to $0.055\,P_f$; both are $\ge 2\times$ more sensitive to quasimomentum spread than the plain Bragg pulse, so the phase-controlled readouts remain the recommended ones.
5. **10-plane-wave higher-band leakage bounds:** Zone-edge lattice symmetry makes higher-band AC-Stark shifts equal on both peaks; proven higher-band leakage after a $\pi/2$ pulse is $5.8\times 10^{-4}$ ($1\,E_{\rm rec}$), $2.3\times 10^{-3}$ ($2\,E_{\rm rec}$), and $9.2\times 10^{-3}$ ($4\,E_{\rm rec}$), and the full 10-plane-wave sweep-stop-readout model agrees with the two-level prediction to within $0.035\,P_f$ at all 12 stop times.
6. **What remains open:** Actual experimental realization and data; condensate interatomic interactions; extending the SA basis definition beyond the two-level model to the full lattice; joint simultaneous verification of two-pulse readout against higher bands and quasimomentum spread; running-sweep depth-only designs at stop times other than $u_s=0$ and a quasimomentum-insensitive running-sweep design; analytical proofs of two numerical scaling laws (late-term growth and $1/\sqrt{\tau_i}$ deviation scaling).
```

Correction made in item 2: the old issue text said "error radius $\sim10^{-35}$". The verifier output shows a total enclosure radius of $3.10\times10^{-22}$ ($g=3/2$) and $4.21\times10^{-22}$ ($g=2$). The far-past bound sets that radius. The revised text uses the verified value. The `### Tools used` section also says "~$10^{-35}$ error radius". Change it to "$\le4.2\times10^{-22}$ total enclosure radius" when you edit the issue.

Matching `### Checker verdict` line, if it is updated together with the new pinned commit:

> no checking program for this problem (Executed `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py`; exited `0` twice with byte-for-byte identical stdout matching `verification_output.txt` (`21563` bytes) — `39/39` checks passed and `12/12` negative-control mutations detected.)

(The Materials links still point to commit `5fbbdb647e`. Replace them with the new commit after the files are pushed. If the new files are not pushed, the links will not show the revised files.)

---

## 4. Point-by-point reply to the reviewer (paste-ready; contains no command)

```markdown
Thank you for the careful review. Revision 2 addresses the point as follows.

**Point 1 — depth-only no-go at the crossing needs the "sweep halted at the zone edge" hypothesis.**

You are right. The bound $\ge (1-\sqrt{1-m_x^2})/2 = 0.2789$ uses the fact that, with $\chi = 0$ and $\delta = 0$ throughout, every depth-only unitary is an $x$-rotation. That is true only when the reference sweep is halted at the zone edge. Our unconditional sentence "phase or frequency control is required at the crossing" was wrong. We did both things you suggested: we restated the claim with the hypothesis, and we added certified depth-only designs for a running sweep.

1. **Restated claim.** proof.md Theorem 4(a) is now titled "No-go at the crossing, when the reference sweep is halted at the zone edge". It states the hypothesis ($\delta_s = 0$, $\dot\delta = 0$ during the readout) and says that the bound is false for a running sweep. The same correction is made in README §2 item 4, in README §4 (Table 3 header and the sentence below it), in the E1 and N9 labels of `verify_all.py`, and in the E-section header.
2. **Your running-sweep design, reproduced and certified.** We credit you in proof.md Theorem 4(c), README Table 3b and the verifier. A Newton solve seeded at your values gives, for $V_2 = 13/5\,E_{\rm rec}$, $\Delta u_1 = 1.2260634873$ and $\Delta u_2 = 0.4106387175$ (180.79 µs dark, then 60.55 µs at $V_2$), with readout peak $\kappa$. Check `E3` converts the design to exact rationals and proves, with the fixed-point interval integrator, that the two-level crosstalk amplitude is $\le 8.7\times10^{-15}$ (population $< 10^{-28}$). It also proves that the readout of the true LZ state equals $P_2(0)$ to $10^{-9}$. The 3-digit values as written ($1.226$, $0.41$) give a rigorous crosstalk population of $1.6\times10^{-6}$ ($|\eta| = 1.26\times10^{-3}$, about $0.0075\,P_f$ by our amplitude-level Lemma 4.1). So the lab durations need about 0.1 µs precision; the README gives them that way.
3. **10-plane-wave check (`G5`).** In the same rigorous 10-plane-wave model as Theorem 5 (Duhamel truncation bound), your design R1 reproduces $P_2(0)$ to $0.0554\,P_f$, with side peaks $2.8\times10^{-2}$. That is outside the $0.035\,P_f$ tolerance that the Bragg readouts meet. The plain Bragg pulse at $u_s = 0$ gives $0.0116\,P_f$. We therefore add a shallower variant, R2 with $V_2 = V_0 = 1\,E_{\rm rec}$. It only switches the sweep lattice off for 99.16 µs and back on for 178.72 µs. Its two-level crosstalk is also $\le 10^{-14}$, and in 10 plane waves it is within $0.0191\,P_f$, inside the tolerance.
4. **Honest limitation (`H4`).** An offset $\delta\kappa$ shifts the whole running readout in $u$. At $u_s = 0$ the running designs have a quasimomentum-spread bias of $0.083$–$0.103\,P_f$ at $\sigma_\kappa = 0.0052$, against $0.036$ for the plain Bragg pulse and $0.006$ for the composite pulse. So depth-only readout is possible, but the phase-controlled readouts remain our recommendation for the $u_s = 1/2$ test. This is stated in README Table 3b, in the §5 error budget and in the open gaps.
5. **Negative controls.** `N11` applies your schedule with the sweep halted; its crosstalk population stays at 0.279, as Theorem 4(a) requires. `N12` reverses the sweep direction in R2; its crosstalk is no longer small. Both fail as required.

The verifier now reports `39/39` checks and `12/12` negative controls. Two runs of `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py` exit 0 with byte-identical output (21563 bytes). All Revision 1 numbers are unchanged.
```

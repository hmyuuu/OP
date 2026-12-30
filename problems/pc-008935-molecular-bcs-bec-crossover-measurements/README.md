# PC-8935 · What can momentum-resolved measurements establish about a molecular BCS–BEC crossover?

**Partial Result** · PC-008935 · Ultracold gases  
Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

The [live Physics Commons card](https://openrsi.foundation/openrsi-physics/commons/p/PC-008935/) asks for both many-body regimes in a single molecular gas, the path between them, and the Fermi-side pairing symmetry. This contribution solves a measurement problem on that path. It gives conditions under which an experiment can recover the occupation, size and angular structure of the condensed pair orbital. It also identifies signals that cannot settle the question, even with noiseless detection.

**No experimental discovery is claimed.** All examples are synthetic. [Association and dissociation imaging](https://arxiv.org/abs/2306.00962) and [Fermi-surface deformation](https://arxiv.org/abs/2602.22447) motivate the observables. Neither supplies the phase-resolved many-body data required here. The [experimental group](https://www.quantum-munich.de/experiments/molecules.html) describes superfluidity and the tetramer crossover as research directions.

## Main results

* **How many momentum transfers?** In a translation-invariant box with one fermionic species, compare momenta separated by a common displacement in parallel across each image. At fixed filling $0<\nu<1$ and sufficiently small fixed error, $\Theta(\log m)$ preselected displacements are necessary and sufficient for universal recovery of the normalized pair spectrum on an $m$-mode cube from exact first and second count moments. The upper bound recovers every total-momentum block in operator norm. For any list of at most $(\log_2 m)/12$ shifts, two number-conserving states can give exactly the same measured means and the same momentum population law. One has normalized pair occupation above $(1-\nu)/8$, the other at most $O(m^{-1/2})$. The obstruction holds for arbitrarily large cubes and includes exchange of the two legs.
* **What if opposite handedness averages away?** Two ensembles of real and chiral two-lobe orbitals agree on every reduced density matrix through order three. A four-dimer coincidence statistic distinguishes them. At half filling, 1,534 ideal shots suffice for less than 5% error when the input is promised to be one of those two ensembles. The normalized squared helicity difference tends to $(1-\nu)^2$. A second estimator handles overlapping angular templates, including repeated mode indices and singly occupied modes.
* **What does occupation mean?** The proof bounds missed momentum weight, gives simultaneous confidence bands for the median pair separation and orbital contrasts, and separates overlap with a bound orbital from a count of condensed tetramers. For a calibrated bound orbital with normalized occupation above one half, its squared overlap with the leading zero-momentum orbital is at least that occupation.

The logarithm counts distinct displacements in an idealized readout. It does not predict the required number of successful preparations. The finite-shot calculation in §3 gives a conservative 3,757,810 shots for one example of uniform matrix estimation. A separate, more selective measurement in §5.4 needs 2,952 by its sufficient bound for one predeclared template under the stated support assumption. None of these figures is an experimentally validated NaK resource estimate.

## Reading and verification

| File | Purpose |
| --- | --- |
| [proof.md](proof.md) | Model and upper bound in §§1–3, exact obstruction and large finite design in §4, size and bound channel in §5, angular ambiguity in §6, application and limitations in §§7–8 |
| [verify_all.py](verify_all.py) | Single-threaded standard-library verifier using integers, Gaussian rationals and rational intervals. No network or input files |
| [verification_output.txt](verification_output.txt) | Complete unmodified stdout of the command below |

Use Python 3.10 or newer from this directory.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

For a byte comparison without changing any file, run the same command with `| cmp - verification_output.txt` appended. Success gives an exit status of zero. A failed identity or a mutation accepted by mistake raises an exception.

The verifier covers the following independent finite checks.

1. Check the path isometry, project the phase harmonics including exchange and Pauli zeros, and reconstruct every within-sector entry in an eight-mode Fock calculation.
2. Enclose all three example shot counts by rational logarithm bounds. Enumerate all 1,063,992 nonzero differences of a 1,032-shift design and certify the synthetic half-filled spectral bounds without building a dense matrix.
3. Test the signed Fourier construction on an auxiliary group of order 64 with real integer cosines. This checks the identities and reflected edges independently of the large odd-cube asymptotics.
4. Compare 144, 4,356 and 48,400 complex entries at orders one through three. Evaluate the two squared helicities directly as $1/5$ and $17/45$. Check 65,536 local operator reductions against explicit fermion signs and one overlapping-template estimate.
5. Check a composite-pair projection and a rank-one positive completion at the momentum cutoff. Require ten deliberate errors to be rejected, covering phase, gain, exchange, transposition, rounding, displacement, mixture weight, Pauli exclusion, empty-slot counting and cutoff error.

The code tests finite claims and arithmetic. The general theorems require the arguments in [proof.md](proof.md), including the [matrix concentration inequality](https://arxiv.org/abs/1004.4389) used for shot noise. The work assumes coherent, mode-resolved readout and independent preparations. A real experiment still has to show a superfluid response, calibrated bound-tetramer condensation and the intervening evolution in the same gas.

## Public record

On 2026-12-30 the live card showed open status with experimental evidence required. Searches of issue titles, bodies and comments in [the public repository](https://github.com/OpenRSI-Foundation/physics-commons/issues) returned no matches for the quoted identifiers [PC-8935](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-8935%22), [PC-08935](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-08935%22) or [PC-008935](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-008935%22). These searches and the literature comparison in §8 do not establish priority. The proposed contributions await independent review.
